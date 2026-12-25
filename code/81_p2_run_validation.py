"""81_p2_run_validation.py  P4 driver: the consistency check on the catalogue episodes and the independent evidence
(GESLA surge skill, GloFAS agreement) of this study (compound flood drivers at the river mouths of Türkiye).

Purpose
  Runs phase P4 of the design spec and writes the P4 tables of spec sections 0 and 6: every catalogue event within 10 km (25 km as a
  sensitivity) of a set-A mouth between 2006-07-02 and 2023-11-26, merged into episodes within +-2 d and 50 km; the month-conditional
  percentiles of Q and of the water level (S and TWLd) with the +-1 d window and the p95 hit rule; the chance of a joint hit from 1,000
  random dates per episode in the same calendar month within +-2 years; the exact Poisson binomial expectation as a check; the
  episode-level Monte Carlo p; the 2007 to 2015 split; the GESLA surge
  skill at the gauges of the gauge list (daily correlation, peak timing, p95 hit rate); and the GloFAS v4 agreement at the paired set-A
  mouths (daily correlation, cross-correlation lag, water-year maximum day difference, regulated against natural).

Spec sections implemented (design_spec_paper2_2026-09-11_r6.md)
  5.2 (the consistency check), 5.3 (GESLA surge
  skill and its limits, GloFAS model-to-model agreement), D7, D9 and section 8 (gate); design review/p2_code_design_v2.md section 8.3.

Schedule D9
  A run on the real series is refused (exit code 2) unless --paper1-submitted YYYY-MM-DD is given (a validation statistic is a
  statistic of the real series). Without the flag only a synthetic series runs, writing to the bench roots or tests/fixtures.
  D9 is met from 11 September 2026, the date the author reported the companion reconstruction submission (spec r7; record p2_config.D9), so a real
  run passes --paper1-submitted 2026-09-11; the runs of 11 and 12 September 2026 were synthetic and never gave the flag
  (B6, 12 September 2026; previous version code/_prev/81_p2_run_validation_pre_blockingfix_2026-09-12.py).

Inputs
  --series; the catalogue (P1_EVENTS_REACHES), the GESLA gauge list
  (tables/p2_gesla_gauges_v1.csv) and the GESLA daily residuals (DAO surge_gesla_v2.npz), all through p2lib.runner.input_paths, so a
  synthetic bench reads the files of the same names beside its series.

Outputs (in --out-root; tables/ for a real run)
  p2_val_consistency_v1.csv, p2_val_surge_skill_v1.csv, p2_val_glofas_v1.csv, each with _meta.json (the runner schema names; a rerun
  gets the never-overwrite suffix _r2, _r3 ... from p2_config.fresh, so the v3 run of 25 September 2026 writes the _v1_r2 files). Log: logs/81_p2_run_validation.log.

Usage
  python code/81_p2_run_validation.py --series <npz> [--radius-km 10,25] [--n-chance 1000] [--B-perm 999] [--trial]
      [--paper1-submitted YYYY-MM-DD] [--out-root <dir>]
  Exit codes: 0 done, 2 refused by a gate or the output root rule.

Open definitions applied here (recorded in the meta)
  episode date and mouth: the earliest event of the episode and its nearest set-A mouth; month-conditional pools: the valid days of the window (W1) of that mouth;
  peak timing: the offset in [-3, +3] d of the model maximum around a gauge cluster peak (runs declustering, r = 3, above the gauge
  p95 of the common days), median over peaks; p95 hit rate: the share of gauge cluster peaks whose model maximum within +-1 d reaches
  the model p95; cross-correlation lag: the lag l in [-15, +15] d maximising the correlation of Q_member(t) with Q_GloFAS(t + l).

No manuscript prose and no interpretation (earlier layout AI policy, D14).

Created 12 September 2026 (P2 code build, drivers).
"""
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse  # noqa: E402
import csv  # noqa: E402
import json  # noqa: E402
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
from p2lib import inference as I  # noqa: E402

SCRIPT = "code/81_p2_run_validation.py"
VERSION = "81_p2_run_validation v3 (25 September 2026, surge skill counted in calendar days on the full W1 grid; erratum p4 Samsun v2)"
LOGFILE = C.LOGS + "/81_p2_run_validation.log"
PERIOD = ("2006-07-02", "2023-11-26")
SPLIT = (2007, 2015)


def prefix(cfg):
    return {"config_id": cfg.config_id, "member": cfg.member, "window": cfg.window, "mouth_set": cfg.mouth_set,
            "resampling_unit": cfg.resampling_unit, "station": cfg.station, "level_var": cfg.level_dep}


def read_rows(path):
    if not path or not os.path.exists(path):
        return []
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _f(v, d=np.nan):
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


def pearson(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return np.nan, int(ok.sum())
    x, y = a[ok] - a[ok].mean(), b[ok] - b[ok].mean()
    d = math_sqrt(float((x * x).sum()) * float((y * y).sum()))
    return (float((x * y).sum() / d) if d > 0 else np.nan), int(ok.sum())


def math_sqrt(v):
    return float(np.sqrt(v)) if v > 0 else 0.0


# ------------------------------------------------------------------------------------------------ consistency check (5.2)
def consistency(ctx, S, cfg, radius):
    """Episodes of the catalogue events within `radius` km of a set-A mouth, their hits, chance and the summary rows (spec 5.2)."""
    ev = ctx.events
    lat_m, lon_m = S.mouths["lat"], S.mouths["lon"]
    day_of = {str(d): k for k, d in enumerate(S.dates.astype(str))}
    sel = []
    for e in ev:
        k = day_of.get(e["date"])
        if k is None or not (PERIOD[0] <= e["date"] <= PERIOD[1]):
            continue
        d = I.haversine_km(e["lat"], e["lon"], lat_m, lon_m)
        i = int(np.argmin(d))
        if d[i] <= radius:
            sel.append({"event_id": e["event_id"], "day": k, "lat": e["lat"], "lon": e["lon"], "mouth": i, "km": float(d[i]),
                        "date": e["date"]})
    rows, hits = [], {"S": [], "TWLd": [], "chance_S": [], "chance_TWLd": [], "year": []}
    if not sel:
        return rows, {}
    epi = I.episodes({"day": [s["day"] for s in sel], "lat": [s["lat"] for s in sel], "lon": [s["lon"] for s in sel]}, days=2, km=50)
    for ep in np.unique(epi):
        members = [s for s, e in zip(sel, epi) if e == ep]
        first = min(members, key=lambda s: (s["day"], s["event_id"]))
        i, t = first["mouth"], first["day"]
        pools = ctx.pools.setdefault(i, {"month": S.month, "pools": {}})
        hit = I.hit_rule(S.Q[:, i], {"S": S.H["S"][:, i], "TWLd": S.H["TWLd"][:, i]}, t, pools, window=1, p=0.95)
        g = R.rng_for(R.MASTER_SEED, R.PHASE["P4"], cfg.config_int, R.KIND["PERM"], int(ep), int(radius))
        ch = {}
        for var in ("S", "TWLd"):
            ch[var] = I.chance_random_dates({"day": t}, g, ctx.n_chance, Q=S.Q[:, i], H=S.H[var][:, i], month=S.month, year=S.cal_year,
                                            window=1, p=0.95, years=2)
        rows.append(prefix(cfg) | {"row_type": "episode", "radius_km": radius, "period": "2006 to 2023", "variable": "S and TWLd",
                                   "episode_id": int(ep), "n_events": len(members), "date": first["date"],
                                   "mouth_hyriv": int(S.mouths["hyriv"][i]), "sea": str(S.mouths["sea"][i]),
                                   "pct_Q": hit["pct_Q"], "pct_S": hit["pct_S"], "pct_TWLd": hit["pct_TWLd"], "hit_Q": int(hit["hit_Q"]),
                                   "hit_S": int(hit["hit_S"]), "hit_TWLd": int(hit["hit_TWLd"]), "joint_hit_S": int(hit["joint_hit_S"]),
                                   "joint_hit_TWLd": int(hit["joint_hit_TWLd"]), "chance_S": ch["S"], "chance_TWLd": ch["TWLd"],
                                   "km_to_mouth": first["km"], "event_ids": ";".join(m["event_id"] for m in members)})
        hits["S"].append(int(hit["joint_hit_S"]))
        hits["TWLd"].append(int(hit["joint_hit_TWLd"]))
        hits["chance_S"].append(ch["S"])
        hits["chance_TWLd"].append(ch["TWLd"])
        hits["year"].append(int(first["date"][:4]))
    year = np.array(hits["year"])
    for period, mask in (("2006 to 2023", np.ones(year.size, bool)), ("2007 to 2015", (year >= SPLIT[0]) & (year <= SPLIT[1]))):
        if mask.sum() == 0:
            continue
        for var in ("S", "TWLd"):
            h = np.array(hits[var], float)[mask]
            c = np.array(hits["chance_" + var], float)[mask]
            exp, pmf = I.poisson_binomial_expectation(c)
            k = int(np.nansum(h))
            g = R.rng_for(R.MASTER_SEED, R.PHASE["P4"], cfg.config_int, R.KIND["PERM"], 900 + int(radius), 1 if var == "S" else 2)
            rows.append(prefix(cfg) | {"row_type": "summary", "radius_km": radius, "period": period, "variable": var,
                                       "n_episodes": int(mask.sum()), "hit_rate": float(np.nanmean(h)), "chance_rate": float(np.nanmean(c)),
                                       "poisson_binomial_expectation": exp, "p_poisson_binomial": float(pmf[k:].sum()) if k < pmf.size else 0.0,
                                       "p_perm": I.episode_permutation_p(h, c, g, ctx.B_perm), "n_joint_hits": k, "B_perm": ctx.B_perm})
    return rows, {"n_events": len(sel), "n_episodes": int(np.unique(epi).size)}


# ------------------------------------------------------------------------------------------------ surge skill (5.3)
def surge_skill(ctx, S, cfg):
    rows = []
    gauges = read_rows(ctx.inputs_paths["gesla_gauges"])
    if not gauges or not os.path.exists(ctx.inputs_paths["gesla_npz"]):
        ctx.log("no GESLA gauge list or residual file: the surge skill item is skipped")
        return rows
    with np.load(ctx.inputs_paths["gesla_npz"], allow_pickle=False) as z:
        keys = set(z.files)
        day_of = {str(d).replace("-", ""): k for k, d in enumerate(S.dates.astype(str))}
        for g in gauges:
            if str(g.get("within_25km_of_set_a", "0")).strip() != "1":
                continue
            name = g["gesla_file"]
            kd, kn = name + "_daily_days", name + "_daily_ntr"
            r = prefix(cfg) | {"gauge": name, "station": _f(g.get("p1_station_of_nearest_set_a_mouth")),
                               "km": _f(g.get("gauge_to_that_p1_station_km")), "mouth_hyriv": _f(g.get("nearest_set_a_mouth_hyriv"))}
            if kd not in keys or kn not in keys:
                r["note"] = "no daily residual series on file for this gauge"
                rows.append(r)
                continue
            days, ntr = z[kd], np.asarray(z[kn], np.float64)
            idx = np.array([day_of.get(str(d), -1) for d in days])
            ok = idx >= 0
            hy = int(_f(g.get("nearest_set_a_mouth_hyriv"), -1))
            mi = int(np.flatnonzero(S.mouths["hyriv"] == hy)[0]) if (S.mouths["hyriv"] == hy).any() else -1
            if mi < 0 or ok.sum() < 30:
                r["note"] = "the gauge's nearest set-A mouth is not in this run, or fewer than 30 common days"
                rows.append(r)
                continue
            model = S.H["S"][idx[ok], mi]
            obs = ntr[ok]
            rr, n = pearson(obs, model)
            r["r_daily"], r["n_days"] = rr, n
            fin = np.isfinite(obs) & np.isfinite(model)
            if fin.sum() >= 30:
                p95o = float(np.nanquantile(obs[fin], 0.95))
                p95m = float(np.nanquantile(model[fin], 0.95))
                # v3: gauge values on the full W1 day grid (missing gauge days NaN, model on every day), so the runs separation and the
                # windows below count calendar days (code design 9.1; review/erratum_p4_samsun_hit_rate_2026-09-24_v2.md, section 7)
                x = np.full(S.H["S"].shape[0], np.nan); x[idx[ok][fin]] = obs[fin]; model = S.H["S"][:, mi]
                peaks = CJ_runs(x, p95o, 3)
                offs, hitc = [], []
                for t in peaks:
                    a, b = max(0, t - 3), min(x.size, t + 4)
                    seg = np.where(np.isfinite(model[a:b]), model[a:b], -np.inf)
                    if np.isfinite(seg).any() and seg.max() > -np.inf:
                        offs.append(int(np.argmax(seg) + a - t))
                    a1, b1 = max(0, t - 1), min(x.size, t + 2)
                    seg1 = model[a1:b1]
                    seg1 = seg1[np.isfinite(seg1)]
                    hitc.append(float(seg1.max() >= p95m) if seg1.size else np.nan)
                r["peak_timing_median_d"] = float(np.median(offs)) if offs else np.nan
                r["p95_hit_rate"] = float(np.nanmean(hitc)) if hitc else np.nan
                r["n_gauge_peaks"] = len(peaks)
            rows.append(r)
    return rows


def CJ_runs(x, u, r):
    from p2lib import common_jrp as CJ
    return CJ.runs_peaks_np(x, u, r)


# ------------------------------------------------------------------------------------------------ GloFAS agreement (5.3)
def glofas_rows(ctx, S, cfg):
    rows = []
    if "Q_glofas_available" not in ctx.flags:
        return rows
    Qg = ctx.Qg
    for i in range(S.m):
        if not S.mouths["glofas_paired"][i] or not np.isfinite(Qg[:, i]).any():
            continue
        a, b = S.Q[:, i], Qg[:, i]
        rr, n = pearson(a, b)
        best, bl = -np.inf, np.nan
        for l in range(-15, 16):
            aa = a[max(0, -l):a.size - max(0, l)]
            bb = b[max(0, l):b.size - max(0, -l)]
            c, _ = pearson(aa, bb)
            if np.isfinite(c) and c > best:
                best, bl = c, l
        diffs = []
        for y in range(S.ny):
            sl = slice(int(S.cal.start[y]), int(S.cal.start[y] + S.cal.length[y]))
            ya, yb = a[sl], b[sl]
            if np.isfinite(ya).any() and np.isfinite(yb).any():
                diffs.append(int(np.nanargmax(ya)) - int(np.nanargmax(yb)))
        rows.append(prefix(cfg) | {"hyriv": int(S.mouths["hyriv"][i]), "r_daily": rr, "xcorr_lag_d": bl,
                                   "wy_max_day_diff_median": float(np.median(diffs)) if diffs else np.nan,
                                   "dam_flag": int(S.mouths["dam_flag"][i]), "n_days": n, "r_at_lag": best})
    return rows


# ------------------------------------------------------------------------------------------------ main
class Ctx:
    def __init__(self, args, gate, logf):
        self.args, self.gate, self.log = args, gate, logf
        self.n_chance = int(args.n_chance)
        self.B_perm = int(args.B_perm)
        self.pools = {}
        self.flags = set()


def parse(argv):
    ap = argparse.ArgumentParser(description="P4 validation driver (spec 5.1 to 5.3; D9 gate)")
    ap.add_argument("--series", required=True)
    ap.add_argument("--radius-km", default="10,25")
    ap.add_argument("--n-chance", type=int, default=1000)
    ap.add_argument("--B-perm", type=int, default=999)
    ap.add_argument("--trial", action="store_true")
    ap.add_argument("--paper1-submitted", default=None)
    ap.add_argument("--out-root", default=None)
    ap.add_argument("--task", default="P4 validation run (spec 5.1 to 5.3)")
    return ap.parse_args(argv)


def main(argv=None):
    t_start = time.time()
    args = parse(sys.argv[1:] if argv is None else argv)
    logf = C.logger(LOGFILE)
    logf("=== %s start: series %s" % (VERSION, os.path.abspath(args.series)))
    try:
        gate = R.gate_real_data(args.series, args.paper1_submitted, args.out_root, SCRIPT, logf)
    except R.GateError as exc:
        logf("refused (exit 2): %s" % exc)
        return 2
    k1 = R.load_plan()
    cfg = R.PRIMARY
    S = R.load_series(args.series, cfg, "P4")
    ctx = Ctx(args, gate, logf)
    ctx.inputs_paths = R.input_paths(S.path)
    # flood catalogue
    ev_rows = read_rows(ctx.inputs_paths["events_reaches"])
    ctx.events = []
    for r in ev_rows:
        la, lo = _f(r.get("lat")), _f(r.get("lon"))
        if not (np.isfinite(la) and np.isfinite(lo)) or not r.get("date"):
            continue
        ctx.events.append({"event_id": r["event_id"], "date": r["date"][:10], "lat": la, "lon": lo})
    logf("catalogue: %d events read from %s" % (len(ctx.events), ctx.inputs_paths["events_reaches"]))
    # GloFAS series for the model-to-model agreement (same window and mouths)
    with np.load(S.path, allow_pickle=False) as z:
        rows_w = np.flatnonzero(np.asarray(z["w1" if cfg.window == "W1" else "w2"], bool))
        ctx.Qg = np.asarray(z["Q_glofas"], np.float64)[rows_w][:, S.cols]
    ctx.flags.add("Q_glofas_available")
    tables = {"p2_val_consistency_v1.csv": [], "p2_val_surge_skill_v1.csv": [], "p2_val_glofas_v1.csv": []}
    counts = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for radius in [float(x) for x in args.radius_km.split(",") if x.strip()]:
            rows, cnt = consistency(ctx, S, cfg, radius)
            tables["p2_val_consistency_v1.csv"] += rows
            counts["radius_%g_km" % radius] = cnt
            logf("consistency check at %g km: %s" % (radius, cnt))
        tables["p2_val_surge_skill_v1.csv"] += surge_skill(ctx, S, cfg)
        tables["p2_val_glofas_v1.csv"] += glofas_rows(ctx, S, cfg)
    inputs = dict(S.inputs)
    for key in ("events_reaches", "gesla_gauges", "gesla_npz"):
        if os.path.exists(ctx.inputs_paths[key]):
            inputs[key] = R.file_record(ctx.inputs_paths[key])
    extra = {"phase": "P4", "period": PERIOD, "split": "%d to %d" % SPLIT, "counts": counts,
             "n_chance": ctx.n_chance, "B_perm": ctx.B_perm,
             "open_definitions_p4": {"episode": "earliest event of the episode and its nearest set-A mouth; events merged within +-2 d "
                                                "and 50 km (spec 5.2)",
                                     "pools": "month-conditional percentiles over the valid days of the window at that mouth",
                                     "peak_timing": "offset in [-3, +3] d of the model maximum around a gauge cluster peak (runs r = 3 "
                                                    "above the gauge p95), median over peaks",
                                     "p95_hit_rate": "share of gauge cluster peaks whose model maximum within +-1 d reaches the model p95",
                                     "xcorr_lag": "lag l in [-15, +15] d maximising the correlation of Q_member(t) with Q_GloFAS(t + l)"},
             "limitation": "spec 5.3: no observation-based test of joint discharge and water-level extremes exists at the river mouths of "
                           "Türkiye; the GESLA item is surge skill only and the GloFAS item is model to model"}
    written = []
    for name, rows in tables.items():
        if not rows:
            logf("no rows for %s" % name)
            continue
        meta = R.base_meta(SCRIPT, VERSION, args.task, gate, k1, [cfg], {}, {k: v for k, v in vars(args).items()}, inputs, t_start, 1, extra)
        written.append(R.write_table(rows, name, meta, gate.out_root, gate, logf))
    logf("=== %s done in %.1f s: %d tables written (%s)" % (VERSION, time.time() - t_start, len(written),
                                                            ", ".join(os.path.basename(p) for p in written)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
