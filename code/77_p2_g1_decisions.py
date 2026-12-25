"""77_p2_g1_decisions.py  Master table v3 and compute plan from the author's G1 decisions (this study, compound flood drivers at the river mouths
of Türkiye; decisions of 11 September 2026, author reply "accept").

Purpose
  Records and applies, without any analysis (schedule D9):
  G1-1 lagoon mouths: lagoon_decision_g1 filled for all 77 rows of the master table with a reason: keep_with_sensitivity_exclusion for
       Seyhan 20681925 and Gediz 20644244 (they stay in set A; a sensitivity variant excludes them), exclude for Köyceğiz 20680532 (stays
       excluded from set A), keep for every other mouth (no lagoon exclusion). The boolean column set_a_sens_lagoon_excluded (1 or 0) marks
       membership of set A in the lagoon sensitivity variant (set A without Seyhan and Gediz). Set membership columns are unchanged: set A
       stays 59 mouths.
  G1-3 İzmit 20597551: an availability note in the master meta (S and TWL only in set B tables; TWLd, ST, STcorr and the level term
       unavailable, with the reason).
  G1-5 compute plan K1: code/p2_compute_plan_g1.json with the levers, replicate counts, CV threshold grid, rerun share, worker count and
       projected hours, each with its source rows in tables/p2_compute_trial_v2.csv (line numbers, header = line 1) and its path in
       tables/p2_compute_trial_v2_meta.json.
  G1-2, G1-4, G1-6 and the open items are copied into the metas through p2_config.G1; they change no cell of the master table.

Inputs (paths from code/p2_config.py; all read only)
  tables/p2_outlets_master_v2.csv and _meta.json (script 73)
  tables/p2_lagoon_candidates_v1.csv (script 73): candidate facts on the project mask and the 230 m grid for the reasons
  cache/p2_mouth_series_v1_meta.json (script 71): series entirely missing at İzmit
  tables/p2_compute_trial_v2.csv and tables/p2_compute_trial_v2_meta.json (script 75 v2)

Outputs (never overwritten: an existing name gets a free _rN variant from p2_config.fresh)
  tables/p2_outlets_master_v3.csv        master v2 with lagoon_decision_g1 filled and two new columns: lagoon_decision_g1_reason (after
                                         lagoon_decision_g1) and set_a_sens_lagoon_excluded (after set_a_exclusion); every other cell as v2
  tables/p2_outlets_master_v3_meta.json  change record, G0 and G1 records, identity checks, set counts, İzmit note, column dictionary
  code/p2_compute_plan_g1.json           compute plan of G1-5 with sources
  logs/77_p2_g1_decisions.log            timestamped log (appended)
  With --trial every output goes to the scratch folder t77_trial instead.

Usage
  python code/77_p2_g1_decisions.py [--trial]

Created 11 September 2026 (G1 decisions round).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import io
import os
import sys
import csv
import json
import time
import hashlib
import argparse
from collections import Counter

CODE_DIR = _P2 + "/code"
sys.path.insert(0, CODE_DIR)
import p2_config as C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--trial", action="store_true", help="write every output to the scratch folder t77_trial")
A = ap.parse_args()

if A.trial:
    OUTDIR = C.SCRATCH + "/t77_trial"
    os.makedirs(OUTDIR, exist_ok=True)
    OUT_V3 = C.fresh(OUTDIR + "/" + os.path.basename(C.OUTPUTS["OUTLETS_MASTER_V3"]))
    OUT_PLAN = C.fresh(OUTDIR + "/" + os.path.basename(C.OUTPUTS["COMPUTE_PLAN_G1"]))
    LOGFILE = OUTDIR + "/77_p2_g1_decisions.log"
else:
    OUT_V3 = C.fresh(C.OUTPUTS["OUTLETS_MASTER_V3"])
    OUT_PLAN = C.fresh(C.OUTPUTS["COMPUTE_PLAN_G1"])
    LOGFILE = C.LOGS + "/77_p2_g1_decisions.log"
OUT_V3_META = os.path.splitext(OUT_V3)[0] + "_meta.json"
assert not os.path.exists(OUT_V3_META) and not os.path.exists(OUT_PLAN)
log = C.logger(LOGFILE)
T0 = time.time()

SEYHAN, GEDIZ, KOYCEGIZ, IZMIT = 20681925, 20644244, 20680532, 20597551
SENS_EXCLUDED = (SEYHAN, GEDIZ)
MASTER_V2, MASTER_V2_META = C.OUTPUTS["OUTLETS_MASTER_V2"], C.OUTPUTS["OUTLETS_MASTER_V2_META"]
CAND = C.OUTPUTS["LAGOON_CANDIDATES"]
SERIES_META = C.OUTPUTS["MOUTH_SERIES_META"]
TRIAL_CSV, TRIAL_META = C.OUTPUTS["COMPUTE_TRIAL_V2"], C.OUTPUTS["COMPUTE_TRIAL_V2_META"]
CHECKS = {}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def finfo(path):
    st = os.stat(path)
    return {"path": path, "bytes": st.st_size, "mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(st.st_mtime)), "sha256": sha256(path)}


def check(name, cond, detail):
    CHECKS[name] = {"ok": bool(cond), "detail": detail}
    log("check %-72s %s  %s" % (name, "ok" if cond else "FAILED", json.dumps(detail, ensure_ascii=False)))
    if not cond:
        raise AssertionError("check failed: %s: %s" % (name, detail))


log("=== start 77_p2_g1_decisions (%s); outputs %s, %s, %s" % ("trial" if A.trial else "project", OUT_V3, OUT_V3_META, OUT_PLAN))
for p in (MASTER_V2, MASTER_V2_META, CAND, SERIES_META, TRIAL_CSV, TRIAL_META):
    assert os.path.isfile(p), p
inputs = {k: finfo(p) for k, p in (("master_v2", MASTER_V2), ("master_v2_meta", MASTER_V2_META), ("lagoon_candidates", CAND),
                                   ("mouth_series_v1_meta", SERIES_META), ("compute_trial_v2_csv", TRIAL_CSV), ("compute_trial_v2_meta", TRIAL_META))}

# ------------------------------------------------------------------------------------------------ 1. master v2 and candidate facts
with open(MASTER_V2, encoding="utf-8", newline="") as f:
    raw_v2 = f.read()
V2 = list(csv.reader(io.StringIO(raw_v2, newline="")))
buf = io.StringIO(newline="")
csv.writer(buf).writerows(V2)
check("csv writer reproduces the bytes of master v2", buf.getvalue() == raw_v2, {"rows": len(V2) - 1, "columns": len(V2[0])})
HDR = V2[0]
R = [dict(zip(HDR, row)) for row in V2[1:]]
check("master v2: 77 rows, lagoon_decision_g1 empty everywhere", len(R) == 77 and all(r["lagoon_decision_g1"] == "" for r in R), {"rows": len(R)})
byh = {int(r["hyriv"]): r for r in R}
nA = sum(r["set_a_pre_g1"] == "1" for r in R)
check("set A before G1 has 59 mouths; Seyhan and Gediz in set A; Köyceğiz outside set A with the lagoon flag",
      nA == 59 and all(byh[h]["set_a_pre_g1"] == "1" for h in SENS_EXCLUDED) and byh[KOYCEGIZ]["set_a_pre_g1"] == "0"
      and byh[KOYCEGIZ]["lagoon_flag_pre_g1"] == "1" and byh[KOYCEGIZ]["set_a_exclusion"] == "lagoon flag before G1",
      {"set_a_pre_g1": nA, "seyhan": byh[SEYHAN]["river_basin_name"], "gediz": byh[GEDIZ]["river_basin_name"], "koycegiz": byh[KOYCEGIZ]["river_basin_name"]})

crows = list(csv.DictReader(open(CAND, encoding="utf-8")))
FACT = {}
for r in crows:
    h = int(r["hyriv"])
    s = FACT.setdefault(h, {"p1c": r["lagoon_candidate_p1c"], "e230": r["e230_candidate"], "crossed": [], "beside": 0,
                            "e230_crossed_n": r["e230_crossed_n"], "e230_types": r["e230_crossed_types"], "e230_max_km2": r["e230_crossed_max_area_km2"]})
    if r["row_type"] == "crossed":
        s["crossed"].append(r)
    elif r["row_type"] == "beside":
        s["beside"] += 1
check("candidate table covers the 77 mouths and its project-mask flag equals lagoon_candidate_p1c of master v2",
      set(FACT) == set(byh) and all(FACT[h]["p1c"] == byh[h]["lagoon_candidate_p1c"] for h in byh),
      {"mouths": len(FACT), "project_mask_candidates": sum(FACT[h]["p1c"] == "1" for h in FACT), "grid_230m_candidates": sum(FACT[h]["e230"] == "1" for h in FACT)})
TYPE = {"lagoon_body": "lagoon", "lake_body": "lake"}


def facts(h):
    s = FACT[h]
    if s["crossed"]:
        proj = "project mask: stem crosses " + " and ".join(
            "a %s body of %s km2 (%s pixels) over %s km and %s stem pixel%s from %s km upstream" % (
                TYPE.get(c["body_type"], c["body_type"]), c["body_area_km2"], c["body_pixels"], c["stem_km_inside_body"],
                c["stem_pixels_inside_body"], "" if c["stem_pixels_inside_body"] == "1" else "s", c["stem_first_entry_km"]) for c in s["crossed"])
    else:
        proj = "project mask: no crossed body" + (" (%d bodies beside the stem)" % s["beside"] if s["beside"] else "")
    if s["e230"] == "1":
        types = sorted(set(TYPE.get(t, t) for t in s["e230_types"].split(";") if t))
        e230 = "230 m grid: %s crossed %s %s (largest %s km2)" % (s["e230_crossed_n"], " or ".join(types), "body" if s["e230_crossed_n"] == "1" else "bodies",
                                                                  s["e230_max_km2"])
    else:
        e230 = "230 m grid: no crossed body"
    return proj + "; " + e230


DEC, REASON, SENS = {}, {}, {}
for r in R:
    h = int(r["hyriv"])
    if h in SENS_EXCLUDED:
        DEC[h] = "keep_with_sensitivity_exclusion"
        REASON[h] = ("G1-1: stays in set A; its lagoon evidence is one or two mask pixels on only one of the two grids (%s); excluded from set A "
                     "in the lagoon sensitivity variant" % facts(h))
    elif h == KOYCEGIZ:
        DEC[h] = "exclude"
        REASON[h] = "G1-1: stays excluded from set A (lagoon flag before G1; candidate on both grids: %s)" % facts(h)
    else:
        DEC[h] = "keep"
        cand = FACT[h]["p1c"] == "1" or FACT[h]["e230"] == "1"
        REASON[h] = "G1-1: no lagoon exclusion" + ("; %s" % facts(h) if cand else "; not a lagoon candidate on the project mask or the 230 m grid")
        if r["set_a_pre_g1"] == "0" and r["set_a_exclusion"]:
            REASON[h] += "; outside set A for another reason: %s" % r["set_a_exclusion"]
    SENS[h] = "1" if (r["set_a_pre_g1"] == "1" and h not in SENS_EXCLUDED) else "0"
    assert "\u2013" not in REASON[h] and "\u2014" not in REASON[h], h

# ------------------------------------------------------------------------------------------------ 2. master v3
HDR3 = list(HDR)
HDR3.insert(HDR3.index("lagoon_decision_g1") + 1, "lagoon_decision_g1_reason")
HDR3.insert(HDR3.index("set_a_exclusion") + 1, "set_a_sens_lagoon_excluded")
V3 = [HDR3]
for r in R:
    h = int(r["hyriv"])
    d = dict(r)
    d["lagoon_decision_g1"] = DEC[h]
    d["lagoon_decision_g1_reason"] = REASON[h]
    d["set_a_sens_lagoon_excluded"] = SENS[h]
    V3.append([d[c] for c in HDR3])
v2_sha_before = sha256(MASTER_V2)
assert not os.path.exists(OUT_V3)
with open(OUT_V3, "w", encoding="utf-8", newline="") as f:
    csv.writer(f).writerows(V3)
with open(OUT_V3, encoding="utf-8", newline="") as f:
    R3 = list(csv.DictReader(f))
changed = [(i, c) for i, (a, b) in enumerate(zip(R, R3)) for c in HDR if a[c] != b[c]]
check("master v3 identity: same 77 rows in the same order; of the v2 columns only lagoon_decision_g1 changed (77 cells)",
      len(R3) == 77 and [r["hyriv"] for r in R3] == [r["hyriv"] for r in R] and all(c == "lagoon_decision_g1" for _, c in changed) and len(changed) == 77,
      {"rows": len(R3), "columns_v2": len(HDR), "columns_v3": len(HDR3), "cells_changed_in_v2_columns": len(changed),
       "new_columns": ["lagoon_decision_g1_reason", "set_a_sens_lagoon_excluded"]})
SETCOLS = ("set_a_pre_g1", "set_b", "set_c", "set_a_exclusion", "in_turkiye", "lagoon_flag_pre_g1", "lagoon_candidate_p1c", "distant_pairing_flag",
           "incomplete_basin_flag")
check("set membership and flag columns identical to v2", all(a[c] == b[c] for a, b in zip(R, R3) for c in SETCOLS), {"columns": list(SETCOLS)})
check("master v2 unchanged (SHA-256 before and after)", sha256(MASTER_V2) == v2_sha_before, {"sha256": v2_sha_before})


def by_sea(rows, col):
    cnt = Counter(r["sea_r2"] for r in rows if r[col] == "1")
    return {s: cnt.get(s, 0) for s in C.SEAS}


dec_counts = dict(Counter(r["lagoon_decision_g1"] for r in R3))
setA = by_sea(R3, "set_a_pre_g1"); setS = by_sea(R3, "set_a_sens_lagoon_excluded")
check("decision counts keep 74, exclude 1, keep_with_sensitivity_exclusion 2; set A 59 (28, 5, 10, 16); sensitivity set A 57 (28, 5, 9, 15)",
      dec_counts == {"keep": 74, "exclude": 1, "keep_with_sensitivity_exclusion": 2} and sum(setA.values()) == 59
      and setA == {"Black Sea": 28, "Marmara": 5, "Aegean": 10, "Mediterranean": 16} and sum(setS.values()) == 57
      and setS == {"Black Sea": 28, "Marmara": 5, "Aegean": 9, "Mediterranean": 15},
      {"decisions": dec_counts, "set_a": setA, "set_a_sens_lagoon_excluded": setS})
check("every row has a decision and a reason", all(r["lagoon_decision_g1"] and r["lagoon_decision_g1_reason"] for r in R3), {})
for h in (SEYHAN, GEDIZ, KOYCEGIZ):
    log("decision %d %-10s %-32s sens %s  %s" % (h, byh[h]["river_basin_name"], DEC[h], SENS[h], REASON[h]))

# ------------------------------------------------------------------------------------------------ 3. İzmit availability note (G1-3)
sm = json.load(open(SERIES_META, encoding="utf-8"))
avail, unavail = [], []
for k, v in sm["nan_counts"].items():
    (unavail if IZMIT in v["set_b"]["mouths_entirely_missing"] else avail).append(k)
iz = byh[IZMIT]
check("İzmit: P1 and P2 stations outside the tide cache, no qualifying station within 25 km, distant flag, outside set A",
      iz["p1_tide_available"] == "0" and iz["p2_tide_available"] == "0" and iz["gtsm_n_qualifying_within_25km"] == "0" and iz["distant_pairing_flag"] == "1"
      and iz["set_a_pre_g1"] == "0" and iz["set_b"] == "1" and set(unavail) == {"Q_glofas", "TWLd_p1", "ST_p1", "STcorr_p1", "TWLd_p2", "S_p3", "TWLd_p3"},
      {"available_series_v1": avail, "missing_series_v1": unavail})
izmit_note = {
    "hyriv": IZMIT, "decision": "G1-3 (author, 11 September 2026): " + C.G1["G1-3"],
    "set_b_tables": "surge S and total water level TWL only",
    "unavailable": ["TWLd", "ST", "STcorr", "level term L_y"],
    "reason": ("P1 station %s (%s km) and P2 station %s (%s km) are not in cache/gtsm_tide_dmax_1980_2024_r2.npz (p1_tide_available %s, "
               "p2_tide_available %s), so no tide and no level term exist at these stations and TWLd, ST and STcorr cannot be formed; no new tide "
               "script version is written (G1-3)" % (iz["p1_station"], iz["p1_km"], iz["p2_station"], iz["p2_km"], iz["p1_tide_available"], iz["p2_tide_available"])),
    "p3": "no station qualifies within 25 km (gtsm_n_qualifying_within_25km 0), so the P3 series S_p3 and TWLd_p3 are missing as well",
    "series_v1_available": avail, "series_v1_entirely_missing": unavail,
    "set_a": "outside set A (distant pairing flag); the primary analyses are not affected",
    "sources": "master v2 columns p1_station, p1_km, p1_tide_available, p2_station, p2_km, p2_tide_available, gtsm_n_qualifying_within_25km; "
               "cache/p2_mouth_series_v1_meta.json nan_counts (Q_glofas is missing because the mouth has no GloFAS pairing)",
}

# ------------------------------------------------------------------------------------------------ 4. compute plan K1 (G1-5)
TM = json.load(open(TRIAL_META, encoding="utf-8"))
with open(TRIAL_CSV, encoding="utf-8", newline="") as f:
    rd = csv.reader(f)
    th = next(rd)
    TR, lines_ok = [], True
    for row in rd:
        TR.append(dict(zip(th, row)))
        lines_ok &= rd.line_num == len(TR) + 1
check("trial v2 csv: every record on its own line (line number = record + 1)", lines_ok and len(TR) == 698, {"records": len(TR)})


def row_of(**kw):
    hits = [(i + 2, r) for i, r in enumerate(TR) if all(r[k] == v for k, v in kw.items())]
    assert len(hits) == 1, (kw, len(hits))
    return hits[0]


P = TM["projection"]
K1 = P["combinations"]["K1"]
LEVERS = ["p2_secondary_b199", "p3_qs_b199", "p3_tk_b199"]
ln_k1, r_k1 = row_of(record_type="combination", component="K1")
ln_k0, r_k0 = row_of(record_type="combination", component="K0")
ln_par, r_par = row_of(record_type="parallel_summary", workers="2")
ln_cv, r_cv = row_of(record_type="kernel", component="cv2_20_1000")
ln_v2s, _ = row_of(record_type="projection_variant", component="v2", workers="1")
ln_v2p, _ = row_of(record_type="projection_variant", component="v2", workers="2", section="2 workers, min speed-up over rounds")
ln_rr2, r_rr2 = row_of(record_type="projection_item", item="reruns of screened P2 sensitivities at B = 999 and 1,000")
ln_rr3, r_rr3 = row_of(record_type="projection_item", item="reruns of screened P3 sensitivities at B = 1,000")
ln_nr, _ = row_of(record_type="lever", component="no_reruns")
ln_g1a, _ = row_of(record_type="g1_status", workers="1")
ln_g1b, _ = row_of(record_type="g1_status", workers="2")
lev = {}
for name in LEVERS:
    ln, r = row_of(record_type="lever", component=name)
    lev[name] = {"definition": P["levers"][name], "B": 199, "alone_single_process_central_h": P["lever_results"][name]["single_process_central_h"],
                 "alone_saved_single_process_h": P["lever_results"][name]["saved_single_process_h"],
                 "source": {"csv_line": ln, "meta_paths": ["projection.levers.%s" % name, "projection.lever_results.%s" % name]}}
    check("lever %s: csv row equals the meta definition and hours" % name, r["item"] == P["levers"][name]
          and abs(float(r["hours_central"]) - P["lever_results"][name]["single_process_central_h"]) < 5e-4, {"csv_line": ln})
par = TM["parallel"]["summary"]["2"]
check("K1: levers, single-process and 2-worker hours agree between csv line %d and meta" % ln_k1,
      K1["levers"] == LEVERS and abs(float(r_k1["hours_central"]) - K1["single_process_central_h"]) < 5e-4
      and "2 workers, min speed-up: %.1f h" % K1["parallel_central_h"]["2|min"] in r_k1["note"] and round(K1["parallel_central_h"]["2|min"], 1) == 37.3
      and K1["within_48h"]["2|min"] is True and K1["memory_rule_met"]["2"] is True,
      {"single_process_central_h": K1["single_process_central_h"], "two_workers_min_h": K1["parallel_central_h"]["2|min"],
       "two_workers_median_h": K1["parallel_central_h"]["2|median"]})
check("CV threshold grid of the trial: 20 candidates p = 0.90 to 0.995 in steps of 0.005, 1,000 draws",
      TM["cv_kernel"]["grid_assumption"].startswith("20 candidate thresholds p = 0.90 to 0.995 in steps of 0.005 and 1,000 draws")
      and r_cv["item"] == "CV threshold selection v2 kernel, 20 candidates, 1,000 draws", {"csv_line": ln_cv})
check("central scenario reruns 20 % of the screened sensitivity cost at full B",
      "20 % of screened sensitivity cost rerun at full B" in P["scenarios"]["central"], {"meta_path": "projection.scenarios.central"})
check("2 workers: memory rule met, 2 rounds run", par["fits"] is True and par["rounds_run"] == 2 and r_par["workers"] == "2", {"csv_line": ln_par})
counts = {"N1": 999, "N2": 999, "N3": 999, "bootstrap": 1000, "T_AND_null_median": 199, "sensitivity_screening": 199,
          "sensitivity_rerun_nulls": 999, "sensitivity_rerun_bootstraps": 1000, "parametric_cramer_von_mises_headline_rivers": 500,
          "power_injections_per_effect_size": 100}
check("spec replicate counts equal the D12 record of the trial meta",
      TM["decisions_applied"]["D12"].startswith("replicate counts B = 999 (N1, N2, N3), 1,000 (bootstraps), 199 (T_AND,null median and sensitivity screening), 500"),
      {"meta_path": "decisions_applied.D12"})
plan = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/77_p2_g1_decisions.py", "trial": bool(A.trial), "g0": C.G0,
    "decision": {"id": "G1-5", "date": "2026-09-11", "author_reply": "accept", "text": C.G1["G1-5"],
                 "spec": "design_spec_paper2_2026-09-11_r5.md (sections 4.9 and G1 decisions)"},
    "scope": "compute plan for P2 and P3 only; no P2 or later analysis before the author reports the companion reconstruction submission (D9)",
    "plan_key": "K1", "plan_description": K1["description"],
    "secondary_statistics_at_reduced_B": {"B": 199, "levers": lev},
    "replicate_counts_at_spec_values": dict(counts, source="spec D12 and 4.9; tables/p2_compute_trial_v2_meta.json decisions_applied.D12",
                                            note="primary nulls and bootstraps at the spec counts; only the three levers above reduce B"),
    "cv_threshold_grid": {"candidates": 20, "p_first": 0.90, "p_last": 0.995, "p_step": 0.005, "posterior_draws": 1000, "status": "unchanged (trial grid)",
                          "source": {"meta_path": "cv_kernel.grid_assumption", "csv_lines": {"kernel cv2_20_1000": ln_cv, "projection_variant v2, single process": ln_v2s,
                                                                                               "projection_variant v2, 2 workers, min speed-up": ln_v2p}}},
    "sensitivity_reruns": {"rerun_share_of_screened_sensitivities": 0.20, "rerun_B": {"nulls": 999, "bootstraps": 1000},
                           "status": "as in the central scenario of trial v2",
                           "source": {"meta_path": "projection.scenarios.central", "csv_lines": {"P2 reruns (count_central %s)" % r_rr2["count_central"]: ln_rr2,
                                                                                                 "P3 reruns (count_central %s)" % r_rr3["count_central"]: ln_rr3,
                                                                                                 "lever no_reruns (not applied)": ln_nr}}},
    "workers": {"pool": "fixed", "processes": 2, "speedup_min": {"P2": par["p2"]["min"], "P3": par["p3"]["min"]},
                "speedup_median": {"P2": par["p2"]["median"], "P3": par["p3"]["median"]}, "rounds_run": par["rounds_run"],
                "memory_gb": par["memory_gb"], "ram_min_gb": par["ram_min_gb"], "memory_rule_met": par["fits"],
                "source": {"csv_line": ln_par, "meta_path": "parallel.summary.2"}},
    "projected_wall_hours": {"single_process_central": {"P2": K1["P2_central_h"], "P3": K1["P3_central_h"], "P2_plus_P3": K1["single_process_central_h"]},
                             "two_workers_min_speedup_central": K1["parallel_central_h"]["2|min"],
                             "two_workers_median_speedup_central": K1["parallel_central_h"]["2|median"],
                             "limit_h": P["g1_status"]["limit_h"], "limit_source": "spec 4.9 (D19)", "within_limit_at_min_speedup": K1["within_48h"]["2|min"],
                             "source": {"csv_line": ln_k1, "meta_path": "projection.combinations.K1"}},
    "reference_K0": {"single_process_central_h": P["combinations"]["K0"]["single_process_central_h"],
                     "two_workers_min_speedup_central_h": P["combinations"]["K0"]["parallel_central_h"]["2|min"],
                     "source": {"csv_line": ln_k0, "meta_path": "projection.combinations.K0"}, "g1_status_csv_lines": [ln_g1a, ln_g1b]},
    "not_part_of_the_plan": ["lever no_reruns (K2)", "CV grids of 10 candidates or 500 draws (K3, K4)", "3 to 6 workers (not measured, memory rule)"],
    "trial_assumptions": {"meta_path": "projection.assumptions", "p3_costs": TM["projection"]["assumptions"][2], "parallel": TM["projection"]["assumptions"][5]},
    "inputs": {"compute_trial_v2_csv": inputs["compute_trial_v2_csv"], "compute_trial_v2_meta": inputs["compute_trial_v2_meta"]},
    "line_numbers": "csv line numbers count the header as line 1; each record occupies one line (checked)",
}
pj = json.dumps(plan, indent=1, ensure_ascii=False)
assert "\u2013" not in pj and "\u2014" not in pj
with open(OUT_PLAN, "w", encoding="utf-8") as f:
    f.write(pj)
log("compute plan K1: %s levers at B = 199; CV grid 20 candidates, 1,000 draws; rerun share 0.20; 2 workers; single process %.1f h, 2 workers %.1f h "
    "(min speed-up) and %.1f h (median); limit 48 h; csv lines K1 %d, levers %s, workers %d, CV kernel %d" % (
        len(LEVERS), K1["single_process_central_h"], K1["parallel_central_h"]["2|min"], K1["parallel_central_h"]["2|median"], ln_k1,
        [lev[n]["source"]["csv_line"] for n in LEVERS], ln_par, ln_cv))

# ------------------------------------------------------------------------------------------------ 5. master v3 meta
v2m = json.load(open(MASTER_V2_META, encoding="utf-8"))
cols2 = v2m["columns"]
newdesc = {
    "lagoon_decision_g1": "author's per-mouth lagoon decision at G1 (G1-1, 11 September 2026): keep (no lagoon exclusion), exclude (stays excluded "
                          "from set A: Köyceğiz 20680532), keep_with_sensitivity_exclusion (stays in set A and is excluded in the lagoon sensitivity "
                          "variant: Seyhan 20681925, Gediz 20644244)",
    "lagoon_decision_g1_reason": "reason of the decision, with the candidate facts of tables/p2_lagoon_candidates_v1.csv on the project mask and the "
                                 "native EMODnet 230 m grid",
    "set_a_sens_lagoon_excluded": "1 if the mouth belongs to set A of the lagoon sensitivity variant (G1-1): set A without Seyhan 20681925 and Gediz "
                                  "20644244 (57 mouths); 0 otherwise",
    "set_a_pre_g1": cols2["set_a_pre_g1"] + ". The G1-1 decisions change no membership, so this column is also set A after G1 (59 mouths)",
}
cols3 = {c: newdesc.get(c, cols2.get(c)) for c in HDR3}
check("column dictionary covers every v3 column", all(cols3[c] for c in HDR3), {"columns": len(cols3)})
non_keep = [{"hyriv": h, "name": byh[h]["river_basin_name"], "sea_r2": byh[h]["sea_r2"], "decision": DEC[h], "set_a_pre_g1": int(byh[h]["set_a_pre_g1"]),
             "set_a_sens_lagoon_excluded": int(SENS[h]), "reason": REASON[h]} for h in (SEYHAN, GEDIZ, KOYCEGIZ)]
meta = {
    "created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/77_p2_g1_decisions.py", "task": "G1 decisions (11 September 2026)", "trial": bool(A.trial),
    "g0": C.G0, "g1": C.G1,
    "source": {"csv": MASTER_V2, "sha256": v2_sha_before, "meta": MASTER_V2_META, "lagoon_candidates": CAND},
    "changes_from_v2": ["lagoon_decision_g1 filled at all 77 rows (G1-1)",
                        "new column lagoon_decision_g1_reason after lagoon_decision_g1",
                        "new column set_a_sens_lagoon_excluded after set_a_exclusion (lagoon sensitivity variant of set A)"],
    "unchanged": "every other cell of v2, including set_a_pre_g1, set_b, set_c, set_a_exclusion, lagoon_flag_pre_g1, lagoon_candidate_p1c and the "
                 "pairing columns (G1-2 confirms the water-body rule as implemented in code/70_p2_outlets_master.py)",
    "lagoon_decisions": {"counts": dec_counts, "not_keep": non_keep, "keep": "all other 74 mouths: no lagoon exclusion"},
    "sets": {"set_a_after_g1": {"n": sum(setA.values()), "by_sea": setA, "column": "set_a_pre_g1"},
             "set_a_lagoon_sensitivity": {"n": sum(setS.values()), "by_sea": setS, "column": "set_a_sens_lagoon_excluded",
                                          "excluded_from_set_a": [SEYHAN, GEDIZ]},
             "set_b": sum(r["set_b"] == "1" for r in R3), "set_c": sum(r["set_c"] == "1" for r in R3)},
    "izmit_availability_g1_3": izmit_note,
    "compute_plan_g1_5": OUT_PLAN,
    "open_not_decided": C.G1["open_not_decided"],
    "checks": CHECKS,
    "inputs": inputs,
    "outputs": {"csv": OUT_V3, "meta": OUT_V3_META, "compute_plan": OUT_PLAN, "log": LOGFILE},
    "columns": cols3,
    "notes": ["Numbers in the csv have no thousands separators, so the file stays machine-readable.",
              "No P2 or later analysis is run (schedule D9)."],
}
meta["runtime_s"] = round(time.time() - T0, 1)
mj = json.dumps(meta, indent=1, ensure_ascii=False)
assert "\u2013" not in mj and "\u2014" not in mj
with open(OUT_V3_META, "w", encoding="utf-8") as f:
    f.write(mj)
for p in (OUT_V3, OUT_V3_META, OUT_PLAN):
    t = open(p, encoding="utf-8").read()
    assert "\u2013" not in t and "\u2014" not in t, p
log("wrote %s (77 rows, %d columns; decisions %s; set A %d, lagoon sensitivity set A %d), %s and %s" % (
    OUT_V3, len(HDR3), json.dumps(dec_counts), sum(setA.values()), sum(setS.values()), OUT_V3_META, OUT_PLAN))
log("=== 77_p2_g1_decisions done in %.1f s; %d checks ok" % (time.time() - T0, len(CHECKS)))
