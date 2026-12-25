"""106_p2_ijc_fig11_tide_surge_level_roles.py  Figure 11 (provisional number, P3) of this study: roles of tide, surge and mean level in the joint water level at the river mouths of Türkiye.

Version
  v2 (25 September 2026). Review round 1 of the batch 2 previews (v1 kept as
  code/_prev/106_p2_ijc_fig11_tide_surge_level_roles_pre_review1_2026-09-25.py):
    - row 2 (blocking): the variables inside a sea band sit SLOT_PT = 4.9 pt apart, more than the largest marker extent (3.8 pt),
      and every category is at least n x SLOT_PT + 1 pt high, so no two items touch; marker shapes are scaled to one visual extent
      (the diamond was 41 % larger); the materiality asterisk is a centred glyph marker on the item's own line (it rode 2.4 pt high)
    - a dagger marks an item whose point lies outside its own 90 % interval (this happens by construction of the tables: see the
      notes); such items are listed in the notes and the values table
    - items with no row (or no finite value) get an "n/a" mark in their slot, a whole missing configuration a note in the panel, and
      every absent item is a not_drawn record of the values table and the notes (v1 dropped them without trace)
    - (d) and (f) use a ratio axis on a log scale (ticks such as 0.5, 1, 2, 5; the materiality thresholds 0.8 and 1.2 are ticks
      where they fit) instead of the natural-log ratio
    - both rows share one column grid (panel edges aligned; sea names of row 2 broken over two lines where long)
    - row 1: every marker is filled (the pale Marmara and Aegean rings of v1 were hard to see); the mouths with tide p99 of at least
      0.15 m are shown by a grey background band (they are contiguous because the mouths are ordered by tide p99 inside each sea);
      the marker size follows the mouth count (2.6 pt with 15 mouths, 1.9 pt with the 59 mouths of set A); x label "Mouths by sea,
      then tide p99"
    - keys: "National" dropped (the y axis names it); the interval key is text ("Bars: 90 % interval", both orientations); a key
      entry for the primary line (ratio 1, difference 0); "Surge (S)" as in Figure 3; italic E, N_J and A_null as in Figures 4, 5, 10
    - height 9.4 cm (v1 9.8 cm; brief about 9 cm)
    - real mode: the trend table must be the one recorded (SHA-256) in the p2_tables_read meta of the complete sensitivity table,
      and the jrp table must come from the same driver 80 run (run_summary); a mismatch refuses
  v1 (25 September 2026). First version, written in the batch 2 round while the real P2 run was still in progress; only the synthetic
  mode was run (layout preview from the bench tables).

Purpose
  One full-width figure (17.0 cm, provisional IJC width; 9.4 cm high) that shows, by sea, what the tide, the surge and the mean level
  do to the joint water level of the discharge and water-level drivers, with the quantities the analysis code already writes: row 1
  per mouth (RQ4 hypotheses of spec section 1), row 2 per sea (water-level rows of the sensitivity grid of spec 4.8 with the
  materiality rule). No statistic is recomputed here: every drawn number is a cell of a P2 or P3 table, the ratio of two cells of one
  row, or the exponential of a cell (the ratio bands). Where the spec defines no quantity for "the contribution of tide, surge and
  level term to the water level of joint events", the notes propose one and flag it for the author (see Proposal below).

Panels (Arial, at least 7 pt; boxed letters (a) to (f); outer frame as Figures 1, 2, 3 and 13; one column grid for both rows)
  (a) Tide, H4a, count: per set-A mouth, TWLd minus S difference in N_J(0.95) (h4a_diff_NJ of p2_dependence_trend_v1.csv, rows
      row_type 'mouth' of S00: the S08 run with TWLd as dependence variable minus the primary S run) with its paired water-year
      bootstrap 90 % interval (h4a_diff_NJ_lo, h4a_diff_NJ_hi). Mouths grouped by sea (Black Sea, Sea of Marmara, Aegean Sea,
      Mediterranean Sea, thin grey separators) and ordered by tide p99 within each sea; grey background band behind the mouths with
      tide p99 of at least 0.15 m (tide_p99_ge_0p15m = 1, the H4a split of spec section 1).
  (b) Tide, H4a, tail: the same for chi(0.95) (h4a_diff_chi, _lo, _hi). The code differences the ADJUSTED chi(0.95) (chi_adj_095 of
      the two runs); the axis says so (spec H4a writes chi(0.95); reported as a spec and code point).
  (c) Mean level, H4b: per mouth, slope difference of the annual water-level exceedance counts (days with H above u_H(0.95), each
      series at its own threshold) on TWL minus on TWLd (h4b_diff, _lo, _hi): quasi-Poisson log-rate slopes per decade
      (inference.count_trend_slopes, slope x 10), paired water-year bootstrap 90 % interval.
  (d) Dependence by sea: pooled E (N1) of the water-level sensitivities as a ratio to the primary S (statistic pooled_E of the complete
      p2_sensitivity table): sensitivity / primary on a log axis with the paired 90 % interval exp(diff_lo), exp(diff_hi) (diff_lo and
      diff_hi bound log(sensitivity / primary); diff itself is the linear difference, trap 1 of the schema map), for TWLd (S08), ST
      with the plain tide (S10) and ST with the corrected tide (S11); scopes Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea
      and national.
  (e) The same for pooled adjusted tau (statistic pooled_tau_adj): sensitivity minus primary (diff) with diff_lo, diff_hi (tau scale).
  (f) Joint return periods by sea: median A_null at the 1-year pair (statistic median_A_null, P3 rows of driver 80) of the
      alternative water-level pairs as a ratio to the primary (Q, TWLd): (Q, S) (S32, the derived pair of the primary replicates; S09
      is used only when S32 is absent), (Q, ST) plain tide (S10) and (Q, STcorr) corrected tide (S11), log axis, exp(diff_lo) to
      exp(diff_hi). S10 and S11 against (Q, TWLd) reflect mainly the level term and the upper-bound form of ST, not the tide (notes).
  In (d) to (f): marker shape = water-level variable, marker colour = sea (national: white with a black edge), asterisk = material
  under the rule of spec 4.8 (column material), dagger = point outside its own interval, "n/a" = no row or no finite value, dotted
  grey lines = the size floor of the materiality rule (ratio 0.8 and 1.2, plus or minus 0.05 in tau), dotted dark line = the primary
  (ratio 1, difference 0). Where a configuration was rerun at full B (rerun 1), the rerun row is drawn; the screening row is kept in
  the values table. Skipped configurations (S12 skew surge, S13 TWLd plus monthly mean sea level: no data set registered) are
  recorded in the values table and the notes, not drawn.

Inputs
  Real mode (default; --root tables, the real output folder; used later by the orchestrator, not by the author of this script):
    <root>/p2_sensitivity_v1[_rN].csv         the latest revision whose meta says sensitivity_rows_complete true and names
                                              code/80_p2_run_jrp.py (the first real P3 run writes it as p2_sensitivity_v1_r2.csv,
                                              trap 13)
    <root>/p2_dependence_trend_v1[_rN].csv   the revision whose meta names code/79_p2_run_dependence.py and whose SHA-256 equals
                                              the p2_tables_read record of that sensitivity meta (the P2 run whose rows it holds);
                                              without such a record (driver 80 before v6) the latest revision, noted in the meta
    <root>/p2_jrp_v1[_rN].csv                 the latest revision written by the same driver 80 run (equal run_summary in the metas;
                                              values table only: mouths behind each median A_null)
    The script refuses (exit code 2, nothing written, no folder made, no log) when one of the three is missing, when no sensitivity
    table is complete, when a meta says synthetic_input true, or when the provenance records disagree. The existence test uses file
    names only, so a refusal there opens no table.
  Synthetic mode (--synthetic; the layout preview):
    bench/bench_20260911_20260914_170347/p2/p2_dependence_trend_v1.csv and p2_sensitivity_v1.csv (P2 tables of the current code,
    79 v4 and runner v6; schema identical to the real run),
    bench/bench_20260911_20260914_130616/p3/p2_sensitivity_v1.csv (only its median_A_null rows, 80 v4) and p2_jrp_v1.csv.
    Synthetic-table rule (as for the P3 figures of this batch, schema map review/p2_p3_table_schema_map_v1.md): the P2 rows of the
    170347 bench plus the median_A_null rows of the 130616 bench form one sensitivity table of the current schema. No bench ran the
    water-level configurations, so stand-in rows are made in memory, in synthetic mode only: bench rows of another configuration are
    copied and relabelled (S15 -> S08, S01 -> S10, S02 -> S11 for the P2 statistics; S33 -> S10, S34 -> S11 for median_A_null) and a
    skipped row is added for S12 (P2) and S13 (P3). Every stand-in row carries its source in the column standin_source of the values
    table and in the notes. A stand-in is made only when the bench lacks the target configuration.
Outputs (never overwritten; k = first free version)
  Real mode:      figures/IJC/fig11_tide_surge_level_roles_ijc_v<k>.png, .pdf, _notes.md;
                  tables/IJC/figvalues/p2_fig11_tide_surge_level_roles_ijc_values_v<k>.csv with _meta.json;
                  review/p2_ijc_fig_checks_fig11_tide_surge_level_roles_ijc_v<k>.csv (IJC checker report);
                  logs/106_p2_ijc_fig11_tide_surge_level_roles.log.
  Synthetic mode: ONLY figures/IJC/_synthetic_previews/: fig11_tide_surge_level_roles_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md,
                  p2_fig11_tide_surge_level_roles_ijc_SYNTHETIC_values_v<k>.csv with _meta.json,
                  p2_ijc_fig_checks_fig11_tide_surge_level_roles_ijc_SYNTHETIC_v<k>.csv and
                  106_p2_ijc_fig11_tide_surge_level_roles_SYNTHETIC.log; every panel carries the diagonal watermark
                  "SYNTHETIC TEST DATA: LAYOUT PREVIEW". Nothing is written to figures/IJC/ proper, tables/, logs/ or review/.
                  (The notes are rendered once to the session scratch folder, p2_config.TOOL_CACHE_ROOT, before the final write,
                  as in code/91; that folder is outside the workspace.)

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  Retarget and page-decision sections (IJC widths, 12 figures); 1 (RQ4, H4a, H4b); 3.2 (S, TWLd, ST, TWL; level term L_y); 3.3 (tide
  p99); 4.1 (N_J(0.95)); 4.2 (chi(u), adjusted); 4.3 (pooled E); 4.6 (A_null at the 1-year pair); 4.7 (trend of annual counts,
  H4b); 4.8 (water-level rows of the sensitivity grid and materiality); 6 (house figure rules).

Proposal for the author (no table holds it; flagged in the notes)
  A direct decomposition of the water level at the joint events: for the matched pairs of S08 (TWLd as dependence variable, W1, set
  A), the TWLd value at the H peak split into surge S, tide (tide_dmax_utide_plain minus coef_mean), the constant L_ref and the
  remainder (tide and surge interaction of the v3 total water level), with TWL minus TWLd = L_y minus L_ref as the mean-level part;
  per sea the median share of each term and its water-year bootstrap band. It needs the joint-event dates, which no P2 table writes
  (a new event list from driver 79, or a recomputation of the observed matching with p2lib.events on the observed series only).

Usage
  cd Paper2_RiverMouths
  set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1
  python -B code/106_p2_ijc_fig11_tide_surge_level_roles.py --synthetic
  python -B code/106_p2_ijc_fig11_tide_surge_level_roles.py [--root tables]
  Development only: --synthetic --dev-dir <folder under the session scratch folder> writes the same synthetic outputs there instead
  of figures/IJC/_synthetic_previews (used to iterate the layout without adding preview versions).
  Exit codes: 0 done, 2 refused (real inputs missing, not real, or of different runs), 1 a check failed.
  Needs numpy, pandas, matplotlib, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle, p2_figstyle_ijc, p2_map_helpers,
  88_p2_ijc_fig_checks (p2lib is not imported).

Rules applied
  No driver is run; no cache/p2_p2_*, cache/p2_p3_* or logs/realrun_* file is read (input guard); outputs get new names; the style
  modules are imported, not edited. FI.write_notes and FI.write_values refuse any input named like a dependence, null, copula or
  return-period table (the gate G2 guard of batch 1), so this P3 figure writes its notes through p2_figstyle.write_notes under the IJC
  constants (the same text as FI.write_notes) and its values table with an equivalent writer whose meta states the real gate. Captions
  are the author's text: the notes hold facts only. Text: no en or em dashes, no double hyphen as a dash, British spelling, Türkiye,
  thousands separators, italic tau, chi, E, N_J and A_null.
"""
import os
import re
import sys
import json
import math
import time
import hashlib
import argparse

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here)
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
sys.dont_write_bytecode = True

import p2_config as C            # noqa: E402

SCRIPT = "code/106_p2_ijc_fig11_tide_surge_level_roles.py"
VERSION_NOTE = "v2 (25 September 2026)"
NAME_REAL = "fig11_tide_surge_level_roles_ijc"
NAME_SYN = "fig11_tide_surge_level_roles_ijc_SYNTHETIC"
LOG_STEM = "106_p2_ijc_fig11_tide_surge_level_roles"
PREVIEW_DIR = C.FIGURES + "/IJC/_synthetic_previews"
BENCH_P2 = C.BENCH + "/bench_20260911_20260914_170347/p2"       # P2 tables of the current code (79 v4, runner v6)
BENCH_P3 = C.BENCH + "/bench_20260911_20260914_130616/p3"       # P3 tables of 80 v4 (preferred P3 bench of the schema map)
WATERMARK = "SYNTHETIC TEST DATA:\nLAYOUT PREVIEW"
WATERMARK_GID = "p2_synthetic_watermark"
NA_GID = "p2_fig11_na"
FORBIDDEN_PREFIXES = ("p2_p2_", "p2_p3_", "realrun_")
SCRIPT_79, SCRIPT_80 = "79_p2_run_dependence.py", "80_p2_run_jrp.py"

TREND_BASE, SENS_BASE, JRP_BASE = "p2_dependence_trend_v1", "p2_sensitivity_v1", "p2_jrp_v1"
SCOPES = ("Black Sea", "Marmara", "Aegean", "Mediterranean", "national")      # table labels, drawing order (top to bottom in row 2)
P2_STATS = ("pooled_E", "pooled_tau_adj", "bh_share_N1", "pooled_E_storm", "bh_share_N3")

# water-level configurations of spec 4.8 (runner.sensitivity_grid): config -> (key label, marker, order in a category)
VAR_STYLE = {
    "S32": ("Surge (S)", "^", 0), "S09": ("Surge (S)", "^", 0),
    "S08": ("TWLd", "o", 1),
    "S10": ("ST, plain tide", "s", 2),
    "S11": ("ST, corrected tide", "D", 3),
    "S13": ("TWLd plus monthly mean sea level", "h", 4),
}
P2_CONFIGS = ("S08", "S10", "S11")                  # P2 statistics against the primary S (S00)
P3_CONFIGS = ("S32", "S10", "S11")                  # median_A_null against the primary (Q, TWLd); S09 replaces S32 only if S32 is absent
SKIP_CONFIGS = ("S12", "S13")                       # switches without a registered data set (runner.switch_available)

# synthetic stand-ins (target, factor, level, level_var, group, source configuration)
STANDINS = (("S08", "water level", "TWLd for dependence", "TWLd", "P2", "S15"),
            ("S10", "water level", "ST with the plain tide", "ST", "P2", "S01"),
            ("S11", "water level", "ST with the corrected tide", "STcorr", "P2", "S02"),
            ("S10", "water level", "ST with the plain tide", "ST", "P3", "S33"),
            ("S11", "water level", "ST with the corrected tide", "STcorr", "P3", "S34"))
SKIPPED_STANDINS = (("S12", "water level", "skew surge (tide p99 at least 0.15 m)", "SKEW", "all", "SKEW_SURGE", "skew surge"),
                    ("S13", "water level", "TWLd plus monthly mean sea level", "TWLd", "median_A_null", "MSL_MONTHLY",
                     "monthly mean sea level"))

MAT_RATIO = 0.20                                    # spec 4.8 size floor: |diff| > 20 % of the primary ratio
MAT_TAU = 0.05                                      # spec 4.8 size floor: 0.05 in tau

# layout in cm (figure 17.0 x HEIGHT_CM); one column grid for both rows
HEIGHT_CM = 9.4
COL_X0, COL_W, COL_GAP = 2.00, 3.853, 1.62          # left edge of the first column, panel width, gap (row 1 y labels)
COL_X = tuple(round(COL_X0 + i * (COL_W + COL_GAP), 3) for i in range(3))
Y_KEY_A = 9.04                                      # key line at the top (seas, tide band, interval)
Y1, H1 = 6.22, 2.50                                 # row 1 axes
Y_KEY_B1, Y_KEY_B2 = 5.54, 5.20                     # key lines of row 2 (variables and materiality; flags and reference lines)
Y2, H2 = 1.38, 3.55                                 # row 2 axes
ROW1_XLABEL = "Mouths by sea, then tide p99"
GROUP_GAP = 1.5                                     # empty slots between the sea groups of row 1
X_MARGIN1 = 1.4                                     # empty slots left of the first and right of the last mouth
MS1_MAX, MS1_MIN = 2.6, 1.9                         # row 1 marker size (pt across), scaled to the mouth pitch
MS2 = 3.2                                           # row 2 nominal marker size (pt)
SHAPE_SCALE = {"o": 1.0, "s": 0.92, "^": 1.15, "D": 0.85, "h": 1.0}   # one visual extent for the shapes (diamond path is 1.41 wide)
SLOT_PT = 4.9                                       # vertical spacing of the variables inside a category of row 2 (pt)
LETTER_GAP_PT = 1.2                                 # clearance between a panel letter and the highest item below it
MEW, MEW_SMALL, MEW_NAT = 0.3, 0.25, 0.6
LW_BAND1, LW_BAND2 = 0.45, 0.6
ASTERISK_PT, DAGGER_PT, FLAG_GAP_PT = 4.6, 4.6, 1.6
COL_BAND = "#555555"
COL_ZERO = "#555555"
COL_THRESH = "#9a9a9a"
COL_SEP = "#c8c8c8"
COL_KEY = "#7f7f7f"
COL_SHADE = "#e2e2e2"
COL_NA = "#666666"
RATIO_TICKS = (1, 0.8, 1.2, 0.5, 2, 0.2, 5, 0.1, 10, 20, 50, 100, 0.05, 200, 500, 1000, 0.02, 0.01, 0.7, 1.5, 0.6, 0.9, 1.1, 1.3,
               3, 0.3, 0.4, 4, 30, 0.25, 2.5)       # priority order of the ratio-axis ticks (kept where the labels do not collide)
SCOPE_TICK = {"Marmara": "Sea of\nMarmara", "Mediterranean": "Mediterranean\nSea"}


# ------------------------------------------------------------------------------------------------ small helpers
def say(msg):
    print(msg, flush=True)


def fnum(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return x


def revisions(folder, base):
    """(revision, path) of <folder>/<base>.csv and <base>_rN.csv, highest revision first (file names only; nothing is opened)."""
    pat = re.compile(r"^%s(?:_r(\d+))?\.csv$" % re.escape(base))
    out = []
    if os.path.isdir(folder):
        for f in os.listdir(folder):
            m = pat.match(f)
            if m:
                out.append((int(m.group(1) or 1), os.path.join(folder, f).replace("\\", "/")))
    return sorted(out, reverse=True)


def meta_of(csv_path):
    p = csv_path[:-4] + "_meta.json"
    if not os.path.exists(p):
        return None, p
    with open(p, encoding="utf-8") as f:
        return json.load(f), p


def guard_inputs(paths, synthetic):
    for p in paths:
        b = os.path.basename(p).lower()
        if b.startswith(FORBIDDEN_PREFIXES):
            raise ValueError("input not allowed (cache of the running computation or its log): %s" % p)
        if synthetic and not os.path.abspath(p).replace("\\", "/").startswith(os.path.abspath(C.BENCH).replace("\\", "/")):
            raise ValueError("synthetic mode reads the bench only: %s" % p)
    return list(paths)


def file_facts(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    st = os.stat(path)
    return {"path": path.replace("\\", "/"), "bytes": int(st.st_size), "mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(st.st_mtime)),
            "sha256": h.hexdigest()}


class Refused(Exception):
    pass


# ------------------------------------------------------------------------------------------------ inputs
def resolve_real(root):
    """Real mode: the three input tables of <root>, or Refused. Stage 1 uses file names only (a refusal there opens nothing); stage 2
    reads the metas (script, completeness, synthetic_input) and checks that the three tables belong together: the trend table is the
    one driver 80 recorded (SHA-256 in p2_tables_read of the complete sensitivity meta) and the jrp table comes from the same driver 80
    run (run_summary)."""
    root = os.path.abspath(root).replace("\\", "/")
    trend, sens, jrp = revisions(root, TREND_BASE), revisions(root, SENS_BASE), revisions(root, JRP_BASE)
    missing = [n for n, c in ((TREND_BASE + ".csv (P2, driver 79)", trend), (SENS_BASE + "[_rN].csv (complete, driver 80)", sens),
                              (JRP_BASE + ".csv (P3, driver 80)", jrp)) if not c]
    if missing:
        raise Refused("real input tables missing in %s: %s (Figure 11 needs the P2 trend table and the P3 outputs of driver 80)"
                      % (root, "; ".join(missing)))
    s_path = None
    for _, p in sens:
        m, _mp = meta_of(p)
        if m is not None and m.get("sensitivity_rows_complete") is True and str(m.get("script", "")).endswith(SCRIPT_80):
            s_path, s_meta = p, m
            break
    if s_path is None:
        raise Refused("no %s[_rN].csv in %s has a meta with sensitivity_rows_complete true written by code/%s (the P3 run writes it)"
                      % (SENS_BASE, root, SCRIPT_80))
    prov = {}
    rec = (s_meta.get("p2_tables_read") or {}).get(TREND_BASE + ".csv")
    t_cands = []
    for _, p in trend:
        m, _mp = meta_of(p)
        if m is not None and str(m.get("script", "")).endswith(SCRIPT_79):
            t_cands.append((p, m))
    if not t_cands:
        raise Refused("no %s in %s has a meta naming code/%s" % (TREND_BASE, root, SCRIPT_79))
    if rec and rec.get("sha256"):
        hit = [(p, m) for p, m in t_cands if file_facts(p)["sha256"] == rec["sha256"]]
        if not hit:
            raise Refused("the complete sensitivity table %s was built from the trend table %s (SHA-256 %s), which matches no %s "
                          "revision in %s: the P2 tables of different runs would be mixed" % (s_path, rec.get("path"),
                                                                                             rec["sha256"][:16], TREND_BASE, root))
        t_path, t_meta = hit[0]
        prov["trend"] = "SHA-256 equal to the p2_tables_read record of the sensitivity meta (%s)" % rec["sha256"][:16]
    else:
        t_path, t_meta = t_cands[0]
        prov["trend"] = ("NOT CHECKED: the sensitivity meta has no p2_tables_read record of %s.csv (driver 80 before v6); the latest "
                         "revision written by driver 79 is used" % TREND_BASE)
    j_cands = []
    for _, p in jrp:
        m, _mp = meta_of(p)
        if m is not None and str(m.get("script", "")).endswith(SCRIPT_80):
            j_cands.append((p, m))
    if not j_cands:
        raise Refused("no %s in %s has a meta naming code/%s" % (JRP_BASE, root, SCRIPT_80))
    run_s = s_meta.get("run_summary")
    if run_s:
        hit = [(p, m) for p, m in j_cands if m.get("run_summary") == run_s]
        if not hit:
            raise Refused("no %s revision in %s comes from the driver 80 run of %s (run_summary %s)" % (JRP_BASE, root, s_path, run_s))
        j_path, j_meta = hit[0]
        prov["jrp"] = "same driver 80 run as the sensitivity table (run_summary %s)" % os.path.basename(str(run_s))
    else:
        j_path, j_meta = j_cands[0]
        prov["jrp"] = "NOT CHECKED: the sensitivity meta has no run_summary; the latest jrp revision of driver 80 is used"
    for p, m in ((t_path, t_meta), (s_path, s_meta), (j_path, j_meta)):
        if m.get("synthetic_input") is not False:
            raise Refused("%s is not a real-run table (meta synthetic_input %r)" % (p, m.get("synthetic_input")))
    return dict(trend=t_path, sens=s_path, jrp=j_path, metas={"trend": t_meta, "sens": s_meta, "jrp": j_meta}, provenance=prov)


def resolve_synthetic():
    paths = dict(trend=BENCH_P2 + "/%s.csv" % TREND_BASE, sens_p2=BENCH_P2 + "/%s.csv" % SENS_BASE,
                 sens_p3=BENCH_P3 + "/%s.csv" % SENS_BASE, jrp=BENCH_P3 + "/%s.csv" % JRP_BASE)
    for k, p in paths.items():
        if not os.path.exists(p):
            raise FileNotFoundError("bench table missing: %s" % p)
    metas = {k: meta_of(p)[0] for k, p in paths.items()}
    for k, m in metas.items():
        assert m is not None and m.get("synthetic_input") is True, "bench table %s is not marked synthetic" % paths[k]
    assert metas["sens_p2"].get("sensitivity_rows_complete") is False and metas["sens_p3"].get("sensitivity_rows_complete") is True
    paths["metas"] = metas
    paths["provenance"] = {"trend": "synthetic mode: bench tables of two bench runs, combined by the synthetic-table rule (not checked)",
                           "jrp": "synthetic mode: bench 130616/p3 (not checked)"}
    return paths


def load_tables(paths, synthetic, log):
    import pandas as pd
    guard_inputs([v for k, v in paths.items() if k not in ("metas", "provenance")], synthetic)
    trend = pd.read_csv(paths["trend"])
    jrp = pd.read_csv(paths["jrp"])
    notes = []
    if synthetic:
        s2 = pd.read_csv(paths["sens_p2"])
        s3 = pd.read_csv(paths["sens_p3"])
        s3 = s3[s3["statistic"] == "median_A_null"].copy()
        sens = pd.concat([s2, s3], ignore_index=True, sort=False)
        sens["standin_source"] = ""
        sens["source_table"] = [paths["sens_p2"]] * len(s2) + [paths["sens_p3"]] * len(s3)
        add = []
        for tgt, factor, level, lvar, grp, src in STANDINS:
            is_p3 = grp == "P3"
            have = sens[(sens["config_id"] == tgt) & (sens["statistic"].isin(["median_A_null"] if is_p3 else list(P2_STATS)))]
            if len(have):
                continue
            rows = sens[(sens["config_id"] == src) & (sens["statistic"].isin(["median_A_null"] if is_p3 else list(P2_STATS)))].copy()
            assert len(rows), "stand-in source %s has no rows" % src
            rows["config_id"], rows["factor"], rows["level"], rows["level_var"] = tgt, factor, level, lvar
            rows["standin_source"] = "synthetic stand-in: bench rows of %s relabelled as %s" % (src, tgt)
            add.append(rows)
            notes.append("%s %s statistics: stand-in rows copied from bench configuration %s (%d rows)" % (tgt, grp, src, len(rows)))
        for tgt, factor, level, lvar, stat, switch, what in SKIPPED_STANDINS:
            if (sens["config_id"] == tgt).any() and (sens.loc[sens["config_id"] == tgt, "statistic"] == stat).any():
                continue
            row = {c: None for c in sens.columns}
            row.update(config_id=tgt, member="merra2", window="W1", mouth_set="set_a", resampling_unit="water", station="p1",
                       level_var=lvar, factor=factor, level=level, statistic=stat, scope="all",
                       rule="skipped: no %s data set registered in p2_config under the key %s (open item, G1)" % (what, switch),
                       rerun=0, standin_source="synthetic stand-in of the skipped row that the real run writes for %s" % tgt,
                       source_table="(made in memory, synthetic mode)")
            add.append(pd.DataFrame([row]))
            notes.append("%s: stand-in skipped row (statistic %s, scope all)" % (tgt, stat))
        if add:
            sens = pd.concat([sens] + add, ignore_index=True, sort=False)
        src_files = [paths["trend"], paths["sens_p2"], paths["sens_p3"], paths["jrp"]]
    else:
        sens = pd.read_csv(paths["sens"])
        sens["standin_source"] = ""
        sens["source_table"] = paths["sens"]
        src_files = [paths["trend"], paths["sens"], paths["jrp"]]
    for n in notes:
        log("synthetic rule: " + n)
    for k, v in paths["provenance"].items():
        log("provenance %s: %s" % (k, v))
    return trend, sens, jrp, src_files, notes


# ------------------------------------------------------------------------------------------------ data for the panels
def mouth_frame(trend):
    """S00 mouth rows of the trend table (H4a and H4b columns) ordered by sea, then tide p99, then hyriv, with x positions."""
    import numpy as np
    d = trend[(trend["row_type"] == "mouth") & (trend["config_id"] == "S00")].copy()
    assert len(d) > 0, "no S00 mouth rows in the trend table"
    assert d["hyriv"].is_unique, "duplicate S00 mouth rows in the trend table"
    unknown = sorted(set(d["sea"]) - set(SCOPES[:4]))
    assert not unknown, "unknown sea labels in the trend table: %s" % unknown
    d["sea_rank"] = d["sea"].map({s: i for i, s in enumerate(SCOPES[:4])})
    d = d.sort_values(["sea_rank", "tide_p99_m", "hyriv"], kind="mergesort").reset_index(drop=True)
    xs, x, bounds = [], 0.0, []
    for s in SCOPES[:4]:
        n = int((d["sea"] == s).sum())
        if n == 0:
            continue
        bounds.append((s, x, x + n - 1))
        xs += list(x + np.arange(n))
        x += n + GROUP_GAP
    d["x"] = xs
    return d, bounds


def tide_runs(d):
    """Background bands of row 1: runs of consecutive mouths (inside one sea group) with tide_p99_ge_0p15m = 1, as (x first, x last,
    sea, n). With the mouths ordered by tide p99 inside a sea, the flagged mouths form one run at the right end of each group."""
    runs = []
    flag = d["tide_p99_ge_0p15m"].astype(float).to_numpy() == 1
    xs, seas = d["x"].to_numpy(float), d["sea"].to_numpy()
    i, n = 0, len(d)
    while i < n:
        if not flag[i]:
            i += 1
            continue
        j = i
        while j + 1 < n and flag[j + 1] and seas[j + 1] == seas[i] and abs(xs[j + 1] - xs[j] - 1.0) < 1e-9:
            j += 1
        runs.append((float(xs[i]), float(xs[j]), str(seas[i]), j - i + 1))
        i = j + 1
    return runs


def pick_rows(sens, cid, stat):
    """Rows of one configuration and statistic by scope: the rerun rows (rerun 1) where present, else the screening rows; a
    configuration run twice without the flag keeps the last block (trap 3 of the schema map)."""
    import pandas as pd
    d = sens[(sens["config_id"] == cid) & (sens["statistic"] == stat)].copy()
    out = {}
    for scope in SCOPES:
        s = d[d["scope"] == scope]
        if not len(s):
            continue
        rr = pd.to_numeric(s["rerun"], errors="coerce").fillna(0)
        s2 = s[rr == 1] if (rr == 1).any() else s
        out[scope] = s2.iloc[-1]
    return out


PANELS = (("d", "pooled_E", "ratio"), ("e", "pooled_tau_adj", "tau"), ("f", "median_A_null", "ratio"))


def panel_configs(sens, pan):
    """Expected configurations of a row-2 panel (P2 list for d and e; S32 or S09, S10, S11 for f, plus S13 if it has real rows)."""
    have = set(sens["config_id"].astype(str))
    if pan in ("d", "e"):
        return list(P2_CONFIGS)
    cfgs = list(P3_CONFIGS)
    if "S32" not in have and "S09" in have:
        cfgs[0] = "S09"
    s13 = sens[(sens["config_id"] == "S13") & (sens["statistic"] == "median_A_null") & (sens["scope"].isin(SCOPES))]
    if len(s13):
        cfgs.append("S13")
    return cfgs


def sea_items(sens, log):
    """Row 2 items: list of dicts (panel, config, scope, value as drawn, interval as drawn, flags ...), the expected configurations
    of each panel and the records of what is not drawn (skipped configurations, S09 beside S32, screening rows replaced by reruns,
    configurations or scopes without a row, rows without a finite value)."""
    import numpy as np
    items, notdrawn, expected = [], [], {}
    for pan, stat, kind in PANELS:
        cfgs = panel_configs(sens, pan)
        expected[pan] = cfgs
        for cid in cfgs:
            rows = pick_rows(sens, cid, stat)
            if not rows:
                notdrawn.append(dict(panel=pan, statistic=stat, config_id=cid, scope="all scopes", rule="",
                                     reason="configuration not in the sensitivity table%s" % (
                                         " (driver 80 was run without --sens %s)" % cid if pan == "f" and cid in ("S10", "S11") else ""),
                                     standin_source="", source_table="", kind="config_missing"))
                continue
            standin = [str(r_.get("standin_source", "") or "") for r_ in rows.values() if str(r_.get("standin_source", "") or "")]
            for scope in SCOPES:
                if scope not in rows:
                    notdrawn.append(dict(panel=pan, statistic=stat, config_id=cid, scope=scope, rule="",
                                         reason="no row for this scope in the sensitivity table (n/a mark in the figure)%s" % (
                                             "; synthetic stand-in: the bench source configuration has no row for this scope" if standin else ""),
                                         standin_source="", source_table="", kind="scope_missing"))
                    continue
                r = rows[scope]
                prim, sen, diff = fnum(r["primary"]), fnum(r["sensitivity"]), fnum(r["diff"])
                dlo, dhi = fnum(r["diff_lo"]), fnum(r["diff_hi"])
                if np.isfinite(prim) and np.isfinite(sen) and np.isfinite(diff):
                    assert abs((sen - prim) - diff) <= 1e-6 * max(1.0, abs(diff)), ("diff is not sensitivity minus primary", cid, stat, scope)
                if kind == "ratio":
                    ok = np.isfinite(prim) and np.isfinite(sen) and prim > 0 and sen > 0
                    logr = math.log(sen / prim) if ok else float("nan")
                    val = sen / prim if ok else float("nan")
                    lo = math.exp(dlo) if np.isfinite(dlo) else float("nan")
                    hi = math.exp(dhi) if np.isfinite(dhi) else float("nan")
                    cmp_v, unit = logr, "ratio (sensitivity / primary)"
                else:
                    logr, val, lo, hi, cmp_v, unit = float("nan"), diff, dlo, dhi, diff, "tau (sensitivity minus primary)"
                outside = int(np.isfinite(cmp_v) and np.isfinite(dlo) and np.isfinite(dhi)
                              and (cmp_v < dlo - 1e-9 * max(1.0, abs(dlo)) or cmp_v > dhi + 1e-9 * max(1.0, abs(dhi))))
                it = dict(panel=pan, statistic=stat, kind=kind, config_id=cid, scope=scope, value=val, lo=lo, hi=hi, unit=unit,
                          log_ratio=logr, diff_lo=dlo, diff_hi=dhi, primary=prim, sensitivity=sen, diff=diff,
                          material=int(fnum(r["material"]) == 1), outside_interval=outside,
                          rerun=int(fnum(r["rerun"]) == 1), B_used=fnum(r["B_used"]), paired=fnum(r.get("paired")),
                          diff_scale=str(r.get("diff_scale", "")), rule=str(r.get("rule", "")),
                          standin_source=str(r.get("standin_source", "") or ""), source_table=str(r.get("source_table", "")),
                          level_label=str(r.get("level", "")), drawn=int(np.isfinite(val)))
                items.append(it)
                if not it["drawn"]:
                    notdrawn.append(dict(panel=pan, statistic=stat, config_id=cid, scope=scope, rule=it["rule"],
                                         reason="value not finite (primary or sensitivity missing or not positive; n/a mark in the figure)",
                                         standin_source=it["standin_source"], source_table=it["source_table"], kind="value_missing"))
    for cid in SKIP_CONFIGS:
        d = sens[sens["config_id"] == cid]
        for _, r in d.iterrows():
            if str(r.get("scope")) == "all":
                notdrawn.append(dict(panel="", statistic=str(r["statistic"]), config_id=cid, scope="all", rule=str(r.get("rule", "")),
                                     reason="skipped configuration (no data set registered)", standin_source=str(r.get("standin_source", "") or ""),
                                     source_table=str(r.get("source_table", "")), kind="skipped"))
    have = set(sens["config_id"].astype(str))
    if "S09" in have and "S32" in have:
        notdrawn.append(dict(panel="f", statistic="median_A_null", config_id="S09", scope="", rule="",
                             reason="S09 run as its own configuration; S32 (same analysis fields, primary replicates) is drawn",
                             standin_source="", source_table="", kind="alternative"))
    for pan, stat, kind in PANELS:
        for cid in expected[pan]:
            d = sens[(sens["config_id"] == cid) & (sens["statistic"] == stat)]
            if len(d) and (pd_num(d["rerun"]) == 1).any():
                for _, r in d[pd_num(d["rerun"]) != 1].iterrows():
                    notdrawn.append(dict(panel=pan, statistic=stat, config_id=cid, scope=str(r["scope"]), rule=str(r.get("rule", "")),
                                         reason="screening row; the rerun row at full B is drawn", standin_source=str(r.get("standin_source", "") or ""),
                                         source_table=str(r.get("source_table", "")), kind="screening"))
    n_exp = sum(len(v) * len(SCOPES) for v in expected.values())
    n_dr = sum(i["drawn"] for i in items)
    log("row 2 items: %d drawn of %d expected (%s); %d outside their own interval; %d records not drawn (%d missing items)"
        % (n_dr, n_exp, "; ".join("%s %s" % (p, ", ".join(c)) for p, c in expected.items()), sum(i["outside_interval"] for i in items),
           len(notdrawn), sum(1 for n in notdrawn if n["kind"] in ("config_missing", "scope_missing", "value_missing"))))
    for n in notdrawn:
        if n["kind"] in ("config_missing", "scope_missing", "value_missing"):
            log("  missing: panel %s %s %s %s: %s" % (n["panel"], n["statistic"], n["config_id"], n["scope"], n["reason"]))
    return items, expected, notdrawn


def pd_num(s):
    import pandas as pd
    return pd.to_numeric(s, errors="coerce").fillna(0)


def jrp_counts(jrp):
    """Mouths behind each median A_null of the sensitivity rows (driver 80 median_logA: combined sample, 1-year level, finite
    positive A_null, extrapolation flag 0), per pair and scope; values table only."""
    import numpy as np
    out = []
    d = jrp[(jrp["sample"] == "combined") & (jrp["level"] == "1yr")]
    for pair in sorted(set(d["pair"])):
        dp = d[d["pair"] == pair]
        for scope in SCOPES:
            ds = dp if scope == "national" else dp[dp["sea"] == scope]
            a = ds["A_null"].astype(float).to_numpy()
            fl = ds["extrapolation_flag"].astype(float).to_numpy()
            use = np.isfinite(a) & (a > 0) & (fl == 0)
            out.append(dict(pair=pair, scope=scope, n_mouths=int(len(ds)), n_used=int(use.sum()),
                            median_A_null_unflagged=float(np.exp(np.median(np.log(a[use])))) if use.any() else float("nan")))
    return out


# ------------------------------------------------------------------------------------------------ drawing helpers
def add_axes_cm(fig, x, y, w, h):
    import p2_figstyle_ijc as FI
    return FI.add_axes_cm(fig, x, y, w, h)


def watermark(ax, fs0=11.0, fill=0.94):
    """Large light diagonal watermark of the synthetic mode, centred in the panel; its font size is reduced in 0.25 pt steps until the
    whole rotated text lies inside fill x the panel box (so no part reaches another panel or the outer frame)."""
    fig = ax.figure
    t = ax.text(0.5, 0.5, WATERMARK, transform=ax.transAxes, ha="center", va="center", rotation=26, fontsize=fs0, fontweight="bold",
                color="#b8b8b8", alpha=0.55, zorder=0.6, clip_on=True, gid=WATERMARK_GID, linespacing=1.15)
    fs = fs0
    while True:
        fig.canvas.draw()
        ren = fig.canvas.get_renderer()
        e, b = t.get_window_extent(ren), ax.get_window_extent(ren)
        if (e.width <= fill * b.width and e.height <= fill * b.height) or fs <= 8.0:
            break
        fs -= 0.25
        t.set_fontsize(fs)
    return t


def sea_colour(scope):
    import p2_figstyle_ijc as FI
    return FI.SEA_COLOURS[FI.sea_display(scope)]


def scope_display(scope):
    import p2_figstyle_ijc as FI
    return "National" if scope == "national" else FI.sea_display(scope)


def glyph_path(ch, weight="normal"):
    """Filled outline of one Arial glyph, centred on its own bounding box, for use as a scatter marker (so a flag sits exactly on the
    line of its item; a text glyph with va='center' rides high)."""
    from matplotlib.textpath import TextPath
    from matplotlib.font_manager import FontProperties
    from matplotlib.path import Path
    tp = TextPath((0, 0), ch, size=10, prop=FontProperties(family="Arial", weight=weight))
    v = tp.vertices.copy()
    codes = tp.codes
    start = 0
    for i, c in enumerate(codes):                  # CLOSEPOLY vertices hold a placeholder (0, 0): move them to their subpath start,
        if c == Path.MOVETO:                       # so the marker scaling (largest vertex) sees the glyph only
            start = i
        elif c == Path.CLOSEPOLY:
            v[i] = v[start]
    ext = Path(v, codes).get_extents()
    v[:, 0] -= 0.5 * (ext.x0 + ext.x1)
    v[:, 1] -= 0.5 * (ext.y0 + ext.y1)
    return Path(v, codes)


_GLYPHS = {}


def glyph(name):
    if name not in _GLYPHS:
        _GLYPHS[name] = glyph_path("*", "bold") if name == "asterisk" else glyph_path("\u2020", "bold")
    return _GLYPHS[name]


def marker_ext(marker, size_pt):
    """Half width and half height (pt) of a scatter marker of nominal size size_pt (normalised matplotlib marker paths)."""
    from matplotlib.markers import MarkerStyle
    ms = MarkerStyle(marker)
    ext = ms.get_path().transformed(ms.get_transform()).get_extents()
    return size_pt * max(abs(ext.x0), abs(ext.x1)), size_pt * max(abs(ext.y0), abs(ext.y1))


def marker_half_pt(marker, size_pt):
    """Half the largest extent (pt) of a scatter marker of nominal size size_pt."""
    return max(marker_ext(marker, size_pt))


def shape_size(cid):
    m = VAR_STYLE[cid][1]
    return MS2 * SHAPE_SCALE.get(m, 1.0)


def letter_drop_pt(ax, t_let):
    """Distance (pt) from the top edge of the axes to the bottom of the boxed letter."""
    fig = ax.figure
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    bb, lb = ax.get_window_extent(ren), t_let.get_bbox_patch().get_window_extent(ren)
    px_pt = fig.dpi / 72.0
    return (bb.y1 - lb.y0) / px_pt, (lb.x1 - bb.x0) / bb.width, bb.height / px_pt


# ------------------------------------------------------------------------------------------------ row 1
def draw_row1(fig, d, bounds, runs, synthetic, log):
    import numpy as np
    import p2_figstyle_ijc as FI
    import p2_map_helpers as MH
    from matplotlib.ticker import MaxNLocator
    specs = (("(a)", "h4a_diff_NJ", "$\\mathit{N}_\\mathrm{J}$(0.95),\nTWLd minus S"),
             ("(b)", "h4a_diff_chi", "Adjusted $\\mathit{\\chi}$(0.95),\nTWLd minus S"),
             ("(c)", "h4b_diff", "Exceedance slope,\nTWL minus TWLd\n(log rate per decade)"))
    axes = []
    x_max = float(d["x"].max())
    x_lo, x_hi = -X_MARGIN1, x_max + X_MARGIN1
    pitch = (COL_W / 2.54 * 72.0) / (x_hi - x_lo)
    ms1 = float(np.clip(1.05 * pitch, MS1_MIN, MS1_MAX))
    mew1 = MEW if ms1 >= 2.3 else MEW_SMALL
    geo = dict(pitch_pt=round(pitch, 3), ms1_pt=round(ms1, 3), overlap_pt=round(max(0.0, ms1 + mew1 - pitch), 3), n_runs=len(runs))
    for (letter, col, ylab), x0 in zip(specs, COL_X):
        ax = add_axes_cm(fig, x0, Y1, COL_W, H1)
        FI.box_panel(ax)
        ax.set_xlim(x_lo, x_hi)
        t_let = FI.panel_letter(ax, letter)
        drop, let_xf, h_pt = letter_drop_pt(ax, t_let)
        v, lo, hi = (d[c].astype(float).to_numpy() for c in (col, col + "_lo", col + "_hi"))
        ok = np.isfinite(v)
        xs = d["x"].to_numpy(float)
        for a, b, _s, _n in runs:
            ax.axvspan(a - 0.5, b + 0.5, facecolor=COL_SHADE, edgecolor="none", lw=0, zorder=0.5, gid=MH.GID_BASEMAP)
        for i in np.flatnonzero(ok):
            if np.isfinite(lo[i]) and np.isfinite(hi[i]):
                ax.plot([xs[i]] * 2, [lo[i], hi[i]], color=COL_BAND, lw=LW_BAND1, solid_capstyle="butt", zorder=2.4)
        for s in SCOPES[:4]:
            m = ok & (d["sea"].to_numpy() == s)
            if m.any():
                ax.scatter(xs[m], v[m], s=ms1 ** 2, marker="o", facecolor=sea_colour(s), edgecolor="black", linewidths=mew1, zorder=3.0)
        ax.axhline(0.0, color=COL_ZERO, lw=0.6, ls=(0, (1, 1.5)), zorder=1.5)
        for (s0, a0, b0), (s1, a1, b1) in zip(bounds[:-1], bounds[1:]):
            ax.axvline(0.5 * (b0 + a1), color=COL_SEP, lw=0.45, zorder=1.2, gid=MH.GID_BASEMAP)
        # y range: data and the zero line under the letter stay LETTER_GAP_PT below it; elsewhere a small margin at the top
        allv = np.concatenate([v[ok], lo[np.isfinite(lo)], hi[np.isfinite(hi)], [0.0]])
        vmin, vmax = float(allv.min()), float(allv.max())
        span = max(vmax - vmin, 1e-9)
        bottom = vmin - 0.07 * span
        x_let = x_lo + let_xf * (x_hi - x_lo) + 1.0
        reg = (xs <= x_let)
        vreg = np.concatenate([v[ok & reg], hi[np.isfinite(hi) & reg], [0.0]])
        g = drop / h_pt + (0.5 * ms1 + LETTER_GAP_PT) / h_pt
        top_let = (float(vreg.max()) - g * bottom) / (1.0 - g)
        g2 = (0.5 * ms1 + 2.0) / h_pt
        top_all = (vmax - g2 * bottom) / (1.0 - g2)
        ax.set_ylim(bottom, max(top_let, top_all))
        ax.set_xticks([])
        ax.set_ylabel(ylab, fontsize=FI.FS_LABEL, labelpad=2.5, linespacing=1.1)
        ax.tick_params(axis="y", labelsize=FI.FS_BASE, length=2.5, width=0.6, pad=1.5)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 5, 10]))
        ax.text(0.5, -0.045, ROW1_XLABEL, transform=ax.transAxes, ha="center", va="top", fontsize=FI.FS_LABEL)
        if synthetic:
            watermark(ax)
        axes.append(ax)
        log("row 1 %s %s: %d mouths drawn (%d in the tide band), y %.4g to %.4g" % (letter, col, int(ok.sum()),
                                                                                   int((ok & (d["tide_p99_ge_0p15m"].astype(float).to_numpy() == 1)).sum()),
                                                                                   *ax.get_ylim()))
    log("row 1 geometry: mouth pitch %.2f pt, marker %.2f pt (edge %.2f pt), overlap of neighbours %.2f pt; %d tide bands %s"
        % (pitch, ms1, mew1, geo["overlap_pt"], len(runs), ["%s %d" % (s, n) for _a, _b, s, n in runs]))
    return axes, geo


# ------------------------------------------------------------------------------------------------ row 2
def row2_geometry(ax, t_let, n_max):
    """Common vertical geometry of row 2: top limit -h of the y axis (categories 0 to 4 at unit spacing, ending at 4.5 below) so
    that the letter bottom lies LETTER_GAP_PT above the highest marker of the first category and 0.8 pt above its top boundary;
    returns h, the category height u (pt) and the slot spacing (pt)."""
    drop, _xf, h_pt = letter_drop_pt(ax, t_let)
    m_half = max(marker_half_pt(VAR_STYLE[c][1], shape_size(c)) for c in ("S32", "S08", "S10", "S11"))
    slot = SLOT_PT
    h = 1.5
    for _ in range(60):
        u = h_pt / (len(SCOPES) - 0.5 + h)
        s_top = slot * (n_max - 1) / 2.0
        need = max(s_top + m_half + LETTER_GAP_PT, 0.5 * u + 0.8)
        h_new = (drop + need) / u
        if abs(h_new - h) < 1e-7:
            break
        h = h_new
    u = h_pt / (len(SCOPES) - 0.5 + h)
    return h, u, slot, m_half, drop


def fit_xlim(ax, kind, bounds_lo, bounds_hi, need_lo, need_hi, frac=0.05):
    """x limits (transformed scale: log10 for ratios) holding every value, band end and reference, with need_lo / need_hi points of
    room beyond given ends (markers, flags); solved by fixed-point iteration on the axes width."""
    T = (lambda x: math.log10(x)) if kind == "ratio" else (lambda x: x)
    iT = (lambda t: 10.0 ** t) if kind == "ratio" else (lambda t: t)
    a, b = min(T(x) for x in bounds_lo), max(T(x) for x in bounds_hi)
    span = max(b - a, 0.05 if kind == "ratio" else 0.01)
    w_pt = COL_W / 2.54 * 72.0
    xl, xr = a - frac * span, b + frac * span
    for _ in range(80):
        sc = (xr - xl) / w_pt
        nl = min([a - frac * span] + [T(x) - e * sc for x, e in need_lo])
        nr = max([b + frac * span] + [T(x) + e * sc for x, e in need_hi])
        if abs(nl - xl) < 1e-10 and abs(nr - xr) < 1e-10:
            break
        xl, xr = nl, nr
    return iT(xl), iT(xr)


def fmt_ratio(v):
    import p2_figstyle_ijc as FI
    if v >= 1000:
        return FI.fmt_thousands(int(round(v)))
    return ("%g" % v)


def ratio_ticks(ax):
    """Ticks of a ratio axis (log scale) in the priority order RATIO_TICKS, kept where the label stays at least 4 pt from the labels
    already kept and inside the panel (at most 6)."""
    from matplotlib.font_manager import FontProperties
    import p2_figstyle_ijc as FI
    fig = ax.figure
    ren = fig.canvas.get_renderer()
    px_pt = fig.dpi / 72.0
    prop = FontProperties(family="Arial", size=FI.FS_BASE)
    lo, hi = ax.get_xlim()
    bb = ax.get_window_extent(ren)
    kept = []
    for t in RATIO_TICKS:
        if not (lo < t < hi) or len(kept) >= 6:
            continue
        w = ren.get_text_width_height_descent(fmt_ratio(t), prop, ismath=False)[0]
        x = ax.transData.transform((t, 0.0))[0]
        if x - 0.5 * w < bb.x0 - 6 * px_pt or x + 0.5 * w > bb.x1 + 1 * px_pt:
            continue
        if all(abs(x - xk) >= 0.5 * (w + wk) + 4 * px_pt for _t, xk, wk in kept):
            kept.append((t, x, w))
    return sorted(t for t, _x, _w in kept)


def draw_row2(fig, items, expected, synthetic, log):
    import numpy as np
    import p2_figstyle_ijc as FI
    import p2_map_helpers as MH
    from matplotlib.ticker import MaxNLocator, FixedLocator, FuncFormatter, NullLocator, NullFormatter
    from matplotlib.transforms import blended_transform_factory
    specs = (("(d)", "d", "ratio", "Pooled $\\mathit{E}$ (N1),\nratio to S"),
             ("(e)", "e", "tau", "Pooled adjusted $\\mathit{\\tau}$,\ndifference to S"),
             ("(f)", "f", "ratio", "Median $\\mathit{A}_{\\mathrm{null}}$, 1-year pair,\nratio to (Q, TWLd)"))
    axes, lets = [], []
    for (letter, pan, kind, xlab), x0 in zip(specs, COL_X):
        ax = add_axes_cm(fig, x0, Y2, COL_W, H2)
        FI.box_panel(ax)
        if kind == "ratio":
            ax.set_xscale("log")
        lets.append(FI.panel_letter(ax, letter))
        axes.append(ax)
    present = {pan: [c for c in expected[pan] if any(i["panel"] == pan and i["config_id"] == c for i in items)] for pan in "def"}
    n_max = max([1] + [len(v) for v in present.values()])
    h, u, slot, m_half, drop = row2_geometry(axes[0], lets[0], n_max)
    need_u = n_max * slot + 1.0
    log("row 2 geometry: category height %.2f pt for %d variables at %.2f pt spacing (needs at least %.2f pt), largest marker %.2f pt, "
        "letter drop %.2f pt, headroom %.3f category units" % (u, n_max, slot, need_u, 2 * m_half, drop, h))
    if u < need_u:
        raise AssertionError("row 2 categories too low (%.2f pt) for %d variables at %.2f pt spacing" % (u, n_max, slot))
    used_vars, geo, flagged = [], dict(category_pt=round(u, 3), slot_pt=slot, n_max=n_max, marker_max_pt=round(2 * m_half, 3)), []
    for ax, t_let, (letter, pan, kind, xlab) in zip(axes, lets, specs):
        ax.set_ylim(len(SCOPES) - 0.5, -h)
        its = [i for i in items if i["panel"] == pan and i["drawn"]]
        cfgs = present[pan]
        n = len(cfgs)
        off_pt = {c: (k - (n - 1) / 2.0) * slot for k, c in enumerate(cfgs)}
        for c in cfgs:
            if VAR_STYLE[c][0] not in [VAR_STYLE[q][0] for q in used_vars]:
                used_vars.append(c)
        ref = 1.0 if kind == "ratio" else 0.0
        thr = (1.0 - MAT_RATIO, 1.0 + MAT_RATIO) if kind == "ratio" else (-MAT_TAU, MAT_TAU)
        lo_b, hi_b, need_lo, need_hi = [ref] + list(thr), [ref] + list(thr), [], []
        for it in its:
            it["y_slot"] = SCOPES.index(it["scope"]) + off_pt[it["config_id"]] / u
            mh = marker_ext(VAR_STYLE[it["config_id"]][1], shape_size(it["config_id"]))[0]
            lo_b.append(it["value"])
            hi_b.append(it["value"])
            if np.isfinite(it["lo"]) and np.isfinite(it["hi"]) and (kind != "ratio" or (it["lo"] > 0 and it["hi"] > 0)):
                lo_b.append(it["lo"])
                hi_b.append(it["hi"])
            nfl = it["material"] + it["outside_interval"]
            wfl = 0.0
            if nfl:
                wfl = FLAG_GAP_PT + (2 * marker_ext(glyph("asterisk"), ASTERISK_PT)[0] if it["material"] else 0.0) + \
                      (2 * marker_ext(glyph("dagger"), DAGGER_PT)[0] if it["outside_interval"] else 0.0) + (1.0 if nfl == 2 else 0.0)
            right_end = max(it["value"], it["hi"]) if np.isfinite(it["hi"]) else it["value"]
            need_hi.append((it["value"], mh + 2.0 + (wfl if right_end == it["value"] else 0.0)))
            if np.isfinite(it["hi"]) and right_end != it["value"]:
                need_hi.append((it["hi"], 2.0 + wfl))
            need_lo.append((it["value"], mh + 2.0))
        xl = fit_xlim(ax, kind, lo_b, hi_b, need_lo, need_hi)
        ax.set_xlim(*xl)
        yr = (len(SCOPES) - 0.5, -0.5)                  # reference lines over the categories only, not the headroom of the letter
        for t in thr:
            ax.plot([t, t], yr, color=COL_THRESH, lw=0.55, ls=(0, (1, 1.5)), zorder=1.4)
        ax.plot([ref, ref], yr, color=COL_ZERO, lw=0.6, ls=(0, (1, 1.5)), zorder=1.5)
        for k in range(len(SCOPES) - 1):
            ax.axhline(k + 0.5, color=COL_SEP if k < len(SCOPES) - 2 else "#9a9a9a", lw=0.45, zorder=1.2, gid=MH.GID_BASEMAP)
        for it in its:
            y = it["y_slot"]
            if np.isfinite(it["lo"]) and np.isfinite(it["hi"]):
                ax.plot([it["lo"], it["hi"]], [y, y], color=COL_BAND, lw=LW_BAND2, solid_capstyle="butt", zorder=2.4)
            nat = it["scope"] == "national"
            ax.scatter([it["value"]], [y], s=shape_size(it["config_id"]) ** 2, marker=VAR_STYLE[it["config_id"]][1],
                       facecolor="white" if nat else sea_colour(it["scope"]), edgecolor="black", linewidths=MEW_NAT if nat else MEW,
                       zorder=3.0)
        # flags: centred glyph markers on the item's own line, right of the marker or band end
        px_pt = fig.dpi / 72.0
        inv = ax.transData.inverted()
        for it in its:
            if not (it["material"] or it["outside_interval"]):
                continue
            y = it["y_slot"]
            yd = ax.transData.transform((it["value"], y))[1]
            mh = marker_ext(VAR_STYLE[it["config_id"]][1], shape_size(it["config_id"]))[0]
            x_end = ax.transData.transform((it["value"], y))[0] + mh * px_pt
            if np.isfinite(it["hi"]):
                x_end = max(x_end, ax.transData.transform((it["hi"], y))[0])
            xc = x_end + FLAG_GAP_PT * px_pt
            if it["material"]:
                hw = marker_ext(glyph("asterisk"), ASTERISK_PT)[0]
                xc += hw * px_pt
                ax.scatter([inv.transform((xc, yd))[0]], [y], s=ASTERISK_PT ** 2, marker=glyph("asterisk"), facecolor="black",
                           edgecolor="none", linewidths=0.0, zorder=3.2)
                xc += (hw + 1.0) * px_pt
            if it["outside_interval"]:
                xc += marker_ext(glyph("dagger"), DAGGER_PT)[0] * px_pt
                ax.scatter([inv.transform((xc, yd))[0]], [y], s=DAGGER_PT ** 2, marker=glyph("dagger"), facecolor="black",
                           edgecolor="none", linewidths=0.0, zorder=3.2)
                flagged.append(it)
        # n/a marks in the slots of present configurations without a drawn item; adjacent missing slots of one scope share one mark
        # (centred between them), tried at the left edge, then at the right edge, never over data or another mark
        nas = []
        for scope in SCOPES:
            ks = [k for k, c in enumerate(cfgs) if not any(i["config_id"] == c and i["scope"] == scope for i in its)]
            grp = []
            for k in ks:
                if grp and k != grp[-1] + 1:
                    nas.append((scope, list(grp)))
                    grp = []
                grp.append(k)
            if grp:
                nas.append((scope, list(grp)))
        placed = []
        tr = blended_transform_factory(ax.transAxes, ax.transData)
        w_pt = COL_W / 2.54 * 72.0
        ren = fig.canvas.get_renderer()
        for scope, grp in nas:
            y = SCOPES.index(scope) + float(np.mean([off_pt[cfgs[k]] for k in grp])) / u
            names = [cfgs[k] for k in grp]
            ok_side = None
            for xa, ha in ((2.5 / w_pt, "left"), (1.0 - 2.5 / w_pt, "right")):
                t = ax.text(xa, y, "n/a", transform=tr, ha=ha, va="center", fontsize=FI.FS_MIN, color=COL_NA, zorder=3.1,
                            gid=MH.GID_LEGEND)                     # excluded from data_hits while it is tested
                e = t.get_window_extent(ren)
                hits = MH.data_hits(ax, e, pad=0.5)
                if hits == 0 and not any(e.overlaps(p_.get_window_extent(ren)) for p_ in placed):
                    t.set_gid(NA_GID)
                    placed.append(t)
                    ok_side = ha
                    break
                t.remove()
            log("row 2 %s: n/a mark for %s %s: %s" % (letter, "+".join(names), scope,
                                                      ("placed at the %s edge" % ok_side) if ok_side else "NOT PLACED (no free side)"))
            if ok_side is None:
                raise AssertionError("n/a mark for %s %s in (%s) has no free place" % (names, scope, pan))
        missing_cfgs = [c for c in expected[pan] if c not in cfgs]
        if missing_cfgs:
            labs = [VAR_STYLE[c][0] for c in missing_cfgs]
            if set(missing_cfgs) >= {"S10", "S11"}:
                labs = [l for l in labs if not l.startswith("ST")] + ["ST"]
            ax.text(0.985, 1.0 - (drop - 7.0) / (H2 / 2.54 * 72.0), "n/a: " + ", ".join(labs), transform=ax.transAxes, ha="right",
                    va="center", fontsize=FI.FS_MIN, color=COL_NA, zorder=3.1, gid=NA_GID)
            log("row 2 %s: configurations without rows: %s (note in the panel)" % (letter, missing_cfgs))
        ax.set_yticks(range(len(SCOPES)))
        if pan == "d":
            ax.set_yticklabels([SCOPE_TICK.get(s, scope_display(s)) for s in SCOPES], fontsize=FI.FS_BASE)
            for lab in ax.get_yticklabels():
                lab.set_linespacing(0.95)
        else:
            ax.set_yticklabels([])
        ax.tick_params(axis="y", length=0, pad=3)
        ax.tick_params(axis="x", which="both", labelsize=FI.FS_BASE, length=2.5, width=0.6, pad=1.5)
        if kind == "ratio":
            tk = ratio_ticks(ax)
            ax.xaxis.set_major_locator(FixedLocator(tk))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt_ratio(v)))
            ax.xaxis.set_minor_locator(NullLocator())
            ax.xaxis.set_minor_formatter(NullFormatter())
        else:
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
        ax.set_xlabel(xlab, fontsize=FI.FS_LABEL, labelpad=2.0, linespacing=1.1)
        if synthetic:
            watermark(ax)
        log("row 2 %s: %d items, configurations %s, x %.4g to %.4g%s, material %d, outside their interval %d, n/a marks %d"
            % (letter, len(its), cfgs, xl[0], xl[1], (" (log axis, ticks %s)" % tk) if kind == "ratio" else "",
               sum(i["material"] for i in its), sum(i["outside_interval"] for i in its), len(placed)))
        geo["na_%s" % pan] = len(placed)
    used_vars.sort(key=lambda c: VAR_STYLE[c][2])
    return axes, used_vars, geo, flagged


def cm2fig(fig, x_cm, y_cm):
    W, H = fig.get_size_inches() * 2.54
    return x_cm / W, y_cm / H


def draw_keys(fig, used_vars, any_outside, log):
    import p2_figstyle_ijc as FI
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fs = FI.FS_BASE
    kw = dict(frameon=False, handletextpad=0.35, columnspacing=1.3, borderaxespad=0.0, borderpad=0.0, fontsize=fs, handlelength=1.0)
    blank = Line2D([], [], ls="none", marker=None)
    hA, lA = [], []
    for s in SCOPES[:4]:
        hA.append(Line2D([], [], ls="none", marker="o", markersize=MS2, markerfacecolor=sea_colour(s), markeredgecolor="black", markeredgewidth=MEW))
        lA.append(scope_display(s))
    hA.append(Patch(facecolor=COL_SHADE, edgecolor="none"))
    lA.append("Tide p99 at least 0.15 m")
    hA.append(blank)
    lA.append("Bars: 90 % interval")
    legA = fig.legend(hA, lA, loc="center", bbox_to_anchor=cm2fig(fig, 8.5, Y_KEY_A), ncol=len(hA), **kw)
    hB, lB = [blank], ["(d) to (f):"]
    for c in used_vars:
        m = VAR_STYLE[c][1]
        hB.append(Line2D([], [], ls="none", marker=m, markersize=shape_size(c), markerfacecolor=COL_KEY, markeredgecolor="black",
                         markeredgewidth=MEW))
        lB.append(VAR_STYLE[c][0])
    hB.append(Line2D([], [], ls="none", marker=glyph("asterisk"), markersize=ASTERISK_PT, markerfacecolor="black", markeredgecolor="none",
                     markeredgewidth=0.0))
    lB.append("Material difference")
    legB1 = fig.legend(hB, lB, loc="center", bbox_to_anchor=cm2fig(fig, 8.5, Y_KEY_B1), ncol=len(hB), **kw)
    hC, lC = [], []
    if any_outside:
        hC.append(Line2D([], [], ls="none", marker=glyph("dagger"), markersize=DAGGER_PT, markerfacecolor="black", markeredgecolor="none",
                         markeredgewidth=0.0))
        lC.append("Point outside its own interval")
    hC.append(Line2D([], [], color=COL_THRESH, lw=0.8, ls=(0, (1, 1.5))))
    lC.append("Materiality threshold")
    hC.append(Line2D([], [], color=COL_ZERO, lw=0.8, ls=(0, (1, 1.5))))
    lC.append("Primary (ratio 1, difference 0)")
    legB2 = fig.legend(hC, lC, loc="center", bbox_to_anchor=cm2fig(fig, 8.5, Y_KEY_B2), ncol=len(hC), **kw)
    for leg in (legA, legB1, legB2):
        for t in leg.get_texts():
            t.set_fontsize(fs)
    log("keys: A %d entries (%s), B1 %d entries (%s), B2 %d entries (%s)" % (len(hA), ", ".join(lA), len(hB), ", ".join(lB), len(hC), ", ".join(lC)))
    return [legA, legB1, legB2], dict(A=lA, B1=lB, B2=lC)


# ------------------------------------------------------------------------------------------------ layout checks
def live_boxes(fig, exclude_gid=WATERMARK_GID):
    import p2_map_helpers as MH
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    out = []
    for t in MH.live_texts(fig):
        if t.get_gid() == exclude_gid:
            continue
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue
        if t.get_gid() == MH.GID_LETTER and t.get_bbox_patch() is not None:
            e = t.get_bbox_patch().get_window_extent(ren)
        out.append((t, e))
    return out


def check_text_overlap(fig, log, pad_px=1.0):
    items = live_boxes(fig)
    bad = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i][1], items[j][1]
            if a.x0 < b.x1 + pad_px and b.x0 < a.x1 + pad_px and a.y0 < b.y1 + pad_px and b.y0 < a.y1 + pad_px:
                bad.append((items[i][0].get_text().replace("\n", " "), items[j][0].get_text().replace("\n", " ")))
    log("text overlap test: %d texts (watermark excluded), %d overlapping pairs%s" % (len(items), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("overlapping texts: %s" % bad[:8])
    return dict(n_texts=len(items), n_overlaps=0, ok=True)


def check_legends_clear(fig, legs, axes, log):
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    hits = [(n, i) for n, leg in enumerate(legs) for i, ax in enumerate(axes) if leg.get_window_extent(ren).overlaps(ax.get_window_extent(ren))]
    W, H = fig.canvas.get_width_height()
    import p2_map_helpers as MH
    inset = (MH.FRAME_LW + 0.4 + 2.0) * fig.dpi / 72.0   # outer frame stroke (edge offset 0.4 pt) plus 2 pt clearance
    out = []
    for n, leg in enumerate(legs):
        e = leg.get_window_extent(ren)
        if e.x0 < inset or e.x1 > W - inset or e.y0 < inset or e.y1 > H - inset:
            out.append((n, [round(float(v) / fig.dpi * 2.54, 2) for v in (e.x0, e.y0, e.x1, e.y1)]))
    log("key lines outside the panels: %s; inside the frame with 2 pt clearance: %s" % ("ok" if not hits else hits, "ok" if not out else out))
    if hits or out:
        raise AssertionError("key over a panel %s or too close to the frame %s" % (hits, out))
    return dict(outside_panels=True, inside_frame=True, n_keys=len(legs),
                widths_cm=[round(leg.get_window_extent(ren).width / fig.dpi * 2.54, 2) for leg in legs])


def check_letters(fig, axes, log):
    import p2_map_helpers as MH
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    out = {}
    for ax in axes:
        wm = [t for t in ax.texts if t.get_gid() == WATERMARK_GID]
        for t in wm:
            t.set_visible(False)
        for t in [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LETTER and t_.get_bbox_patch() is not None]:
            out[t.get_text()] = int(MH.data_hits(ax, t.get_bbox_patch().get_window_extent(ren), pad=1.0))
        for t in wm:
            t.set_visible(True)
    ok = all(v == 0 for v in out.values())
    log("panel letters over data (watermark excluded): %s -> %s" % (out, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("panel letter over data: %s" % out)
    return dict(data_hits=out, ok=ok)


def check_markers_inside(fig, axes, log, min_pt=0.3):
    """Every scatter marker (true half width and half height of its path, plus 0.4 pt) clear of the panel frame by min_pt."""
    import numpy as np
    import p2_map_helpers as MH
    fig.canvas.draw()
    px_pt = fig.dpi / 72.0
    out = {}
    for ax in axes:
        bb = ax.get_window_extent()
        worst = np.inf
        for coll in ax.collections:
            off = np.asarray(coll.get_offsets(), float)
            if not len(off):
                continue
            xy = ax.transData.transform(off)
            ext = coll.get_paths()[0].get_extents()
            sc = np.sqrt(coll.get_sizes()[0]) * px_pt
            rx = max(abs(ext.x0), abs(ext.x1)) * sc + 0.4 * px_pt
            ry = max(abs(ext.y0), abs(ext.y1)) * sc + 0.4 * px_pt
            m = min(np.min(np.concatenate([xy[:, 0] - bb.x0, bb.x1 - xy[:, 0]])) - rx,
                    np.min(np.concatenate([xy[:, 1] - bb.y0, bb.y1 - xy[:, 1]])) - ry) - 0.5 * MH.SPINE_LW * px_pt
            worst = min(worst, m / px_pt)
        let = [t.get_text() for t in ax.texts if t.get_gid() == MH.GID_LETTER]
        out[let[0] if let else str(id(ax))] = round(float(worst), 2)
    ok = all(v >= min_pt for v in out.values())
    log("markers clear of the panel frames (pt): %s -> %s" % (out, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("marker on a panel frame: %s" % out)
    return dict(min_clearance_pt=out, ok=ok)


def check_row2_spacing(fig, axes2, log, gap_min_pt=0.6):
    """Row 2: no two markers of one panel overlap (true path extents plus edges) and every flag glyph is nearer to its own item's
    line than to any other slot (vertical offset below 0.1 pt)."""
    import numpy as np
    fig.canvas.draw()
    px_pt = fig.dpi / 72.0
    worst, bad = np.inf, []
    for ax in axes2:
        pts = []
        for coll in ax.collections:
            off = np.asarray(coll.get_offsets(), float)
            if not len(off):
                continue
            ext = coll.get_paths()[0].get_extents()
            hx = 0.5 * (ext.x1 - ext.x0) * np.sqrt(coll.get_sizes()[0]) + 0.5 * float(np.max(coll.get_linewidths()) if len(coll.get_linewidths()) else 0)
            hy = 0.5 * (ext.y1 - ext.y0) * np.sqrt(coll.get_sizes()[0]) + 0.5 * float(np.max(coll.get_linewidths()) if len(coll.get_linewidths()) else 0)
            for xy in ax.transData.transform(off):
                pts.append((xy[0] / px_pt, xy[1] / px_pt, hx, hy))
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                a, b = pts[i], pts[j]
                gx = abs(a[0] - b[0]) - a[2] - b[2]
                gy = abs(a[1] - b[1]) - a[3] - b[3]
                g = max(gx, gy)
                worst = min(worst, g)
                if g < gap_min_pt:
                    bad.append((round(a[0], 1), round(a[1], 1), round(b[0], 1), round(b[1], 1), round(g, 2)))
    log("row 2 marker and flag spacing: smallest gap %.2f pt (needs %.2f pt)%s" % (worst, gap_min_pt, (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("row 2 markers or flags touch: %s" % bad[:6])
    return dict(min_gap_pt=round(float(worst), 3), ok=True)


def check_free_texts(fig, axes, log, pad_px=1.0):
    """Texts of the figure level (keys) do not enter a panel; axis labels stay outside every other panel."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    boxes = [ax.get_window_extent(ren) for ax in axes]
    bad = []
    texts = [t for leg in fig.legends for t in leg.get_texts()] + [ax.yaxis.label for ax in axes] + [ax.xaxis.label for ax in axes]
    texts += [t for ax in axes for t in ax.texts if t.get_text() == ROW1_XLABEL]
    for ax in axes:
        lo_, hi_ = sorted(ax.get_ylim())
        texts += [t for loc, t in zip(ax.get_yticks(), ax.get_yticklabels()) if lo_ <= loc <= hi_ and t.get_text().strip()]
    for t in texts:
        if not t.get_visible() or not t.get_text().strip():
            continue
        e = t.get_window_extent(ren)
        for i, b in enumerate(boxes):
            if e.x0 < b.x1 - pad_px and b.x0 < e.x1 - pad_px and e.y0 < b.y1 - pad_px and b.y0 < e.y1 - pad_px:
                bad.append((t.get_text().replace("\n", " "), i))
    log("labels and keys clear of the panels: %s" % ("ok" if not bad else bad[:6]))
    if bad:
        raise AssertionError("text inside a panel: %s" % bad[:6])
    return dict(ok=True)


def check_grid(axes1, axes2, log):
    """Both rows share one column grid (left and right panel edges equal within 0.01 cm)."""
    fig = axes1[0].figure
    W = fig.get_size_inches()[0] * 2.54
    e1 = [(round(float(a.get_position().x0 * W), 3), round(float(a.get_position().x1 * W), 3)) for a in axes1]
    e2 = [(round(float(a.get_position().x0 * W), 3), round(float(a.get_position().x1 * W), 3)) for a in axes2]
    ok = all(abs(p[0] - q[0]) < 0.01 and abs(p[1] - q[1]) < 0.01 for p, q in zip(e1, e2))
    log("column grid (cm): row 1 %s, row 2 %s -> %s" % (e1, e2, "aligned" if ok else "NOT ALIGNED"))
    if not ok:
        raise AssertionError("row grids not aligned")
    return dict(edges_cm=e1, ok=True)


# ------------------------------------------------------------------------------------------------ values and notes
DEFINITIONS = {
    "panel": "a to f as drawn; empty for records not drawn",
    "quantity": "h4a_diff_NJ, h4a_diff_chi, h4b_diff (row 1, trend table S00 mouth rows); pooled_E, pooled_tau_adj, median_A_null (row 2, "
                "sensitivity table); jrp_count (mouths behind the median A_null, not drawn); not_drawn records",
    "value": "as drawn. Row 1: the table cell (TWLd minus S difference in N_J(0.95); in adjusted chi(0.95); TWL minus TWLd slope difference "
             "of the annual exceedance counts, quasi-Poisson log-rate slope per decade). Row 2: sensitivity / primary for pooled_E and "
             "median_A_null (log axis), sensitivity minus primary (the diff cell) for pooled_tau_adj",
    "lo, hi": "90 % interval as drawn: row 1 the paired water-year bootstrap interval of the table (_lo, _hi); row 2 exp(diff_lo), "
              "exp(diff_hi) for pooled_E and median_A_null (diff_lo and diff_hi bound log(sensitivity / primary)), diff_lo, diff_hi for "
              "pooled_tau_adj",
    "log_ratio, diff_lo, diff_hi": "row 2: log(sensitivity / primary) and the interval cells of the sensitivity table",
    "outside_interval": "row 2: 1 when the point (log ratio, or diff for tau) lies outside [diff_lo, diff_hi]; drawn with a dagger",
    "x_or_slot": "row 1: x position of the mouth (sea groups with 1.5 empty slots between them); row 2: vertical position (category "
                 "index 0 Black Sea to 4 national plus the variable offset in category units)",
    "tide_p99_m, tide_p99_ge_0p15m": "tide p99 of the mouth (spec 3.3, P1 table through the trend table) and the H4a class (1: at least "
                                     "0.15 m, grey background band in row 1)",
    "material": "materiality verdict of spec 4.8 as written in the sensitivity table (1 material, asterisk)",
    "standin_source": "synthetic mode only: the bench configuration whose rows stand in for a configuration that no bench ran",
    "reason": "not_drawn rows: why the item is not drawn (skipped configuration, screening row, no row for the configuration or scope, "
              "value not finite)",
}


def build_values(d, items, notdrawn, jcounts):
    import numpy as np
    import pandas as pd
    rows = []
    unit1 = {"h4a_diff_NJ": "count", "h4a_diff_chi": "chi", "h4b_diff": "log rate per decade"}
    for pan, col in (("a", "h4a_diff_NJ"), ("b", "h4a_diff_chi"), ("c", "h4b_diff")):
        for _, r in d.iterrows():
            v = fnum(r[col])
            rows.append(dict(panel=pan, quantity=col, statistic=col, config_id="S00 (h4a: S08 minus S00)" if pan != "c" else "S00",
                             variable="TWLd minus S" if pan != "c" else "TWL minus TWLd", scope=r["sea"], sea_display=scope_display(r["sea"]),
                             hyriv=int(r["hyriv"]), x_or_slot=float(r["x"]), value=v, lo=fnum(r[col + "_lo"]), hi=fnum(r[col + "_hi"]),
                             unit=unit1[col], tide_p99_m=fnum(r["tide_p99_m"]), tide_p99_ge_0p15m=fnum(r["tide_p99_ge_0p15m"]),
                             h4b_slope_TWL=fnum(r["h4b_slope_TWL"]) if pan == "c" else np.nan,
                             h4b_slope_TWLd=fnum(r["h4b_slope_TWLd"]) if pan == "c" else np.nan,
                             drawn=int(np.isfinite(v)), source_table="trend", standin_source=""))
    for it in items:
        rows.append(dict(panel=it["panel"], quantity=it["statistic"], statistic=it["statistic"], config_id=it["config_id"],
                         variable=VAR_STYLE[it["config_id"]][0], scope=it["scope"], sea_display=scope_display(it["scope"]),
                         x_or_slot=it.get("y_slot", np.nan), value=it["value"], lo=it["lo"], hi=it["hi"], unit=it["unit"],
                         log_ratio=it["log_ratio"], diff_lo=it["diff_lo"], diff_hi=it["diff_hi"],
                         primary=it["primary"], sensitivity=it["sensitivity"], diff=it["diff"], diff_scale=it["diff_scale"],
                         material=it["material"], outside_interval=it["outside_interval"], rerun=it["rerun"], B_used=it["B_used"],
                         paired=it["paired"], rule=it["rule"], level_label=it["level_label"], drawn=it["drawn"],
                         source_table=os.path.basename(it["source_table"]) if it["source_table"] else "", standin_source=it["standin_source"]))
    for nd in notdrawn:
        rows.append(dict(panel=nd["panel"], quantity="not_drawn", statistic=nd["statistic"], config_id=nd["config_id"],
                         variable=VAR_STYLE.get(nd["config_id"], ("skew surge" if nd["config_id"] == "S12" else "",))[0], scope=nd["scope"],
                         sea_display=scope_display(nd["scope"]) if nd["scope"] in SCOPES else "",
                         rule=nd["rule"], reason=nd["reason"], drawn=0,
                         source_table=os.path.basename(nd["source_table"]) if nd["source_table"] and "/" in nd["source_table"] else nd["source_table"],
                         standin_source=nd["standin_source"]))
    for jc in jcounts:
        rows.append(dict(panel="", quantity="jrp_count", statistic="median_A_null mouths", config_id="S00", variable=jc["pair"],
                         scope=jc["scope"], sea_display=scope_display(jc["scope"]), value=jc["median_A_null_unflagged"], unit="A_null",
                         n_mouths=jc["n_mouths"], n_used=jc["n_used"], drawn=0, source_table="jrp", standin_source="",
                         reason="median A_null over the unflagged mouths with finite positive A_null (driver 80 median_logA), not drawn"))
    df = pd.DataFrame(rows)
    for c in ("hyriv", "n_mouths", "n_used", "material", "outside_interval", "rerun", "drawn"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce").round().astype("Int64")
    return df


def write_values(df, name, k, out_dir, inputs, scope, extra, synthetic):
    import pandas as pd  # noqa: F401
    import p2_figstyle_ijc as FI
    os.makedirs(out_dir, exist_ok=True)
    stem = "%s/p2_%s_values_v%d" % (out_dir, name, int(k))
    p_csv, p_meta, n = stem + ".csv", stem + "_meta.json", 2
    while os.path.exists(p_csv) or os.path.exists(p_meta):
        p_csv, p_meta = "%s_r%d.csv" % (stem, n), "%s_r%d_meta.json" % (stem, n)
        n += 1
    text = df.to_csv(index=False, float_format="%.6f", lineterminator="\n")
    FI.assert_text_rules([text], "values table", allow_turkey=True)
    data = text.encode("utf-8")
    sha = hashlib.sha256(data).hexdigest()
    gate = ("SYNTHETIC TEST DATA: bench tables of code/82 (synthetic series) and in-memory stand-in rows; layout preview only, no result "
            "of the real series" if synthetic else
            "P2 and P3 result tables of the real run (trend table of driver 79, complete sensitivity table and jrp table of driver 80), "
            "read after gate G2")
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, script_version=VERSION_NOTE, figure=name, version=int(k),
                journal=FI.JOURNAL, mode="synthetic" if synthetic else "real", scope=scope, gate=gate, definitions=DEFINITIONS,
                inputs={kk: file_facts(v) for kk, v in inputs.items()}, n_rows=int(len(df)), columns=list(df.columns),
                csv_bytes=len(data), csv_sha256=sha)
    meta.update(extra)
    mtxt = json.dumps(meta, indent=1, ensure_ascii=False, default=str)
    FI.assert_text_rules([mtxt], "values meta", allow_turkey=True)
    with open(p_csv, "xb") as f:
        f.write(data)
    with open(p_meta, "x", encoding="utf-8") as f:
        f.write(mtxt)
    return dict(csv=p_csv.replace("\\", "/"), meta=p_meta.replace("\\", "/"), sha256=sha, n_rows=int(len(df)))


TALLY_MARK = "IJCTALLYPLACEHOLDER"
STYLE_WIDTHS_OLD = "(template widths 8.3 and 12 and 17 cm)"
STYLE_WIDTHS_NEW = "(IJC widths 8.3 and 17 cm, provisional, spec r9 and r10 retarget section, consequence 2; the style layer also accepts 12 cm)"


def write_notes_checked(rec, drawn, data_files, counts, colours, extra, report, log):
    """The house notes file (p2_figstyle.write_notes under the IJC constants, with the extra fields of FI.write_notes) rendered once to
    the session scratch folder, fixed (PNG size with thousands separators, IJC widths), checked as a draft with the IJC checker, the
    tally filled in, written once (mode x), and checked again on the delivered files (report written); counts must agree."""
    import p2_figstyle as FS
    import p2_figstyle_ijc as FI
    final = rec["notes"]
    if os.path.exists(final):
        raise FileExistsError("never overwrite: %s" % final)
    stamp = time.strftime("%Y%m%d%H%M%S")
    tmp_dir = C.TOOL_CACHE_ROOT + "/ijc_fig11_notes_render/" + stamp
    os.makedirs(tmp_dir + "/render", exist_ok=False)
    os.makedirs(tmp_dir + "/draft", exist_ok=False)
    base = os.path.basename(final)
    tmp = "%s/render/%s" % (tmp_dir, base)
    guard_inputs(data_files, synthetic=False)
    FI.assert_text_rules(list(drawn), "notes (what is drawn)", allow_turkey=True)
    ex = dict(journal=FI.JOURNAL, widths_ijc_cm="8.3 single column, 17.0 full width (12.0 intermediate allowed by the style layer)",
              widths_status=FI.WIDTHS_STATUS,
              width_this_figure="%.2f cm (%s)" % (rec["width_cm"], rec.get("width_label") or FI.width_label(rec["width_cm"])),
              max_height_cm=FI.MAX_HEIGHT_CM, min_font_pt=FI.MIN_FONT_PT,
              font_sizes_pt="minimum %.1f, legend %.1f, base %.1f, label %.1f, panel letter %.1f; mathtext scripts at 0.7 of the text size" % (
                  FI.FS_MIN, FI.FS_LEGEND, FI.FS_BASE, FI.FS_LABEL, FI.FS_TITLE),
              ijc_file_checks="PNG, PDF and this notes file: %s (code/88_p2_ijc_fig_checks.py through FI.check_files)" % TALLY_MARK)
    ex.update(extra)
    FI.assert_text_rules([str(v) for v in ex.values()], "notes (other)", allow_turkey=True)
    with FI.ijc_constants():
        FS.write_notes(dict(rec, notes=tmp), drawn, data_files=data_files, counts=counts, colours=colours, colormaps=(),
                       layout_checks=None, script=SCRIPT, extra=ex)
    with open(tmp, encoding="utf-8") as f:
        txt = f.read()
    old = "%d x %d px" % (rec["png_px"][0], rec["png_px"][1])
    new = "%s x %s px" % (FI.fmt_thousands(rec["png_px"][0]), FI.fmt_thousands(rec["png_px"][1]))
    assert txt.count(old) == 1, (old, txt.count(old))
    txt = txt.replace(old, new)
    assert txt.count(STYLE_WIDTHS_OLD) == 1, "style line of the house writer changed"
    txt = txt.replace(STYLE_WIDTHS_OLD, STYLE_WIDTHS_NEW)
    assert txt.count(TALLY_MARK) == 1, "tally placeholder missing"
    draft = "%s/draft/%s" % (tmp_dir, base)
    with open(draft, "x", encoding="utf-8") as f:
        f.write(txt)
    _, _, s0 = FI.check_files([rec["png"], rec["pdf"], draft], write=False)
    tally = "%d fail, %d warn, %d pass, %d info" % (s0["fail"], s0["warn"], s0["pass"], s0["info"])
    log("IJC file checks of PNG, PDF and the draft notes: %s%s" % (tally, ("; warn: %s" % s0["warn_rows"][:4]) if s0["warn_rows"] else ""))
    txt = txt.replace(TALLY_MARK, tally + ((" (warnings: %s)" % "; ".join(w.split(": ", 1)[-1] for w in s0["warn_rows"][:4])) if s0["warn_rows"] else ""))
    FI.assert_text_rules([txt], "notes (final)", allow_turkey=True)
    with open(final, "x", encoding="utf-8") as f:
        f.write(txt)
    log("notes written once to %s (rendered at %s)" % (final, tmp))
    _, path, s1 = FI.check_files([rec["png"], rec["pdf"], final], out=report, write=True, log=log)
    got = tuple(s1[k] for k in ("fail", "warn", "pass", "info"))
    want = tuple(s0[k] for k in ("fail", "warn", "pass", "info"))
    assert got == want, "checker tally of the delivered files %s differs from the notes %s" % (got, want)
    log("IJC file checks of the delivered PNG, PDF and notes: %s (same as in the notes); report %s" % (tally, path))
    if s1["fail"]:
        raise AssertionError("IJC file checks failed: %s" % s1["fail_rows"][:6])
    return final, s1, str(path).replace("\\", "/")


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study, IJC Figure 11: roles of tide, surge and mean level in the joint water level")
    ap.add_argument("--root", default=C.TABLES, help="folder of the real P2 and P3 tables (default tables/)")
    ap.add_argument("--synthetic", action="store_true", help="layout preview from the bench tables; writes only to figures/IJC/_synthetic_previews")
    ap.add_argument("--dev-dir", default=None, help="development only, with --synthetic: write the preview to this folder under the "
                    "session scratch folder instead of figures/IJC/_synthetic_previews")
    args = ap.parse_args(argv)
    out_dir = PREVIEW_DIR
    if args.dev_dir:
        if not args.synthetic:
            say("--dev-dir needs --synthetic")
            return 2
        out_dir = os.path.abspath(args.dev_dir).replace("\\", "/")
        if not out_dir.startswith(os.path.abspath(C.TOOL_CACHE_ROOT).replace("\\", "/")):
            say("--dev-dir must lie under the session scratch folder %s" % C.TOOL_CACHE_ROOT)
            return 2
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    synthetic = bool(args.synthetic)

    # inputs first: a refusal writes nothing and makes no folder
    if synthetic:
        paths = resolve_synthetic()
    else:
        try:
            paths = resolve_real(args.root)
        except Refused as exc:
            say("REFUSED (exit 2, nothing written): %s" % exc)
            return 2

    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import p2_figstyle_ijc as FI
    import p2_map_helpers as MH

    if synthetic:
        name = NAME_SYN
        figures_dir = values_dir = out_dir
        os.makedirs(out_dir, exist_ok=True)
        log_path = out_dir + "/%s_SYNTHETIC.log" % LOG_STEM
        log = C.logger(log_path)
    else:
        name = NAME_REAL
        FI.ensure_dirs()
        figures_dir, values_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        log = FI.logger(LOG_STEM)
        log_path = C.LOGS + "/%s.log" % LOG_STEM
    T0 = time.time()
    log("=== %s %s (%s mode; %s)" % (SCRIPT, VERSION_NOTE, "synthetic" if synthetic else "real", " ".join(sys.argv[1:])))
    if synthetic and os.path.abspath(args.root) != os.path.abspath(C.TABLES):
        log("--root %s ignored in synthetic mode (the bench folders are named in the script)" % args.root)
    k = FI.next_version(name, figures_dir=figures_dir)
    log("figure %s version v%d (first free) in %s" % (name, k, figures_dir))

    trend, sens, jrp, src_files, syn_notes = load_tables(paths, synthetic, log)
    d, bounds = mouth_frame(trend)
    runs = tide_runs(d)
    n_by_sea = {s: int((d["sea"] == s).sum()) for s in SCOPES[:4]}
    log("row 1: %d S00 mouth rows (%s)" % (len(d), ", ".join("%s %d" % (s, n) for s, n in n_by_sea.items())))
    items, expected, notdrawn = sea_items(sens, log)
    jcounts = jrp_counts(jrp)

    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT_CM)
    ax1, geo1 = draw_row1(fig, d, bounds, runs, synthetic, log)
    ax2, used_vars, geo2, flagged = draw_row2(fig, items, expected, synthetic, log)
    legs, key_labels = draw_keys(fig, used_vars, bool(flagged), log)
    FI.outer_frame(fig)
    axes = ax1 + ax2
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = check_text_overlap(fig, log)
    free = check_free_texts(fig, axes, log)
    letters = check_letters(fig, axes, log)
    legc = check_legends_clear(fig, legs, axes, log)
    mclear = check_markers_inside(fig, axes, log)
    spacing = check_row2_spacing(fig, ax2, log)
    grid = check_grid(ax1, ax2, log)
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, expect_width_cm="full", metadata=dict(Author="Anonymous"))
    assert rec["version"] == k, (rec["version"], k)
    for key_ in ("png", "pdf", "notes"):
        rec[key_] = str(rec[key_]).replace("\\", "/")
    plt.close(fig)

    # values table
    df = build_values(d, items, notdrawn, jcounts)
    inputs = {"trend": paths["trend"], "jrp": paths["jrp"]}
    if synthetic:
        inputs.update(sens_p2=paths["sens_p2"], sens_p3=paths["sens_p3"])
    else:
        inputs["sensitivity_complete"] = paths["sens"]
    scope = ("Figure 11: H4a (TWLd minus S differences in N_J(0.95) and adjusted chi(0.95) per mouth), H4b (TWL minus TWLd slope "
             "difference of the annual exceedance counts per mouth), and the water-level rows of the sensitivity grid by sea (pooled E "
             "and median A_null at the 1-year pair as ratios to the primary, pooled adjusted tau as a difference) with the materiality "
             "verdicts")
    extra_meta = dict(spec="design_spec_paper2_2026-09-11_r10.md: 1 (RQ4), 3.2, 3.3, 4.1, 4.2, 4.3, 4.6, 4.7, 4.8, 6",
                      synthetic_rule=syn_notes if synthetic else "not applicable (real mode)",
                      provenance=paths["provenance"],
                      input_metas={kk: {"script": (m or {}).get("script"), "version": (m or {}).get("version"), "created": (m or {}).get("created"),
                                        "synthetic_input": (m or {}).get("synthetic_input"),
                                        "sensitivity_rows_complete": (m or {}).get("sensitivity_rows_complete"),
                                        "run_summary": (m or {}).get("run_summary")}
                                   for kk, m in paths["metas"].items()},
                      figure_files=dict(png=rec["png"], pdf=rec["pdf"], notes=rec["notes"]))
    vals = write_values(df, name, k, values_dir, inputs, scope, extra_meta, synthetic)
    log("values table %s (%s rows)" % (vals["csv"], FI.fmt_thousands(vals["n_rows"])))

    # notes
    it_d = [i for i in items if i["drawn"]]
    miss = [n_ for n_ in notdrawn if n_["kind"] in ("config_missing", "scope_missing", "value_missing")]
    counts = {"mouths_row1": int(len(d)), "mouths_by_sea": n_by_sea,
              "mouths_tide_p99_at_least_0p15m": int((d["tide_p99_ge_0p15m"].astype(float) == 1).sum()),
              "row1_marker_pt": geo1["ms1_pt"], "row1_mouth_pitch_pt": geo1["pitch_pt"],
              "row2_items_expected": {p: len(expected[p]) * len(SCOPES) for p in "def"},
              "row2_items_drawn": {p: sum(1 for i in it_d if i["panel"] == p) for p in "def"},
              "row2_material": {p: sum(1 for i in it_d if i["panel"] == p and i["material"]) for p in "def"},
              "row2_outside_interval": {p: sum(1 for i in it_d if i["panel"] == p and i["outside_interval"]) for p in "def"},
              "row2_missing_items": len(miss),
              "records_not_drawn": len(notdrawn)}
    cfg_d = {p: [c for c in expected[p] if any(i["config_id"] == c and i["panel"] == p for i in it_d)] for p in "def"}
    nd_groups = {}
    for n_ in notdrawn:
        nd_groups.setdefault((n_["panel"], n_["config_id"], n_["statistic"], n_["reason"]), []).append(scope_display(n_["scope"]) if n_["scope"] in SCOPES else n_["scope"])
    nd_text = "; ".join("%s%s %s (%s): %s" % (("(%s) " % p_) if p_ else "", c_, st_, ", ".join(sc_), rs_) for (p_, c_, st_, rs_), sc_ in nd_groups.items())
    out_text = "; ".join("(%s) %s %s: point %.4g, interval %.4g to %.4g (%s)" % (
        i["panel"], i["config_id"], scope_display(i["scope"]), i["value"], i["lo"], i["hi"],
        "log ratio %.4f outside diff_lo %.4f to diff_hi %.4f" % (i["log_ratio"], i["diff_lo"], i["diff_hi"]) if i["kind"] == "ratio"
        else "diff %.4f outside %.4f to %.4f" % (i["diff"], i["diff_lo"], i["diff_hi"])) for i in it_d if i["outside_interval"])
    drawn = []
    if synthetic:
        drawn.append("SYNTHETIC TEST DATA, LAYOUT PREVIEW ONLY: every panel carries the watermark 'SYNTHETIC TEST DATA: LAYOUT PREVIEW'; "
                     "the numbers come from the bench tables of code/82 (synthetic series) and from in-memory stand-in rows, not from "
                     "the real series.")
    drawn += [
        "Layout: 17.0 cm x %.1f cm; row 1 panels (a) to (c) per mouth, row 2 panels (d) to (f) per sea, both rows on one column grid "
        "(panel edges %s cm); three key lines (top: seas, tide band, interval bars; between the rows: water-level variables and "
        "materiality, then the dagger, the materiality threshold and the primary line); outer frame." % (HEIGHT_CM, grid["edges_cm"]),
        "(a) h4a_diff_NJ with h4a_diff_NJ_lo and h4a_diff_NJ_hi of p2_dependence_trend_v1.csv, rows row_type mouth and config_id S00: the "
        "TWLd minus S difference in N_J(0.95) (S08 run minus the primary S run) with its paired water-year bootstrap 90 %% interval, %d "
        "mouths." % int(np.isfinite(d["h4a_diff_NJ"].astype(float)).sum()),
        "(b) h4a_diff_chi with its interval, same rows: the difference in the adjusted chi(0.95) (chi_adj_095 of both runs).",
        "(c) h4b_diff with its interval, same rows: TWL minus TWLd slope difference of the annual counts of days with H above u_H(0.95) "
        "(each series at its own threshold), quasi-Poisson log-rate slopes per decade.",
        "Row 1 x axis: mouths grouped by sea (Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea; grey separators; 1.5 empty "
        "slots between groups), ordered by tide_p99_m within a sea, then by hyriv; no x values. Every marker filled in the sea colour "
        "with a black edge, %.2f pt across for a mouth pitch of %.2f pt (the size follows the mouth count, 1.9 to 2.6 pt). Grey "
        "background band behind the mouths with tide_p99_ge_0p15m 1 (%d bands: %s). Dotted dark line at zero."
        % (geo1["ms1_pt"], geo1["pitch_pt"], len(runs), ", ".join("%s %d mouths" % (scope_display(s), n) for _a, _b, s, n in runs) or "none"),
        "(d) statistic pooled_E of the sensitivity table: sensitivity / primary on a log axis with exp(diff_lo) to exp(diff_hi) (the "
        "paired 90 %% interval of the log ratio) for %s against the primary S (S00), scopes Black Sea, Sea of Marmara, Aegean Sea, "
        "Mediterranean Sea, national." % ", ".join(cfg_d["d"]),
        "(e) statistic pooled_tau_adj: diff (sensitivity minus primary) with diff_lo and diff_hi, configurations %s." % ", ".join(cfg_d["e"]),
        "(f) statistic median_A_null (P3 rows of driver 80; median over the unflagged mouths of the combined sample at the 1-year pair): "
        "sensitivity / primary on a log axis with exp(diff_lo) to exp(diff_hi) for %s against the primary pair (Q, TWLd)." % ", ".join(cfg_d["f"]),
        "Row 2 markers: shape by water-level variable (triangle Surge (S), circle TWLd, square ST with the plain tide, diamond ST with the "
        "corrected tide; sizes scaled to one visual extent, at most %.2f pt), face in the sea colour, national white with a black "
        "edge; variables %.2f pt apart inside a sea band of %.2f pt. Asterisk (a centred glyph on the item's line, right of the marker "
        "or band end) where the column material is 1; dagger where the point lies outside its own interval; n/a where the "
        "configuration has no row or no finite value for the scope. Dotted grey lines at the size floor of the materiality rule of spec "
        "4.8 (ratio 0.8 and 1.2 in (d) and (f), minus and plus 0.05 in (e)); dotted dark line at the primary (ratio 1, difference 0). "
        "A rerun row (rerun 1) replaces its screening row where present." % (geo2["marker_max_pt"], geo2["slot_pt"], geo2["category_pt"]),
        "Points outside their own interval (dagger; the point is the ratio of the two cells primary and sensitivity, while diff_lo and "
        "diff_hi are bootstrap percentiles of the log ratio, and for pooled E the bands use +0.5 offsets that the point does not use): %s."
        % (out_text or "none"),
        "Not drawn (values table rows quantity not_drawn): %s." % (nd_text if notdrawn else "none"),
    ]
    colours = {FI.sea_display(s): FI.SEA_COLOURS[FI.sea_display(s)] for s in SCOPES[:4]}
    extra = dict(
        mode="SYNTHETIC layout preview (--synthetic)" if synthetic else "real (--root %s)" % args.root,
        synthetic_rule=("P2 rows of bench 170347/p2 plus the median_A_null rows of bench 130616/p3 as one sensitivity table of the current "
                        "schema (schema map review/p2_p3_table_schema_map_v1.md); stand-ins: " + "; ".join(syn_notes)) if synthetic else "not applicable",
        provenance="; ".join("%s: %s" % kv for kv in paths["provenance"].items()),
        spec_sections="design_spec_paper2_2026-09-11_r10.md: retarget and page-decision sections, 1 (RQ4: H4a, H4b), 3.2, 3.3, 4.1, 4.2, "
                      "4.3, 4.6, 4.7, 4.8, 6; README_IJC_figures_v4.md section 3 (Figure 11, slot 12 of versions 1 to 3)",
        proposal_for_the_author=("the spec defines no quantity for the contribution of tide, surge and level term to the water level of the "
                                 "joint events. Proposed: for the matched pairs of S08 (TWLd as dependence variable, W1, set A), the TWLd "
                                 "value at the H peak split into S, tide (tide_dmax_utide_plain minus coef_mean), the constant L_ref and the "
                                 "remainder (the tide and surge interaction of the v3 total water level), with TWL minus TWLd (L_y minus "
                                 "L_ref) as the mean-level part; per sea the median share of each term with a "
                                 "water-year bootstrap band. It needs the joint-event dates, which no P2 table writes (new event list from "
                                 "driver 79, or the observed matching recomputed with p2lib.events). Until then the figure shows H4a, H4b "
                                 "and the water-level sensitivities, which the tables do hold. FLAGGED FOR THE AUTHOR."),
        reading_of_the_comparisons=("(d) and (e) compare TWLd (S08), ST plain (S10) and ST corrected (S11) with the primary S; TWLd minus S "
                                    "is the tide (with the tide and surge interaction and the constant L_ref), while ST keeps the level "
                                    "term L_y with its trend, so ST against S mixes the tide and the mean level. (f) compares (Q, S) (S32), "
                                    "(Q, ST) (S10) and (Q, STcorr) (S11) with the primary (Q, TWLd): only S32 isolates the tide in the "
                                    "return periods; S10 and S11 against (Q, TWLd) differ mainly by the level term (L_y against L_ref) and "
                                    "by the upper-bound form of ST (daily maximum of tide plus daily maximum of surge, spec 3.2), not by "
                                    "the tide, because both variables hold it. The reference changes between the panels: S in (d) and (e), "
                                    "(Q, TWLd) in (f), so the S triangles of (f) and the TWLd circles of (d) show the same contrast with "
                                    "opposite sign. For the caption (author)."),
        spec_code_points=("H4a chi: spec H4a names chi(0.95); the code differences the adjusted chi(0.95) (chi_adj_095), drawn as such. "
                          "H4b: the code fits quasi-Poisson log-rate slopes per decade to the annual counts of exceedance days (not "
                          "clusters), each series at its own u_H(0.95). Median A_null of 4.8: the code takes the median over the mouths "
                          "with extrapolation flag 0 and finite positive A_null (combined sample, 1-year pair); diff is linear while "
                          "diff_lo and diff_hi bound the log ratio, and the point can fall outside its interval (dagger)."),
        skipped_configurations="; ".join("%s (%s): %s" % (n["config_id"], n["statistic"], n["rule"]) for n in notdrawn if n["kind"] == "skipped") or "none",
        missing_items=("; ".join("(%s) %s %s: %s" % (n["panel"], n["config_id"], scope_display(n["scope"]) if n["scope"] in SCOPES else n["scope"],
                                                       n["reason"]) for n in miss) or "none"),
        layout_checks=("frame clearance min %.1f px; %d texts without overlap; labels, tick labels and keys clear of the panels; letters "
                       "clear of data %s; keys outside the panels; markers clear of the frames (pt) %s; row 2 smallest gap between "
                       "markers or flags %.2f pt; column grid aligned %s" % (frame["min_margin_px"], overlap["n_texts"], letters["data_hits"],
                                                                             mclear["min_clearance_pt"], spacing["min_gap_pt"], grid["edges_cm"])),
        values_table="%s (%s rows, SHA-256 %s) with meta %s" % (vals["csv"], FI.fmt_thousands(vals["n_rows"]), vals["sha256"][:16], vals["meta"]),
        script_version=VERSION_NOTE, log=log_path)
    if synthetic:
        report = out_dir + "/p2_ijc_fig_checks_%s_v%d.csv" % (name, k)
    else:
        report = C.REVIEW + "/p2_ijc_fig_checks_%s_v%d.csv" % (name, k)
    data_files = [p.replace("\\", "/") for p in src_files] + [vals["csv"]]
    notes, s1, rep = write_notes_checked(rec, drawn, data_files, counts, colours, extra, report, log)
    for p in (rec["png"], rec["pdf"], notes, vals["csv"], vals["meta"], rep):
        if synthetic:
            ap_ = os.path.abspath(p).replace("\\", "/")
            assert ap_.startswith(os.path.abspath(out_dir).replace("\\", "/")) and "SYNTHETIC" in os.path.basename(p), p
    log("outputs: %s" % ", ".join([rec["png"], rec["pdf"], notes, vals["csv"], vals["meta"], rep]))
    log("=== done in %.1f s" % (time.time() - T0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
