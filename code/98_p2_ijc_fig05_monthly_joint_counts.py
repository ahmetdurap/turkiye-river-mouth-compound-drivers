"""98_p2_ijc_fig05_monthly_joint_counts.py  Figure 5 (provisional number) of this study for the paper
: monthly joint event counts by sea against the N1 90 % band, primary configuration S00.

Version
  v1 (25 September 2026). First version, written while the real P2 dependence run (driver 79, command file
  code/run_real_p2_resume3_2026-09-25.cmd) was still in progress: the layout is proven on the synthetic bench tables (--synthetic)
  and the real mode refuses to run until the real P2 tables exist.

Purpose
  Draw one row of four panels, one per sea (Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea, house order of Figure 3), at
  the full IJC width of 17.0 cm (provisional). Each panel shows, for the months of the water year September to August, the observed
  number of joint events N_J of the sea (sum over its mouths, S00: MERRA-2, window W1, set A, P1 station, level variable S) as
  markers in the sea colour joined by a black line, and the N1 null distribution of the same sum as a grey step ribbon (90 % band,
  one block per month) with its median as a dark grey segment per month. Each panel has its own y scale (the sums differ by an order
  of magnitude between the seas). The national scope of the table is written to the values table and not drawn. The month table
  holds no N3 band (driver 79 month_rows writes the N1 columns only), so no N3 ribbon is drawn.

Definitions (the code of driver 79 and p2lib is authoritative; spec 4.1 and 4.3)
  N_J       number of one-to-one matched pairs of an H cluster peak above u_H(0.95) and a Q cluster peak above u_Q(0.95) with
            t_Q - t_H in the lag window [-3, +10] d (spec 4.1; p2lib.events.mouth_chain).
  month     calendar month (1 = January) of the day t_H of the water-level cluster peak of each matched pair
            (p2lib.events.monthly_joint_counts); drawn in water-year order September to August.
  NJ_obs    sum over the mouths of the scope of the monthly N_J, unweighted, over the whole window (water years 1981 to 2023 for W1)
            (79_p2_run_dependence.month_rows).
  NJ_N1_lo, NJ_N1_hi, NJ_N1_median
            5th and 95th percentiles (band(), level 0.90, numpy nanpercentile) and median of the same sum over the first
            B_secondary replicates of the N1 null (water years of H permuted by a derangement, spec 4.3); only these replicates
            carry the monthly counts (replicate depth full, lever p2_secondary_b199 of plan K1), and a replicate with a non-finite
            monthly count at any mouth of the scope is left out (month_rows). The meta of the month table describes the two band
            columns generically as a "water-year bootstrap band"; the row builder computes the N1 null interval, which is drawn.

Modes
  real (default)   reads <root>/p2_dependence_month_v1.csv and <root>/p2_dependence_sea_v1.csv with their _meta.json (root default
                   tables/, the output folder of the real run). Refuses (exit code 2, nothing written, not even a log line) when any of
                   the four files is missing, when a meta does not record synthetic_input false and gate real true, or when the S00
                   rows do not have the expected schema. Otherwise writes the normal IJC outputs listed below.
  --synthetic      reads the same four files from the synthetic bench folder bench/bench_20260911_20260914_170347/p2 (driver 79 v4
                   and runner v6 of 14 September 2026, whose nine P2 tables match the current code column for column; 15 synthetic
                   mouths) and writes ONLY into figures/IJC/_synthetic_previews/, every file name carrying the word SYNTHETIC, with
                   the watermark "SYNTHETIC TEST DATA: LAYOUT PREVIEW" drawn diagonally on every panel. Refuses when a meta does not
                   record synthetic_input true. It never writes to figures/IJC/ proper, tables/IJC/, logs/ or review/.

Inputs (read only)
  real       tables/p2_dependence_month_v1.csv (+ _meta.json), tables/p2_dependence_sea_v1.csv (+ _meta.json; n_mouths per scope of
             S00 for the column titles), both written by code/79_p2_run_dependence.py at the end of the real P2 run.
  synthetic  bench/bench_20260911_20260914_170347/p2/p2_dependence_month_v1.csv, p2_dependence_sea_v1.csv and their metas.
  No other file is read: no cache/p2_p2_*, cache/p2_p3_*, logs/realrun_* or P3 table.
Outputs (never overwritten; k is the first free version of the figure stem)
  real       figures/IJC/fig05_monthly_joint_counts_ijc_v<k>.png (300 dpi), .pdf (vector, Arial embedded), _notes.md;
             tables/IJC/figvalues/p2_fig05_monthly_joint_counts_ijc_values_v<k>.csv and _meta.json;
             review/p2_ijc_fig_checks_fig05_monthly_joint_counts_ijc_v<k>.csv (IJC checker report); logs/98_p2_ijc_fig05_monthly_joint_counts.log
  synthetic  figures/IJC/_synthetic_previews/fig05_monthly_joint_counts_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md;
             figures/IJC/_synthetic_previews/p2_fig05_monthly_joint_counts_ijc_SYNTHETIC_values_v<k>.csv and _meta.json;
             figures/IJC/_synthetic_previews/p2_ijc_fig_checks_fig05_monthly_joint_counts_ijc_SYNTHETIC_v<k>.csv;
             figures/IJC/_synthetic_previews/98_p2_ijc_fig05_monthly_joint_counts_SYNTHETIC.log
  Both modes render the notes draft once in the tool cache folder outside the workspace (p2_config.TOOL_CACHE_ROOT, the session
  scratch folder), as script 91 does, so that the IJC checker tally can be written into the notes before they are delivered.

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  Layout revision and the author decision on the page
  budget (12 figures, planning height of this figure about 7 cm); 2.5 (water years, W1); 4.1 (thresholds, declustering, one-to-one
  joint events N_J, lag window); 4.3 (null N1, B); 4.8 (S00 primary); 4.9 (plan K1, B_secondary); 6 (Products, figure 4 of the spec
  list: "Monthly joint event counts by sea with the N1 90 % band", Figure 5 of the IJC plan in figures/IJC/README_IJC_figures_v4.md,
  section 3).

Usage
  cd Paper2_RiverMouths
  set OMP_NUM_THREADS=1 & set OPENBLAS_NUM_THREADS=1 & set MKL_NUM_THREADS=1
  python -B code/98_p2_ijc_fig05_monthly_joint_counts.py --synthetic
  python -B code/98_p2_ijc_fig05_monthly_joint_counts.py [--root tables]
  Needs numpy, pandas, matplotlib 3.11, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle, p2_figstyle_ijc,
  p2_map_helpers and 88_p2_ijc_fig_checks.py (imported, not edited).

Rules applied
  No driver is run and no p2lib module is imported; the style modules and scripts 83 to 88 are imported, not edited. The input guard
  of the style layer (FI.assert_allowed_inputs, also called by FI.write_values and FI.write_notes) refuses every file name holding
  "dependence" or "null" (the gate G2 guard of batch 1), so this P2 figure uses its own guard (assert_p2_inputs: only the two P2
  tables and their metas named above, never p2_p2_, p2_p3_ or realrun_ files, bench inputs only in synthetic mode and never in real
  mode) and its own values and notes writers, which mirror FI.write_values and FI.write_notes line for line otherwise. Every output
  path passes guard_out (synthetic: inside figures/IJC/_synthetic_previews with SYNTHETIC in the name; real: never there and never
  with SYNTHETIC). Captions are the author's text: the notes file holds facts only. Text: no en or em dashes, no double hyphen dash,
  British spelling, Türkiye, thousands separators, italic statistical symbols, fonts at least 7 pt.
"""
import os
import sys
import json
import time
import hashlib
import argparse

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one thread: the real P2 run keeps the cores

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here)
sys.dont_write_bytecode = True
import p2_config as C            # noqa: E402

import numpy as np               # noqa: E402
import pandas as pd              # noqa: E402

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import matplotlib                # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D                    # noqa: E402
from matplotlib.patches import Patch, Rectangle        # noqa: E402
from matplotlib.legend_handler import HandlerTuple     # noqa: E402
from matplotlib.collections import PathCollection      # noqa: E402

import p2_figstyle_ijc as FI     # noqa: E402
import p2_figstyle as FS         # noqa: E402
import p2_map_helpers as MH      # noqa: E402

NAME = "fig05_monthly_joint_counts_ijc"
SYN_TAG = "SYNTHETIC"
NAME_SYN = NAME + "_" + SYN_TAG
SCRIPT = "code/98_p2_ijc_fig05_monthly_joint_counts.py"
LOG_STEM = "98_p2_ijc_fig05_monthly_joint_counts"
VERSION_NOTE = "v1 (25 September 2026): first version; synthetic layout preview from the bench tables, real mode guarded"
BENCH_RUN = "bench_20260911_20260914_170347"
BENCH_P2 = C.BENCH + "/" + BENCH_RUN + "/p2"
PREVIEW_DIR = FI.FIGURES_IJC + "/_synthetic_previews"
MONTH_CSV = "p2_dependence_month_v1.csv"
SEA_CSV = "p2_dependence_sea_v1.csv"
MONTH_META = MONTH_CSV[:-4] + "_meta.json"
SEA_META = SEA_CSV[:-4] + "_meta.json"
ALLOWED_INPUTS = (MONTH_CSV, MONTH_META, SEA_CSV, SEA_META)
FORBIDDEN_WORDS_P3 = ("jrp", "copula", "return_period", "nonstationary")
WATERMARK_LINES = ("SYNTHETIC TEST DATA:", "LAYOUT PREVIEW")
WATERMARK = " ".join(WATERMARK_LINES)
GID_WATERMARK = "p2_synthetic_watermark"

PRIMARY = dict(config_id="S00", member="merra2", window="W1", mouth_set="set_a", resampling_unit="water", station="p1", level_var="S")
WINDOW_YEARS = {"W1": "1981 to 2023", "W2": "1997 to 2022"}      # water years (spec 2.5); asserted against the meta text
SEAS = tuple(FI.SEA_ORDER)                                       # table labels: Black Sea, Marmara, Aegean, Mediterranean
SCOPES = SEAS + ("national",)
WY_MONTHS = (9, 10, 11, 12, 1, 2, 3, 4, 5, 6, 7, 8)
MONTH_LETTERS = ("S", "O", "N", "D", "J", "F", "M", "A", "M", "J", "J", "A")
MON3_WY = ("Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug")
LETTERS = ("(a)", "(b)", "(c)", "(d)")
MONTH_COLS = ("config_id", "member", "window", "mouth_set", "resampling_unit", "station", "level_var", "scope", "month", "NJ_obs",
              "NJ_N1_lo", "NJ_N1_hi", "NJ_N1_median")
SEA_COLS = ("config_id", "scope", "n_mouths", "n_blocks")
QUANTS = ("NJ_obs", "NJ_N1_lo", "NJ_N1_median", "NJ_N1_hi")

# colours: sea colours for the observed markers (house), neutrals for the null band and its median
COL_BAND = FI.NEUTRALS["band"]            # #d9d9d9
COL_MED = FI.NEUTRALS["reference"]        # #555555
COL_OBS_LINE = FI.NEUTRALS["black"]
COL_WM, WM_ALPHA = "#7f7f7f", 0.30        # watermark (synthetic mode only)

# layout in cm (figure 17.0 x HEIGHT_CM)
HEIGHT_CM = 7.40
X0, PW, GAP = 1.35, 3.30, 0.70             # four panels; the gap holds the y tick labels of the next panel
Y0, PH = 1.16, 4.96                        # panel bottom and height
Y_TITLE = Y0 + PH + 0.30                   # column titles (sea colour square, sea name, mouth count)
Y_LEG = Y_TITLE + 0.52                     # legend line
X_LEG_HEAD, X_LEG = 5.05, 5.15             # right edge of the legend heading, left edge of the legend entries
Y_XLABEL = 0.40
X_YLABEL = 0.34
XLIM = (-0.62, 11.62)
MS_OBS = 3.6                               # observed marker size (pt across)
MEW_OBS = 0.45
LW_OBS, LW_MED = 0.7, 1.0
Y_BOTTOM_FRAC = 0.045                      # y axis starts 4.5 % of the top below 0 so that zero counts clear the frame
NICE_STEPS = (1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 2500, 5000, 10000)


class Refused(Exception):
    """Inputs missing or not the expected tables: the script stops before writing anything."""


def _norm(p):
    return os.path.normcase(os.path.abspath(p))


def _under(path, folder):
    return _norm(path).startswith(_norm(folder) + os.sep)


# ------------------------------------------------------------------------------------------------ input and output guards
def assert_p2_inputs(paths, synthetic):
    """P2 input guard of this figure (the style-layer guard refuses every P2 table by name): only the month and sea tables of driver
    79 with their metas; never p2_p2_, p2_p3_ or realrun_ files and never a P3 table; bench inputs only in synthetic mode, and never
    in real mode. Raises Refused. Returns the list of paths."""
    out = []
    for p in ([paths] if isinstance(paths, str) else list(paths)):
        b = os.path.basename(str(p))
        bl = b.lower()
        if bl.startswith(FI.FORBIDDEN_PREFIXES) or any(w in bl for w in FORBIDDEN_WORDS_P3):
            raise Refused("input not allowed (P2 or P3 cache, P3 table or log of the running computation): %s" % p)
        if b not in ALLOWED_INPUTS:
            raise Refused("input %s is not one of the tables this figure reads (%s)" % (p, ", ".join(ALLOWED_INPUTS)))
        if synthetic and not _under(p, BENCH_P2):
            raise Refused("synthetic mode reads only the bench folder %s, not %s" % (BENCH_P2, p))
        if not synthetic and (_under(p, C.BENCH) or _under(p, C.TOOL_CACHE_ROOT)):
            raise Refused("real mode refuses bench and scratch inputs: %s" % p)
        out.append(str(p).replace("\\", "/"))
    return out


def guard_out(path, synthetic):
    """Every output path of the run: synthetic outputs only inside figures/IJC/_synthetic_previews with SYNTHETIC in the file name;
    real outputs never there and never with SYNTHETIC in the name. Returns the path."""
    b = os.path.basename(path)
    if synthetic:
        if not _under(path, PREVIEW_DIR) or SYN_TAG not in b:
            raise RuntimeError("synthetic output outside %s or without %s in the name: %s" % (PREVIEW_DIR, SYN_TAG, path))
    else:
        if _under(path, PREVIEW_DIR) or SYN_TAG in b:
            raise RuntimeError("real output inside the synthetic preview folder or named SYNTHETIC: %s" % path)
    return path


# ------------------------------------------------------------------------------------------------ reading (no write)
def read_inputs(root, synthetic):
    """Read the month and sea tables with their metas from root and check the mode, the schema and the S00 rows. Raises Refused
    (nothing written) on any mismatch. Returns dict(paths, metas, month, sea)."""
    paths = {"month": os.path.join(root, MONTH_CSV), "month_meta": os.path.join(root, MONTH_META),
             "sea": os.path.join(root, SEA_CSV), "sea_meta": os.path.join(root, SEA_META)}
    paths = {k: v.replace("\\", "/") for k, v in paths.items()}
    missing = [v for v in paths.values() if not os.path.isfile(v)]
    if missing:
        raise Refused("input table(s) missing (the %s P2 run has not written them): %s" % (
            "synthetic bench" if synthetic else "real", ", ".join(missing)))
    assert_p2_inputs(list(paths.values()), synthetic)
    metas = {}
    for key, tab in (("month_meta", MONTH_CSV), ("sea_meta", SEA_CSV)):
        with open(paths[key], encoding="utf-8") as f:
            m = json.load(f)
        syn = m.get("synthetic_input")
        real_gate = (m.get("gate") or {}).get("real")
        if synthetic and not (syn is True and real_gate is False):
            raise Refused("synthetic mode needs a synthetic table: %s records synthetic_input %r, gate real %r" % (paths[key], syn, real_gate))
        if not synthetic and not (syn is False and real_gate is True):
            raise Refused("real mode needs the real table: %s records synthetic_input %r, gate real %r" % (paths[key], syn, real_gate))
        if m.get("table") != tab:
            raise Refused("meta %s names table %r, expected %s" % (paths[key], m.get("table"), tab))
        if m.get("phase") != "P2":
            raise Refused("meta %s records phase %r, expected P2" % (paths[key], m.get("phase")))
        metas[key] = m
    month = pd.read_csv(paths["month"])
    sea = pd.read_csv(paths["sea"])
    for df, cols, key in ((month, MONTH_COLS, "month_meta"), (sea, SEA_COLS, "sea_meta")):
        lack = [c for c in cols if c not in df.columns]
        if lack:
            raise Refused("columns missing in %s: %s" % (metas[key]["table"], lack))
        mcols = list((metas[key].get("columns") or {}).keys())
        if mcols and mcols != list(df.columns):
            raise Refused("columns of %s differ from its meta: %s against %s" % (metas[key]["table"], list(df.columns)[:8], mcols[:8]))
    if list(month.columns) != list(MONTH_COLS):
        raise Refused("month table columns %s differ from the schema of 79_p2_run_dependence.month_rows %s" % (list(month.columns), list(MONTH_COLS)))
    return dict(paths=paths, metas=metas, month=month, sea=sea)


def select_primary(inp):
    """S00 rows of the month table (12 months x 5 scopes, each once) and the S00 mouth counts of the sea table (first block per
    scope; a rerun configuration appears twice in the sea table, S00 never does). Raises Refused on a schema problem."""
    month, sea, mm = inp["month"], inp["sea"], inp["metas"]["month_meta"]
    m0 = month[month.config_id.astype(str) == PRIMARY["config_id"]].copy()
    if m0.empty:
        raise Refused("no S00 rows in %s" % MONTH_CSV)
    for k, v in PRIMARY.items():
        got = sorted(set(m0[k].astype(str)))
        if got != [v]:
            raise Refused("S00 rows of %s: %s is %s, expected %s" % (MONTH_CSV, k, got, v))
    if sorted(set(m0.scope)) != sorted(SCOPES):
        raise Refused("S00 scopes %s, expected %s" % (sorted(set(m0.scope)), sorted(SCOPES)))
    cnt = m0.groupby(["scope", "month"]).size()
    if len(cnt) != 12 * len(SCOPES) or (cnt != 1).any() or sorted(set(m0.month.astype(int))) != list(range(1, 13)):
        raise Refused("S00 month rows are not one row per scope and calendar month (%d rows)" % len(m0))
    m0["month"] = m0["month"].astype(int)
    vals = m0[list(QUANTS)].to_numpy(float)
    if not np.isfinite(vals).all():
        raise Refused("non-finite S00 counts or band values (N1 null missing?)")
    if (vals < 0).any() or not np.allclose(m0.NJ_obs, np.round(m0.NJ_obs)):
        raise Refused("S00 NJ_obs not a non-negative integer count")
    if not ((m0.NJ_N1_lo <= m0.NJ_N1_median + 1e-9) & (m0.NJ_N1_median <= m0.NJ_N1_hi + 1e-9)).all():
        raise Refused("S00 band not ordered lo <= median <= hi")
    s0 = sea[sea.config_id.astype(str) == PRIMARY["config_id"]]
    dup = int(s0.duplicated("scope").sum())
    s0 = s0.drop_duplicates("scope", keep="first").set_index("scope")
    if sorted(s0.index) != sorted(SCOPES):
        raise Refused("S00 scopes of %s: %s" % (SEA_CSV, sorted(s0.index)))
    n_mouths = {s: int(s0.loc[s, "n_mouths"]) for s in SCOPES}
    n_blocks = {s: int(s0.loc[s, "n_blocks"]) for s in SCOPES}
    if sum(n_mouths[s] for s in SEAS) != n_mouths["national"]:
        raise Refused("mouth counts of the seas %s do not add up to the national count %d" % (n_mouths, n_mouths["national"]))
    # sums over the seas equal the national sum for every month and quantity NJ_obs (the null quantiles need not add up)
    nat = m0[m0.scope == "national"].set_index("month").NJ_obs
    seas_sum = m0[m0.scope != "national"].groupby("month").NJ_obs.sum()
    if not np.allclose(nat.sort_index().to_numpy(), seas_sum.sort_index().to_numpy()):
        raise Refused("NJ_obs of the seas does not add up to the national NJ_obs")
    wtxt = str((mm.get("columns") or {}).get("window", ""))
    if ("W1 (water years %s)" % WINDOW_YEARS["W1"]) not in wtxt:
        raise Refused("meta window text %r does not name W1 as water years %s" % (wtxt, WINDOW_YEARS["W1"]))
    bc = mm.get("B_counts_applied") or {}
    bu = (mm.get("B_used") or {}).get("S00") or {}
    try:
        B_sec, B_N1 = int(bc["B_secondary"]), int(bu["N1"])
    except (KeyError, TypeError, ValueError):
        raise Refused("meta lacks B_counts_applied.B_secondary or B_used.S00.N1")
    return dict(rows=m0, n_mouths=n_mouths, n_blocks=n_blocks, sea_dups=dup, B_sec=B_sec, B_N1=B_N1, n_band=min(B_sec, B_N1),
                driver_version=mm.get("version"), driver_created=mm.get("created"), paper1_submitted=mm.get("paper1_submitted"),
                k1_as_plan=mm.get("k1_as_plan"), n_rows_table=int(len(month)), configs_in_table=sorted(set(month.config_id.astype(str))))


# ------------------------------------------------------------------------------------------------ values table
def series12(rows, scope, q):
    """One quantity of one scope in water-year order (September first)."""
    g = rows[rows.scope == scope].set_index("month")
    return np.array([float(g.loc[m, q]) for m in WY_MONTHS])


def nice_axis(vmax):
    """(step, top): the smallest step of NICE_STEPS with at most 5 intervals up to 1.06 x vmax."""
    need = max(float(vmax) * 1.06, 1.0)
    for st in NICE_STEPS:
        n = int(np.ceil(need / st))
        if n <= 5:
            return st, n * st
    raise ValueError("count %g beyond the step list" % vmax)


def build_values(sel):
    rows, out = sel["rows"], []
    base = {k: PRIMARY[k] for k in ("config_id", "member", "window", "mouth_set", "level_var")}
    facts = dict(per_scope={})
    for scope in SCOPES:
        panel = LETTERS[SEAS.index(scope)][1] if scope in SEAS else "not_drawn"
        disp = FI.sea_display(scope) if scope in SEAS else "national (all mouths)"
        ser = {q: series12(rows, scope, q) for q in QUANTS}
        for q in QUANTS:
            for k, m in enumerate(WY_MONTHS):
                out.append(dict(base, panel=panel, quantity=q, scope=scope, sea_display=disp, month=m, wy_pos=k + 1,
                                value=ser[q][k], unit="joint events", n_mouths=sel["n_mouths"][scope], B_band=sel["n_band"]))
        above = [MON3_WY[k] for k in range(12) if ser["NJ_obs"][k] > ser["NJ_N1_hi"][k]]
        below = [MON3_WY[k] for k in range(12) if ser["NJ_obs"][k] < ser["NJ_N1_lo"][k]]
        tot = float(ser["NJ_obs"].sum())
        for q, v, u in (("NJ_obs_total_window", tot, "joint events"), ("months_NJ_obs_above_NJ_N1_hi", float(len(above)), "months"),
                        ("months_NJ_obs_below_NJ_N1_lo", float(len(below)), "months"), ("n_mouths", float(sel["n_mouths"][scope]), "mouths"),
                        ("n_blocks", float(sel["n_blocks"][scope]), "blocks")):
            out.append(dict(base, panel="not_drawn", quantity=q, scope=scope, sea_display=disp, value=v, unit=u,
                            n_mouths=sel["n_mouths"][scope], B_band=sel["n_band"]))
        facts["per_scope"][scope] = dict(series=ser, above=above, below=below, total=tot, panel=panel)
        if scope in SEAS:
            vmax = max(ser["NJ_obs"].max(), ser["NJ_N1_hi"].max())
            facts["per_scope"][scope]["axis"] = nice_axis(vmax)
    df = pd.DataFrame(out)
    for col in ("month", "wy_pos", "n_mouths", "B_band"):
        df[col] = df[col].astype("Int64")
    cols = ["panel", "quantity", "config_id", "member", "window", "mouth_set", "level_var", "scope", "sea_display", "month", "wy_pos",
            "value", "unit", "n_mouths", "B_band"]
    return df[cols], facts


DEFINITIONS = {
    "NJ_obs": "observed number of joint events N_J of the scope whose water-level cluster peak day t_H falls in the calendar month: sum "
              "over the mouths of the scope (unweighted) of the monthly N_J of each mouth over the whole window (S00: W1, water years "
              "1981 to 2023); N_J = one-to-one matched pairs of an H cluster peak above u_H(0.95) and a Q cluster peak above u_Q(0.95) "
              "with t_Q - t_H in [-3, +10] d (spec 4.1; p2lib.events.mouth_chain and monthly_joint_counts; driver 79 month_rows)",
    "NJ_N1_lo, NJ_N1_hi": "5th and 95th percentiles (90 % interval, numpy nanpercentile) of the same sum over the first B_band replicates "
                          "of the N1 null (spec 4.3: water years of H permuted by a derangement); B_band = min(B_secondary, B of the "
                          "S00 N1 null) from the meta of the month table, the replicates at depth full that carry the monthly counts; "
                          "a replicate with a non-finite monthly count at any mouth of the scope is left out (driver 79 month_rows)",
    "NJ_N1_median": "median of the same sum over the same N1 replicates",
    "NJ_obs_total_window": "sum over the 12 months of NJ_obs (not drawn)",
    "months_NJ_obs_above_NJ_N1_hi, months_NJ_obs_below_NJ_N1_lo": "number of months with NJ_obs above NJ_N1_hi or below NJ_N1_lo "
                                                                  "(count of months, a description of the drawn values, not a test; "
                                                                  "not drawn)",
    "n_mouths, n_blocks": "mouths and hydrological blocks of the scope in S00 (p2_dependence_sea_v1.csv, first S00 row of the scope)",
    "month": "calendar month of t_H (1 = January); wy_pos: position in the water year, 1 = September to 12 = August (drawn order)",
    "panel": "a to d: drawn in that panel (Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea); not_drawn: recorded only "
             "(national scope, totals, month counts, mouth and block counts)",
    "scope": "sea label of the tables (Black Sea, Marmara, Aegean, Mediterranean) or national; sea_display: house name",
}


# ------------------------------------------------------------------------------------------------ writers (mirror FI.write_values / FI.write_notes)
def write_values_p2(table, name, version, scope, definitions, inputs, tables_dir, synthetic, extra=None, float_format="%.6f"):
    """FI.write_values with the P2 input guard of this figure instead of the gate G2 guard of the style layer (which refuses every P2
    table by name), and a gate line that names the P2 or synthetic source. Never overwrites (_r2, _r3 ...)."""
    os.makedirs(tables_dir, exist_ok=True)
    df = table if isinstance(table, pd.DataFrame) else pd.DataFrame(list(table))
    inp = dict(inputs)
    assert_p2_inputs(list(inp.values()), synthetic)
    stem = "%s/p2_%s_values_v%d" % (tables_dir, name, int(version))
    p_csv, p_meta, n = stem + ".csv", stem + "_meta.json", 2
    while os.path.exists(p_csv) or os.path.exists(p_meta):
        p_csv, p_meta = "%s_r%d.csv" % (stem, n), "%s_r%d_meta.json" % (stem, n)
        n += 1
    guard_out(p_csv, synthetic)
    guard_out(p_meta, synthetic)
    text = df.to_csv(index=False, float_format=float_format, lineterminator="\n")
    FI.assert_text_rules([text], "values table %s" % os.path.basename(p_csv), allow_turkey=True)
    data = text.encode("utf-8")
    sha = hashlib.sha256(data).hexdigest()
    gate = ("SYNTHETIC TEST DATA: bench tables of %s, layout preview only, no result of the real series" % BENCH_RUN if synthetic else
            "P2 result (driver 79 tables of the real run) drawn for the author's gate G2 review; no P3 result")
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, figure=name, version=int(version), journal=FI.JOURNAL,
                scope=scope, gate=gate, synthetic=bool(synthetic), definitions=definitions,
                inputs={k: FI.file_facts(v) for k, v in inp.items()}, n_rows=int(len(df)), columns=list(df.columns),
                csv_bytes=len(data), csv_sha256=sha)
    meta.update(dict(extra or {}))
    mtxt = json.dumps(meta, indent=1, ensure_ascii=False, default=str)
    FI.assert_text_rules([mtxt], "values meta %s" % os.path.basename(p_meta), allow_turkey=True)
    with open(p_csv, "xb") as f:
        f.write(data)
    with open(p_meta, "x", encoding="utf-8") as f:
        f.write(mtxt)
    return dict(csv=p_csv.replace("\\", "/"), meta=p_meta.replace("\\", "/"), sha256=sha, n_rows=int(len(df)))


TALLY_MARK = "IJCTALLYPLACEHOLDER"


def notes_extra_ijc(record):
    return dict(journal=FI.JOURNAL, widths_ijc_cm="8.3 single column and 17.0 full width, provisional (spec r9 and r10, retarget "
                                                  "section, consequence 2); the style layer also accepts 12.0 cm (not used here)",
                widths_status="provisional pending the author: 8.3 cm single column and 17.0 cm full width",
                width_this_figure="%.2f cm (%s)" % (record["width_cm"], record.get("width_label") or FI.width_label(record["width_cm"])),
                max_height_cm=FI.MAX_HEIGHT_CM, min_font_pt=FI.MIN_FONT_PT,
                font_sizes_pt="minimum %.1f, legend %.1f, base %.1f, label %.1f, panel letter %.1f; mathtext scripts at 0.7 of the text size" % (
                    FI.FS_MIN, FI.FS_LEGEND, FI.FS_BASE, FI.FS_LABEL, FI.FS_TITLE))


def write_notes_p2(rec, drawn, log, report, synthetic, data_files, values, counts, colours, extra):
    """FI.write_notes (the house notes file through p2_figstyle.write_notes under the IJC constants) with the P2 input guard, rendered
    once in the tool cache folder outside the workspace; the PNG pixel size gets thousands separators and the style line the IJC
    widths; a draft (same file name, own scratch folder) holding TALLY_MARK is checked with the IJC checker on the PNG and PDF; the
    tally replaces the mark; the final notes are written once (mode 'x'); the checks run again on the delivered files, writing the
    report, and must give the same counts. Returns (notes path, summary, report path)."""
    final = rec["notes"]
    guard_out(final, synthetic)
    guard_out(report, synthetic)
    if os.path.exists(final):
        raise FileExistsError("never overwrite: %s" % final)
    assert_p2_inputs(data_files, synthetic)
    FI.assert_text_rules(list(drawn), "notes (what is drawn)", allow_turkey=True)
    stamp = time.strftime("%Y%m%d%H%M%S")
    tmp_dir = C.TOOL_CACHE_ROOT + "/ijc_fig05_notes_render/%s_%d" % (stamp, os.getpid())
    if _under(tmp_dir, C.P2):
        raise RuntimeError("notes render folder inside the workspace: %s" % tmp_dir)
    os.makedirs(tmp_dir + "/render", exist_ok=False)
    os.makedirs(tmp_dir + "/draft", exist_ok=False)
    base = os.path.basename(final)
    tmp = "%s/render/%s" % (tmp_dir, base)
    ex = notes_extra_ijc(rec)
    ex["values_table"] = "%s (%s rows, SHA-256 %s) with meta %s" % (values["csv"], FI.fmt_thousands(values["n_rows"]), values["sha256"][:16], values["meta"])
    ex.update(extra)
    FI.assert_text_rules([str(v) for v in ex.values()], "notes (other)", allow_turkey=True)
    with FI.ijc_constants():
        FS.write_notes(dict(rec, notes=tmp), drawn, data_files=list(data_files) + [values["csv"]], counts=counts, colours=colours,
                       colormaps=[], layout_checks=None, script=SCRIPT, extra=ex)
    with open(tmp, encoding="utf-8") as f:
        txt = f.read()
    old = "%d x %d px" % (rec["png_px"][0], rec["png_px"][1])
    new = "%s x %s px" % (FI.fmt_thousands(rec["png_px"][0]), FI.fmt_thousands(rec["png_px"][1]))
    assert txt.count(old) == 1, (old, txt.count(old))
    txt = txt.replace(old, new)
    w_old = "(template widths %s cm)" % " and ".join("%g" % w for w in FI.WIDTHS_CM)
    assert txt.count(w_old) == 1, "style line of the house writer changed"
    txt = txt.replace(w_old, "(IJC widths 8.3 and 17.0 cm, provisional; the style layer also accepts 12.0 cm)")
    assert txt.count(TALLY_MARK) == 1, "tally placeholder missing"
    draft = "%s/draft/%s" % (tmp_dir, base)
    with open(draft, "x", encoding="utf-8") as f:
        f.write(txt)
    _, _, s0 = FI.check_files([rec["png"], rec["pdf"], draft], write=False)
    tally = "%d fail, %d warn, %d pass, %d info" % (s0["fail"], s0["warn"], s0["pass"], s0["info"])
    log("IJC file checks of PNG, PDF and the draft notes %s: %s%s" % (draft, tally, ("; warn: %s" % s0["warn_rows"][:6]) if s0["warn_rows"] else ""))
    txt = txt.replace(TALLY_MARK, tally)
    FI.assert_text_rules([txt], "notes (final)", allow_turkey=True)
    with open(final, "x", encoding="utf-8") as f:
        f.write(txt)
    log("notes written once to %s (rendered at %s)" % (final, tmp))
    _, path, s1 = FI.check_files([rec["png"], rec["pdf"], final], out=report, write=True, log=log)
    got = tuple(s1[k] for k in ("fail", "warn", "pass", "info"))
    want = tuple(s0[k] for k in ("fail", "warn", "pass", "info"))
    assert got == want, "IJC checker tally of the delivered files %s differs from the tally in the notes %s" % (got, want)
    guard_out(str(path), synthetic)
    if s1["fail"]:
        raise AssertionError("IJC file checks failed on the delivered files: %s" % s1["fail_rows"][:6])
    return final, s1, str(path).replace("\\", "/")


# ------------------------------------------------------------------------------------------------ drawing
def cm_to_fig(fig, x_cm, y_cm):
    W, H = fig.get_size_inches() * 2.54
    return x_cm / W, y_cm / H


def fig_rect_cm(fig, x0, y0, w, h, **kw):
    W, H = fig.get_size_inches() * 2.54
    r = Rectangle((x0 / W, y0 / H), w / W, h / H, transform=fig.transFigure, **kw)
    fig.add_artist(r)
    return r


def text_end_cm(fig, t):
    fig.canvas.draw()
    return t.get_window_extent(fig.canvas.get_renderer()).x1 / fig.dpi * 2.54


def step_xy(v):
    """Step outline of monthly values with one block per month: x from -0.5 to 11.5 (month edges), y repeated per edge pair."""
    xe = np.arange(13, dtype=float) - 0.5
    return np.repeat(xe, 2)[1:-1], np.repeat(np.asarray(v, float), 2)


def segments_xy(v):
    """One horizontal segment per month (month edges), separated by NaN: the per-month median."""
    x, y = [], []
    for k, val in enumerate(v):
        x += [k - 0.5, k + 0.5, np.nan]
        y += [val, val, np.nan]
    return np.array(x), np.array(y)


def mouths_text(n):
    return "%s %s" % (FI.fmt_thousands(n), "mouth" if n == 1 else "mouths")


def blocks_text(n):
    return "%s %s" % (FI.fmt_thousands(n), "block" if n == 1 else "blocks")


def draw_panel(fig, ax, scope, fac, top, step, letter, n_mouths):
    ser = fac["series"]
    x = np.arange(12)
    xs, lo = step_xy(ser["NJ_N1_lo"])
    _, hi = step_xy(ser["NJ_N1_hi"])
    ax.fill_between(xs, lo, hi, facecolor=COL_BAND, edgecolor="none", linewidth=0.0, zorder=1.0)
    mx, my = segments_xy(ser["NJ_N1_median"])
    ax.plot(mx, my, color=COL_MED, linewidth=LW_MED, solid_capstyle="butt", zorder=2.0)
    ax.plot(x, ser["NJ_obs"], color=COL_OBS_LINE, linewidth=LW_OBS, zorder=3.0)
    ax.scatter(x, ser["NJ_obs"], s=MS_OBS ** 2, marker="o", c=FI.sea_colour(scope), edgecolors="black", linewidths=MEW_OBS, zorder=3.2)
    ticks = np.arange(0, top + 0.5 * step, step)
    for yv in ticks[1:-1]:
        gl = ax.axhline(yv, color=FI.NEUTRALS["grid"], linewidth=0.4, zorder=0.6)
        gl.set_gid(MH.GID_BASEMAP)
    ax.set_xlim(*XLIM)
    ax.set_ylim(-Y_BOTTOM_FRAC * top, top)
    ax.set_yticks(ticks)
    ax.set_yticklabels([FI.fmt_thousands(int(round(t_))) for t_ in ticks])
    ax.tick_params(axis="y", length=2.0, pad=1.5, labelsize=FI.FS_BASE)
    ax.set_xticks(x)
    ax.set_xticklabels(MONTH_LETTERS)
    ax.tick_params(axis="x", length=2.0, pad=1.5, labelsize=FI.FS_BASE)
    FI.box_panel(ax)
    # number of mouths of the sea in the upper right corner (tagged as a key text, so data_hits does not count it as data)
    ax.text(0.975, 0.968, mouths_text(n_mouths), transform=ax.transAxes, ha="right", va="top", fontsize=FI.FS_BASE, zorder=MH.Z_LETTER,
            gid=MH.GID_LEGEND)
    return FI.panel_letter(ax, letter)


def corner_hits(fig, ax):
    """Data artists under the panel letter box and under the mouth-count text (p2_map_helpers.data_hits, 1 px pad)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    t = [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LETTER][0]
    c = [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LEGEND][0]
    return dict(letter=int(MH.data_hits(ax, t.get_bbox_patch().get_window_extent(ren), pad=1.0)),
                mouths=int(MH.data_hits(ax, c.get_window_extent(ren), pad=1.5)))


def add_watermark(fig, ax):
    """Light diagonal watermark (synthetic mode) centred in the panel along its lower-left to upper-right diagonal, bold, grey at 30 %
    opacity, between the null band (zorder 1) and the observed line (zorder 3); the largest size from 12 pt down whose rotated extent
    stays inside the panel with a 4 % margin."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    bb = ax.get_window_extent(ren)
    ang = float(np.degrees(np.arctan2(bb.height, bb.width)))
    for fs in (12.0, 11.5, 11.0, 10.5, 10.0, 9.5, 9.0, 8.5, 8.0):
        t = ax.text(0.5, 0.5, "\n".join(WATERMARK_LINES), transform=ax.transAxes, rotation=ang, rotation_mode="anchor", ha="center",
                    va="center", multialignment="center", fontsize=fs, fontweight="bold", color=COL_WM, alpha=WM_ALPHA, zorder=2.5,
                    gid=GID_WATERMARK, linespacing=1.15, clip_on=True)
        fig.canvas.draw()
        e = t.get_window_extent(ren)
        mx, my = 0.04 * bb.width, 0.04 * bb.height
        if e.x0 >= bb.x0 + mx and e.x1 <= bb.x1 - mx and e.y0 >= bb.y0 + my and e.y1 <= bb.y1 - my:
            return t, fs, ang
        t.remove()
    raise AssertionError("watermark does not fit the panel")


def draw_figure(sel, facts, synthetic, log):
    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT_CM)
    axes, letters, axis_used = [], {}, {}
    for j, s in enumerate(SEAS):
        fac = facts["per_scope"][s]
        step, top = fac["axis"]
        x0 = X0 + j * (PW + GAP)
        for it in range(6):
            ax = FI.add_axes_cm(fig, x0, Y0, PW, PH)
            draw_panel(fig, ax, s, fac, top, step, LETTERS[j], sel["n_mouths"][s])
            hits = corner_hits(fig, ax)
            if hits["letter"] == 0 and hits["mouths"] == 0:
                break
            log("panel %s: data under the corner texts %s at top %g, top raised by one step %g" % (LETTERS[j], hits, top, step))
            fig.delaxes(ax)
            top += step
        else:
            raise AssertionError("panel letter or mouth count of %s still over data" % LETTERS[j])
        letters[LETTERS[j]] = hits
        axis_used[s] = dict(step=step, top=top, bottom=-Y_BOTTOM_FRAC * top)
        axes.append(ax)
        # column title: sea colour square and sea name (as Figure 3)
        fig_rect_cm(fig, x0 + 0.02, Y_TITLE - 0.1, 0.2, 0.2, facecolor=FI.sea_colour(s), edgecolor="black", linewidth=0.4)
        xf, yf = cm_to_fig(fig, x0 + 0.34, Y_TITLE)
        fig.text(xf, yf, FI.sea_display(s), ha="left", va="center", fontsize=FI.FS_LABEL)
    axes[0].set_ylabel("Joint events $\\mathit{N}_\\mathrm{J}$\n(sum over the mouths)", fontsize=FI.FS_LABEL, labelpad=2.5, linespacing=1.05)
    xf, yf = cm_to_fig(fig, X0 + 2 * PW + 1.5 * GAP, Y_XLABEL)
    fig.text(xf, yf, "Month of the water-level peak", ha="center", va="center", fontsize=FI.FS_LABEL)
    # legend line above the column titles, outside every panel
    obs_h = tuple(Line2D([0], [0], color=COL_OBS_LINE, linewidth=LW_OBS, marker="o", markersize=MS_OBS, markerfacecolor=FI.sea_colour(s),
                         markeredgecolor="black", markeredgewidth=MEW_OBS) for s in SEAS)
    handles = [obs_h, Patch(facecolor=COL_BAND, edgecolor="none"), Line2D([0], [0], color=COL_MED, linewidth=LW_MED, solid_capstyle="butt")]
    labels = ["Observed", "N1 null, 90 % band", "N1 null, median"]
    head = "Joint events, S00 (MERRA-2, %s):" % WINDOW_YEARS[PRIMARY["window"]]
    xf, yf = cm_to_fig(fig, X_LEG_HEAD, Y_LEG)
    fig.text(xf, yf, head, ha="right", va="center", fontsize=FI.FS_LEGEND)
    xf, yf = cm_to_fig(fig, X_LEG, Y_LEG)
    leg = fig.legend(handles, labels, loc="center left", bbox_to_anchor=(xf, yf), ncol=len(handles), frameon=False, fontsize=FI.FS_LEGEND,
                     handlelength=3.4, handleheight=0.8, columnspacing=1.6, handletextpad=0.5, borderaxespad=0.0, borderpad=0.0,
                     handler_map={tuple: HandlerTuple(ndivide=None, pad=0.0)})
    wm = []
    if synthetic:
        for ax in axes:
            wm.append(add_watermark(fig, ax))
        log("watermark %r on %d panels: %s" % (WATERMARK, len(wm), ", ".join("%.1f pt at %.1f degrees" % (w[1], w[2]) for w in wm)))
    return fig, axes, leg, dict(letters=letters, axis=axis_used, head=head, labels=labels,
                                watermark=[dict(size_pt=w[1], angle_deg=round(w[2], 2)) for w in wm])


# ------------------------------------------------------------------------------------------------ layout checks (script 91 practice)
def _checked_texts(fig):
    return [t for t in MH.live_texts(fig) if t.get_gid() != GID_WATERMARK]


def assert_no_text_overlap(fig, log, pad_px=1.0):
    """No two drawn texts overlap (tick labels, axis labels, titles, legend texts, panel letters); the watermark is left out (it lies
    over the data by design)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    items = []
    for t in _checked_texts(fig):
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue
        if t.get_gid() == MH.GID_LETTER and t.get_bbox_patch() is not None:
            e = t.get_bbox_patch().get_window_extent(ren)
        items.append((t.get_text().replace("\n", " "), e))
    bad = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i][1], items[j][1]
            if a.x0 < b.x1 + pad_px and b.x0 < a.x1 + pad_px and a.y0 < b.y1 + pad_px and b.y0 < a.y1 + pad_px:
                bad.append((items[i][0], items[j][0]))
    log("text overlap test: %d texts, %d overlapping pairs%s" % (len(items), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("overlapping texts: %s" % bad[:8])
    return dict(n_texts=len(items), n_overlaps=0, ok=True)


def texts_clear_of_axes(fig, axes, log, pad_px=1.0):
    """Free texts (titles, mouth counts, legend heading, x label) do not enter a data panel."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    boxes = [ax.get_window_extent(ren) for ax in axes]
    bad = []
    for t in fig.texts:
        if not t.get_visible() or not t.get_text().strip():
            continue
        e = t.get_window_extent(ren)
        for i, b in enumerate(boxes):
            if e.x0 < b.x1 - pad_px and b.x0 < e.x1 - pad_px and e.y0 < b.y1 - pad_px and b.y0 < e.y1 - pad_px:
                bad.append((t.get_text().replace("\n", " "), i))
    log("free texts clear of the data panels: %s" % ("ok" if not bad else bad[:6]))
    if bad:
        raise AssertionError("text inside a data panel: %s" % bad[:6])
    return dict(ok=True, n_free_texts=len(fig.texts))


def legend_clear(fig, leg, axes, log):
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    lb = leg.get_window_extent(ren)
    hits = [i for i, ax in enumerate(axes) if lb.overlaps(ax.get_window_extent(ren))]
    W = fig.canvas.get_width_height()[0]
    log("legend line outside the panels: %s; spans %.2f to %.2f cm" % ("ok" if not hits else "overlaps %s" % hits, lb.x0 / fig.dpi * 2.54,
                                                                        lb.x1 / fig.dpi * 2.54))
    if hits or lb.x1 > W - 0.25 / 2.54 * fig.dpi:
        raise AssertionError("legend over a panel or too close to the right edge")
    return dict(outside_panels=True, x0_cm=round(lb.x0 / fig.dpi * 2.54, 3), x1_cm=round(lb.x1 / fig.dpi * 2.54, 3))


def markers_clear_of_frames(fig, axes, log, min_pt=0.3):
    """Every observed marker lies inside its panel with at least min_pt between the marker edge and the frame line."""
    fig.canvas.draw()
    px_pt = fig.dpi / 72.0
    out = {}
    for ax in axes:
        bb = ax.get_window_extent()
        worst = np.inf
        for coll in ax.collections:
            if not isinstance(coll, PathCollection):
                continue
            off = coll.get_offsets()
            if len(off) == 0:
                continue
            xy = ax.transData.transform(off)
            rad = 0.5 * np.sqrt(coll.get_sizes()[0]) * px_pt + 0.5 * MEW_OBS * px_pt
            lw_half = 0.5 * MH.SPINE_LW * px_pt
            m = np.min(np.concatenate([xy[:, 0] - bb.x0, bb.x1 - xy[:, 0], xy[:, 1] - bb.y0, bb.y1 - xy[:, 1]])) - rad - lw_half
            worst = min(worst, m / px_pt)
        lt = [t for t in ax.texts if t.get_gid() == MH.GID_LETTER]
        out[lt[0].get_text() if lt else str(id(ax))] = round(float(worst), 2)
    ok = all(v >= min_pt for v in out.values())
    log("observed markers clear of the frames (pt): %s -> %s" % (out, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("marker on a frame: %s" % out)
    return dict(min_clearance_pt=out, ok=ok)


def watermark_check(fig, axes, log):
    """Synthetic mode: one watermark per panel, inside its panel, reading WATERMARK."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    out = []
    for ax in axes:
        w = [t for t in ax.texts if t.get_gid() == GID_WATERMARK]
        assert len(w) == 1 and w[0].get_text().replace("\n", " ") == WATERMARK, "watermark missing in a panel"
        e, b = w[0].get_window_extent(ren), ax.get_window_extent(ren)
        assert e.x0 >= b.x0 and e.x1 <= b.x1 and e.y0 >= b.y0 and e.y1 <= b.y1, "watermark outside its panel"
        out.append(round(float(w[0].get_fontsize()), 1))
    log("watermark check: %d panels, sizes %s pt: ok" % (len(out), out))
    return dict(panels=len(out), sizes_pt=out, text=WATERMARK, ok=True)


# ------------------------------------------------------------------------------------------------ main
def fmt_series(v):
    return " ".join(FI.fmt_thousands(int(round(x))) if abs(x - round(x)) < 1e-9 else "%.1f" % x for x in v)


def main(argv=None):
    ap = argparse.ArgumentParser(description="this study, IJC Figure 5: monthly joint event counts by sea against the N1 90 % band (S00)")
    ap.add_argument("--root", default=None, help="folder of the real P2 tables (default tables/, the output folder of the real run)")
    ap.add_argument("--synthetic", action="store_true", help="read the synthetic bench tables and write only a watermarked preview")
    args = ap.parse_args(argv)
    synthetic = bool(args.synthetic)
    if synthetic and args.root is not None:
        print("REFUSED: --synthetic reads the bench folder named in the script (%s); do not combine it with --root" % BENCH_P2, file=sys.stderr)
        return 2
    root = BENCH_P2 if synthetic else (args.root or C.TABLES)
    root = os.path.abspath(root).replace("\\", "/")
    mode = "synthetic" if synthetic else "real"
    # ---------------------------------------------------------------------------------------- inputs first: nothing is written before
    try:
        inp = read_inputs(root, synthetic)
        sel = select_primary(inp)
    except Refused as e:
        print("REFUSED (%s mode, nothing written): %s" % (mode, e), file=sys.stderr)
        return 2
    # ---------------------------------------------------------------------------------------- outputs
    name = NAME_SYN if synthetic else NAME
    if synthetic:
        figures_dir = values_dir = PREVIEW_DIR
        os.makedirs(PREVIEW_DIR, exist_ok=True)
        log_path = guard_out(PREVIEW_DIR + "/%s_%s.log" % (LOG_STEM, SYN_TAG), True)
        log = C.logger(log_path)
    else:
        FI.ensure_dirs()
        figures_dir, values_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        log_path = guard_out(C.LOGS + "/%s.log" % LOG_STEM, False)
        log = FI.logger(LOG_STEM)
    T0 = time.time()
    log("=== %s %s, %s mode (%s)" % (SCRIPT, VERSION_NOTE, mode, " ".join(sys.argv[1:])))
    log("inputs: %s" % "; ".join("%s %s" % (k, v) for k, v in inp["paths"].items()))
    log("driver 79 version of the tables: %s (created %s); configurations in the month table %s; %d rows; S00 rows %d" % (
        sel["driver_version"], sel["driver_created"], ", ".join(sel["configs_in_table"]), sel["n_rows_table"], len(sel["rows"])))
    log("N1 band from the first %d replicates (B_secondary %d, S00 N1 B %d); mouths %s; duplicate S00 scope rows in the sea table: %d" % (
        sel["n_band"], sel["B_sec"], sel["B_N1"], sel["n_mouths"], sel["sea_dups"]))
    # k is the version the export will take (first k with no PNG, PDF or notes file, p2_map_helpers.fresh_version); a values name
    # already taken at that k gets _r2, _r3 ... (house practice of FI.write_values)
    k = FI.next_version(name, figures_dir=figures_dir)
    for ext in ("png", "pdf"):
        guard_out("%s/%s_v%d.%s" % (figures_dir, name, k, ext), synthetic)
    guard_out("%s/%s_v%d_notes.md" % (figures_dir, name, k), synthetic)
    log("figure version v%d (first free) of %s in %s" % (k, name, figures_dir))

    df, facts = build_values(sel)
    # layout first: a layout failure writes no values table (the values table is written before the figure files, as in batch 1)
    fig, axes, leg, lay = draw_figure(sel, facts, synthetic, log)
    FI.outer_frame(fig)
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = assert_no_text_overlap(fig, log)
    clear = texts_clear_of_axes(fig, axes, log)
    legc = legend_clear(fig, leg, axes, log)
    mclear = markers_clear_of_frames(fig, axes, log)
    wmc = watermark_check(fig, axes, log) if synthetic else None
    live = FI.check_live(fig)
    if not live["ok"]:
        raise AssertionError("IJC live check: %s" % live["problems"][:6])
    scope_txt = ("monthly joint event counts N_J of configuration S00 (MERRA-2, W1, set A, P1, level variable S) by sea and nationally "
                 "(sum over the mouths, calendar month of t_H) with the N1 null 90 % interval and median of the same sums; mouth "
                 "and block counts; month counts above and below the band (description, not a test)")
    if synthetic:
        scope_txt = "SYNTHETIC TEST DATA (layout preview): " + scope_txt
    inputs_v = {k_: v_ for k_, v_ in inp["paths"].items()}
    extra_meta = dict(mode=mode, spec="design_spec_paper2_2026-09-11_r10.md: retarget and page-budget sections, 2.5, 4.1, 4.3, 4.8, 4.9, 6",
                      driver_tables=dict(version=sel["driver_version"], created=sel["driver_created"], paper1_submitted=sel["paper1_submitted"],
                                         k1_as_plan=sel["k1_as_plan"], configs_in_month_table=sel["configs_in_table"]),
                      band_replicates=dict(n_band=sel["n_band"], B_secondary=sel["B_sec"], B_N1_S00=sel["B_N1"],
                                           rule="first min(B_secondary, B_N1) N1 replicates (depth full; lever p2_secondary_b199)"),
                      primary=PRIMARY, bench=(BENCH_P2 if synthetic else None), version_note=VERSION_NOTE,
                      axes_drawn={s: lay["axis"][s] for s in SEAS})
    # ---------------------------------------------------------------------------------------- notes text (facts only), built and
    # checked against the text rules before anything is written
    ps = facts["per_scope"]
    drawn = []
    if synthetic:
        drawn.append("SYNTHETIC TEST DATA: layout preview drawn from the synthetic bench tables of bench/%s/p2 (driver 79 %s; %d synthetic "
                     "mouths); the watermark '%s' is drawn diagonally on every panel; no number in this file is a result of the real "
                     "series" % (BENCH_RUN, sel["driver_version"].split(" (")[0].replace("79_p2_run_dependence ", "") if sel["driver_version"] else "unknown",
                                 sel["n_mouths"]["national"], WATERMARK))
    drawn.append("one row of four panels (a) to (d), one per sea in the house order Black Sea, Sea of Marmara, Aegean Sea, Mediterranean "
                 "Sea; column titles with the sea colour square and the sea name (as Figure 3); boxed panel letter in the upper left "
                 "corner and the number of mouths of the sea in S00 (n_mouths of p2_dependence_sea_v1.csv, e.g. '6 mouths') in the "
                 "upper right corner of each panel, both clear of the data (p2_map_helpers.data_hits, the y top raised by one tick "
                 "step until clear); x axis the 12 months of the water year September to August (letters S O N D J F M A M J "
                 "J A), the month being the calendar month of the water-level cluster peak day t_H of each joint event (x label "
                 "'Month of the water-level peak'); y axis the number of joint events N_J of the sea over the whole window W1 (water "
                 "years 1981 to 2023), summed over its mouths without weights (y label 'Joint events N_J (sum over the mouths)', N "
                 "italic), each panel with its own scale starting 4.5 % of its top below 0 so that zero counts clear the frame, light "
                 "grey guides at the inner ticks")
    drawn.append("observed NJ_obs: filled circles (%.1f pt, black edge %.2f pt) in the sea colour joined by a black line (%.1f pt); N1 "
                 "null: grey step ribbon (%s) from NJ_N1_lo to NJ_N1_hi, one block per month (month edges at the midpoints between the "
                 "month ticks), and the median NJ_N1_median as a dark grey (%s) horizontal segment per month (%.1f pt)" % (
                     MS_OBS, MEW_OBS, LW_OBS, COL_BAND, COL_MED, LW_MED))
    drawn.append("legend line above the column titles, outside every panel: heading '%s' then the entries '%s' (four short black line "
                 "pieces with a circle in each sea colour), '%s' (grey patch) and '%s' (dark grey line)" % (
                     lay["head"], lay["labels"][0], lay["labels"][1], lay["labels"][2]))
    for j, s in enumerate(SEAS):
        f = ps[s]
        ax_ = lay["axis"][s]
        drawn.append("%s %s (%s, %s), September to August: NJ_obs %s; NJ_N1_lo %s; NJ_N1_median %s; NJ_N1_hi %s; y axis 0 to "
                     "%s, ticks every %s%s" % (
                         LETTERS[j], FI.sea_display(s), mouths_text(sel["n_mouths"][s]), blocks_text(sel["n_blocks"][s]),
                         fmt_series(f["series"]["NJ_obs"]), fmt_series(f["series"]["NJ_N1_lo"]), fmt_series(f["series"]["NJ_N1_median"]),
                         fmt_series(f["series"]["NJ_N1_hi"]), FI.fmt_thousands(int(ax_["top"])), FI.fmt_thousands(int(ax_["step"])),
                         " (raised from %s by the corner-text test)" % FI.fmt_thousands(int(f["axis"][1])) if ax_["top"] != f["axis"][1] else ""))
    drawn.append("months with NJ_obs above NJ_N1_hi (description of the drawn values, not a test): " + "; ".join(
        "%s %d (%s)" % (FI.sea_display(s), len(ps[s]["above"]), ", ".join(ps[s]["above"]) or "none") for s in SEAS))
    drawn.append("months with NJ_obs below NJ_N1_lo: " + "; ".join(
        "%s %d (%s)" % (FI.sea_display(s), len(ps[s]["below"]), ", ".join(ps[s]["below"]) or "none") for s in SEAS))
    drawn.append("NJ_obs summed over the 12 months: " + "; ".join("%s %s" % (FI.sea_display(s), FI.fmt_thousands(int(ps[s]["total"])))
                                                                 for s in SEAS) + "; national %s" % FI.fmt_thousands(int(ps["national"]["total"])))
    nat = ps["national"]["series"]
    drawn.append("national scope (not drawn; panel not_drawn of the values table), September to August: NJ_obs %s; NJ_N1_lo %s; "
                 "NJ_N1_median %s; NJ_N1_hi %s" % (fmt_series(nat["NJ_obs"]), fmt_series(nat["NJ_N1_lo"]), fmt_series(nat["NJ_N1_median"]),
                                                   fmt_series(nat["NJ_N1_hi"])))
    drawn.append("band replicates: the N1 interval and median come from the first %d N1 replicates of S00 (min of B_secondary %d and the "
                 "S00 N1 count %d, from the meta of the month table): only these replicates run at depth full and carry the monthly "
                 "counts (lever p2_secondary_b199 of plan K1); percentiles 5 and 95 (numpy nanpercentile); a replicate with a "
                 "non-finite monthly count at any mouth of the scope is left out (79_p2_run_dependence.month_rows)" % (
                     sel["n_band"], sel["B_sec"], sel["B_N1"]))
    drawn.append("no N3 band: the month table of driver 79 carries the N1 columns only (NJ_N1_lo, NJ_N1_hi, NJ_N1_median)")
    drawn.append("definitions: N_J = one-to-one matched pairs of an H cluster peak above u_H(0.95) (runs declustering, r_H = 3 d) and a Q "
                 "cluster peak above u_Q(0.95) (intervals declustering) with t_Q - t_H in [-3, +10] d (spec 4.1); month = calendar "
                 "month of t_H (p2lib.events.monthly_joint_counts); N1 = water years of H permuted by a random derangement (spec 4.3); "
                 "configuration S00 = MERRA-2, window W1, set A, P1 station, level variable S (spec 4.8)")
    if sel["sea_dups"]:
        drawn.append("the sea table holds %d repeated S00 scope rows; the first row of each scope was read" % sel["sea_dups"])
    counts = dict(mouths_national=sel["n_mouths"]["national"], blocks_national=sel["n_blocks"]["national"], panels=4,
                  months=12, n1_band_replicates=sel["n_band"], n1_replicates_s00=sel["B_N1"], b_secondary=sel["B_sec"],
                  joint_events_national=int(ps["national"]["total"]))
    for s in SEAS:
        key = s.replace(" ", "_").lower()
        counts["mouths_%s" % key] = sel["n_mouths"][s]
        counts["joint_events_%s" % key] = int(ps[s]["total"])
    counts = {k_: FI.fmt_thousands(v_) for k_, v_ in counts.items()}
    colours = {FI.sea_display(s): FI.sea_colour(s) for s in SEAS}
    if synthetic:
        report = guard_out(C.fresh(PREVIEW_DIR + "/p2_ijc_fig_checks_%s_v%d.csv" % (name, k)).replace("\\", "/"), True)
    else:
        report = guard_out(C.fresh(os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (name, k))).replace("\\", "/"), False)
    extra = dict(mode=mode + (" (SYNTHETIC TEST DATA: LAYOUT PREVIEW; outputs only in figures/IJC/_synthetic_previews)" if synthetic else ""),
                 ijc_file_checks=None,
                 version_note=VERSION_NOTE,
                 inputs_read="%s and %s with their metas in %s (%s, created %s)" % (MONTH_CSV, SEA_CSV, root, sel["driver_version"],
                                                                                        sel["driver_created"]),
                 input_guard="own P2 guard (assert_p2_inputs): the style-layer guard refuses every file name with 'dependence' or 'null'",
                 layout_cm="panels %.2f x %.2f cm from x %.2f cm, gap %.2f cm, bottom at %.2f cm; column titles at %.2f cm, legend line at "
                           "%.2f cm; figure 17.00 x %.2f cm" % (PW, PH, X0, GAP, Y0, Y_TITLE, Y_LEG, HEIGHT_CM),
                 frame_clearance=json.dumps(frame), text_overlaps=json.dumps(overlap), free_texts_clear_of_panels=json.dumps(clear),
                 panel_letters_over_data=json.dumps(lay["letters"]), legend_outside_panels=json.dumps(legc),
                 markers_clear_of_frames=json.dumps(mclear), watermark=(json.dumps(wmc) if wmc else "none (real mode)"),
                 month_order="water year: September to August (spec 2.5); month of t_H",
                 gate_g2=("SYNTHETIC TEST DATA; no result" if synthetic else "P2 result for the author's gate G2 review; no P3 result"),
                 terms_for_the_caption="joint event N_J (one-to-one matching, 0.95 thresholds, lag window -3 to +10 d); S00 (MERRA-2, W1 "
                                       "water years 1981 to 2023, set A, P1 station, surge S); N1 null (water years of the water level "
                                       "permuted); 90 %% band from the first %d N1 replicates; sums over the mouths of each sea, own y "
                                       "scale per panel" % sel["n_band"],
                 runtime_s=None)
    FI.assert_text_rules(list(drawn), "notes (what is drawn)", allow_turkey=True)
    FI.assert_text_rules([str(v) for v in extra.values()] + [str(v) for v in counts.values()], "notes (other)", allow_turkey=True)

    # ---------------------------------------------------------------------------------------- writes: values, figure, notes
    vals_rec = write_values_p2(df, name, k, scope_txt, DEFINITIONS, inputs_v, values_dir, synthetic, extra=extra_meta)
    log("values table %s (%s rows)" % (vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"])))
    md = dict(Author="Anonymous", Title=name + (" (SYNTHETIC TEST DATA: LAYOUT PREVIEW)" if synthetic else ""))
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, expect_width_cm="full", metadata=md)
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)
    for key in ("png", "pdf", "notes"):
        rec[key] = guard_out(str(rec[key]).replace("\\", "/"), synthetic)
    if not rec.get("pdf_images"):
        rec["rasterised"] = "none (no raster layer; every artist is vector)"
    at_save = rec["ijc_checks"]
    extra["ijc_file_checks"] = ("PNG, PDF and this notes file: %s (code/88_p2_ijc_fig_checks.py through FI.check_files; report %s; run "
                                "on a draft of this file that differs only in this count, then repeated on the delivered files with the "
                                "same counts); PNG and PDF only, at export: %d fail, %d warn, %d pass, %d info%s" % (
                                    TALLY_MARK, report, at_save["fail"], at_save["warn"], at_save["pass"], at_save["info"],
                                    ("; warnings at export: %s" % "; ".join(at_save["warn_rows"][:4])) if at_save["warn_rows"] else ""))
    extra["runtime_s"] = round(time.time() - T0, 1)
    notes, s_files, rep_path = write_notes_p2(rec, drawn, log, report, synthetic,
                                              data_files=[inp["paths"]["month"], inp["paths"]["month_meta"], inp["paths"]["sea"], inp["paths"]["sea_meta"]],
                                              values=vals_rec, counts=counts, colours=colours, extra=extra)
    log("notes %s; PNG %s (%s x %s px), PDF %s (%s bytes), text %.1f to %.1f pt; checker %d fail, %d warn, %d pass, %d info; report %s; %.1f s" % (
        notes, rec["png"], FI.fmt_thousands(rec["png_px"][0]), FI.fmt_thousands(rec["png_px"][1]), rec["pdf"], FI.fmt_thousands(rec["pdf_bytes"]),
        rec["fs_min_drawn"], rec["fs_max_drawn"], s_files["fail"], s_files["warn"], s_files["pass"], s_files["info"], rep_path, time.time() - T0))
    log("=== done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
