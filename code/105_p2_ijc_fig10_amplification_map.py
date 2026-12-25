"""105_p2_ijc_fig10_amplification_map.py  Figure 10 (provisional number) of this study (compound flood drivers at the river mouths of
Türkiye) for the paper: maps of the amplification factors A_null and A_season
at the 1-year event-level pair per mouth, primary configuration S00, flagged values greyed.

Version
  v3 (26 September 2026, fix round of the Durusu outlet review; edited, not yet run). v2 kept as
  code/_prev/105_p2_ijc_fig10_amplification_map_pre_hyrivform_2026-09-26.py.
  Change: the notes lines of the mouths and of the moved markers write '<name> (HYRIV <id>, <sea>)' and '<name> (HYRIV <id>)'
  (v2: '<name> <id>'), and a covering marker is named 'HYRIV <id>' (v2: the bare identifier), so HYRIV 20583903 is written
  'Durusu outlet (HYRIV 20583903, Black Sea)', the form of the author decision of 26 September 2026 and of the house rule
  that a HydroRIVERS identifier reads 'HYRIV <id>'. Drawing and values unchanged; the next run writes fig10 v2.
  v2 (26 September 2026, Durusu outlet round; edited, not yet run). v1 kept as
  code/_prev/105_p2_ijc_fig10_amplification_map_pre_durusu_2026-09-26.py with its outputs (figures/IJC/fig10_amplification_map_ijc_v1.*).
  Change: a mouth without a HydroRIVERS name takes the label of the shared naming table tables/IJC/p2_mouth_display_names_v1.csv
  (code/p2_mouth_names.py) in the notes and the values table (river_basin_name column of the values), so HYRIV 20583903 is written
  "Durusu outlet" (author decision of 26 September 2026) instead of "unnamed". Figure 10 draws no mouth name, so the drawn text does
  not change; the next run writes fig10 v2. The other open items of Figure 10 v1 (checker report file, gof_flag and headline marks,
  the notes wording "bench run") are not addressed by this edit.
  v1 (25 September 2026). First version, written while the real P2 dependence run (driver 79) was in progress and before gate G2:
  P3 (driver 80) has not run, so the layout is proven on the synthetic P3 bench tables (--synthetic) and the real mode refuses to run
  until the real P3 table exists.
  Revision of 25 September 2026 (same day, script still v1): synthetic preview v1 (18:51) carried the notes line of
  p2_figstyle.write_notes that gives the PNG as 17.00 cm wide although it has 2,007 px (16.99 cm), the record issue of Figures 1
  and S2; the notes are now rendered as a draft outside the workspace, the PNG size is read from the pixels and the checker tally
  covers the notes (write_notes_local). Drawing and values unchanged. Script state of preview v1:
  code/_prev/105_p2_ijc_fig10_amplification_map_prev_notesdraft.py.

Purpose
  Draw two stacked maps at the full IJC width of 17.0 cm (provisional widths 8.3 and 17.0 cm, spec r9 retarget section,
  consequence 2), height about 15.3 cm, Arial, at least 7.0 pt, boxed panels with letters (a) and (b), outer frame, EMODnet land
  mask, no borders:
    (a) A_null   = T_AND,null / T_AND    (spec 4.6, D18; the headline amplification factor of H3)
    (b) A_season = T_AND,season / T_AND  (spec 4.6)
  at the 1-year event-level pair (level 1yr: the pair of 1-year marginal levels of discharge Q and of the return-period water level
  TWLd, spec 4.4 and 4.6, H3), pair Q_TWLd (primary), sample combined (1 / T_AND is the mean of the reciprocals of the S_H and S_Q
  values, spec 4.6), one marker per mouth at the mouth position of the master table. The marker fill is the class of the value on a
  logarithmic scale centred on 1: nine classes with the edges 0.1, 0.2, 0.5, 0.8, 1.25, 2, 5 and 10 (symmetric in log: 0.8 and 1.25,
  0.5 and 2, 0.2 and 5, 0.1 and 10; the middle class 0.8 to 1.25 holds 1), colours sampled at the class centres of the Scientific
  colour map roma_r (Crameri 2023; blue below 1, pale green around 1, brown above 1). A mouth whose extrapolation_flag is 1 (spec 4.6:
  T_AND above twice the record, 86 years in W1, or fewer than three observed events in the AND region; the code also flags an
  undefined T_AND) is drawn grey in both maps, whatever its value. A mouth without a value (NaN, for example a mouth outside the
  copula set under gate G2 REFRAME) is drawn as a white circle with a black cross ("Not evaluated"). Markers that would hide each
  other are moved off their mouth by the smallest distance that clears every other marker, legend box and the frame, and joined to
  the mouth by a thin line (same positions in both maps). The shared colour bar sits in the Syrian and Iraqi strip of (b), the grey
  key in the Syrian and Iraqi strip of (a), the symbol of each map in the Georgian zone north of the border; sea names in (a) only.
  The bands (A_*_lo, A_*_hi, 90 % water-year bootstrap on log A; A_null_inner_* at the headline rivers), A_ind, the goodness-of-fit
  flag, the S_H and S_Q rows and the other evaluation levels are written to the values table and not drawn.

Modes
  real (default)   reads <root>/p2_jrp_v1.csv (the highest revision p2_jrp_v1_r<N>.csv when a later P3 run wrote one) with its
                   _meta.json (root default tables/, the output folder of the real run) and the master table
                   tables/p2_outlets_master_v4.csv for the mouth positions. Refuses (exit code 2, nothing written, not even a log
                   line) when the table or its meta is missing, when the meta does not name driver 80 or does not record gate real
                   true, or when the selected rows break the expected schema. Otherwise writes the normal IJC outputs below.
  --synthetic      reads the synthetic P3 bench folder named below instead (the schema map review/p2_p3_table_schema_map_v1.md
                   prefers bench_20260911_20260914_130616/p3: driver 80 v4, 84 columns identical in names and order to the current
                   code, 15 synthetic mouths, 6 headline rivers) with the synthetic master table of the same bench (positions of the
                   synthetic mouths), and writes ONLY into figures/IJC/_synthetic_previews/, every file name carrying the word
                   SYNTHETIC, with the watermark "SYNTHETIC TEST DATA: LAYOUT PREVIEW" drawn diagonally on every panel. Refuses when
                   the bench meta does not record gate real false. --synthetic-bench 034155 selects the thin fallback bench
                   bench_20260912_20260912_034155/b2_p3ok (driver 80 v3, same columns, no headline rows). In synthetic mode the
                   script also places markers for the 59 real set A mouth positions of tables/p2_outlets_master_v4.csv (geometry
                   only, no value) with the same rule, as a stress test of the crowding the real run will meet; the result goes to
                   the log and the notes. It never writes to figures/IJC/ proper, tables/IJC/, logs/ or review/.
  --scratch        development only (with --synthetic): every output goes to <SCRATCH>/fig10_ijc_dev instead.

Inputs (read only)
  real       tables/p2_jrp_v1.csv and _meta.json (code/80_p2_run_jrp.py after gate G2), tables/p2_outlets_master_v4.csv
             (C.OUTPUTS["OUTLETS_MASTER_V4"]), cache/p2_coast_box_v1.npz (through p2_map_helpers.load_coast)
  synthetic  bench/bench_20260911_20260914_130616/p3/p2_jrp_v1.csv and _meta.json, bench/bench_20260911_20260914_130616/input/
             p2_outlets_master_v4.csv (synthetic mouths), cache/p2_coast_box_v1.npz, and tables/p2_outlets_master_v4.csv for the
             positions of the placement stress test only
  No cache/p2_p2_*, cache/p2_p3_* or logs/realrun_* file and no P2 table is read (guard_inputs).
Outputs (never overwritten; k is the first free version of the figure stem)
  real       figures/IJC/fig10_amplification_map_ijc_v<k>.png (300 dpi), .pdf (vector, land raster at 300 dpi, Arial embedded),
             _notes.md; tables/IJC/figvalues/p2_fig10_amplification_map_ijc_values_v<k>.csv and _meta.json;
             logs/105_p2_ijc_fig10_amplification_map.log
  synthetic  figures/IJC/_synthetic_previews/fig10_amplification_map_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md;
             figures/IJC/_synthetic_previews/p2_fig10_amplification_map_ijc_SYNTHETIC_values_v<k>.csv and _meta.json;
             figures/IJC/_synthetic_previews/105_p2_ijc_fig10_amplification_map_SYNTHETIC.log
  Both modes render the notes draft once in the tool cache folder outside the workspace (p2_config.TOOL_CACHE_ROOT, the session
  scratch folder, subfolder ijc_fig10_notes_render/), as scripts 90, 91 and 98 do, so that the PNG size can be read from its pixels
  and the IJC checker tally on the PNG, the PDF and the notes draft can be written into the delivered notes.
  The IJC checker (code/88_p2_ijc_fig_checks.py) runs on the PNG and PDF inside save_figure (tally in the notes); its report on the
  three files with the notes is written by running the checker afterwards with --out in the same folder (synthetic:
  figures/IJC/_synthetic_previews/p2_ijc_fig_checks_fig10_amplification_map_ijc_SYNTHETIC_v<k>.csv; real: review/).

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  Layout revision and the author decision on the page budget (12
  figures); 4.4 (event levels: x_T at T = 1 and 2 years), 4.6 (T_AND per sample and combined, T_AND,season, T_AND,null, A_null,
  A_season, A_ind, evaluation levels, extrapolation flag "greyed in maps", bands on log A), 4.8 (amplification pair 1-year), 6
  (figure 8 of the earlier layout list: map of A_null and A_season at the 1-year pair, flagged values greyed; house figure rules). IJC plan:
  figures/IJC/README_IJC_figures_v4.md section 3, Figure 10. Table schema: review/p2_p3_table_schema_map_v1.md section 4.1 and the
  row recipe of section 8. Where spec and code differ the code is followed (code/80_p2_run_jrp.py jrp_rows, code/p2lib/jrp.py
  _pair_stats, amplification, extrapolation_flag).

Usage
  cd <P2_ROOT>
  set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1
  python -B code/105_p2_ijc_fig10_amplification_map.py --synthetic
  python -B code/105_p2_ijc_fig10_amplification_map.py [--root tables]
  Needs numpy, pandas, matplotlib, cmcrameri 1.8, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle, p2_figstyle_ijc,
  p2_map_helpers, p2_coastmask, p2_cvd, 83_p2_fig_checks.py and 88_p2_ijc_fig_checks.py. No manuscript prose, no caption.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import json
import time
import math
import hashlib
import argparse

import numpy as np
import pandas as pd

_here = os.path.dirname(os.path.abspath(__file__))
_code = _P2 + "/code"
for _p in (_code, _here):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import matplotlib                      # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt        # noqa: E402
from matplotlib.lines import Line2D    # noqa: E402
from matplotlib.collections import LineCollection, PolyCollection   # noqa: E402
import p2_config as C                  # noqa: E402
import p2_figstyle as FS               # noqa: E402
import p2_figstyle_ijc as FI           # noqa: E402
import p2_map_helpers as MH            # noqa: E402
import p2_mouth_names as MN             # noqa: E402  (v2: shared naming table reader)

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

# ------------------------------------------------------------------------------------------------ names and folders
NAME = "fig10_amplification_map_ijc"
NAME_SYN = NAME + "_SYNTHETIC"
SCRIPT = "code/105_p2_ijc_fig10_amplification_map.py"
SCRIPT_VERSION = ("v3 (26 September 2026, mouth names written '<name> (HYRIV <id>)' in the notes; v2 Durusu outlet: names of "
                  "unnamed outlets from the shared naming table)")
LOG_STEM = "105_p2_ijc_fig10_amplification_map"
PREVIEW_DIR = FI.FIGURES_IJC + "/_synthetic_previews"
WATERMARK = "SYNTHETIC TEST DATA: LAYOUT PREVIEW"
BENCHES = {
    "130616": dict(tables=C.P2 + "/bench/bench_20260911_20260914_130616/p3",
                   master=C.P2 + "/bench/bench_20260911_20260914_130616/input/p2_outlets_master_v4.csv",
                   note="driver 80 v4 of 14 September 2026, 432 rows, 15 synthetic mouths, 6 headline rivers (preferred P3 preview of the schema map)"),
    "034155": dict(tables=C.P2 + "/bench/bench_20260912_20260912_034155/b2_p3ok",
                   master=C.P2 + "/bench/bench_20260912_20260912_034155/input/p2_outlets_master_v4.csv",
                   note="driver 80 v3 of 12 September 2026, 360 rows, 15 synthetic mouths, no headline rows, B_boot 5 (fallback bench)"),
}
REAL_MASTER = C.OUTPUTS["OUTLETS_MASTER_V4"]
JRP_RE = re.compile(r"^p2_jrp_v1(?:_r(\d+))?\.csv$")
DRIVER = "80_p2_run_jrp.py"
FORBIDDEN_PREFIXES = ("p2_p2_", "p2_p3_", "realrun_")

# ------------------------------------------------------------------------------------------------ selection (code of driver 80)
SEL = dict(config_id="S00", pair="Q_TWLd", level="1yr", sample="combined")
QUANTITIES = (("a", "A_null", "T_AND_null", r"$\mathit{A}_{\mathrm{null}}$"),
              ("b", "A_season", "T_AND_season", r"$\mathit{A}_{\mathrm{season}}$"))
RECORD_YEARS = {"W1": 43, "W2": 26}           # p2lib.jrp.RECORD_YEARS: extrapolation above twice the record
MIN_AND_EVENTS = 3                            # p2lib.jrp.MIN_AND_EVENTS
KEEP_COLS = ("config_id", "member", "window", "mouth_set", "level_var", "hyriv", "river_basin_name", "sea", "block", "dam_flag",
             "upland_km2", "pair", "sample", "level", "q_level", "h_level", "T_AND", "T_AND_lo", "T_AND_hi", "T_AND_ind", "T_AND_season",
             "T_AND_null", "A_null", "A_null_lo", "A_null_hi", "A_null_inner_lo", "A_null_inner_hi", "A_season", "A_season_lo",
             "A_season_hi", "A_ind", "A_ind_lo", "A_ind_hi", "n_and_events", "extrapolation_flag", "gof_flag", "headline", "B_boot",
             "B_null_median")

# ------------------------------------------------------------------------------------------------ colour classes
CLASS_EDGES = (0.1, 0.2, 0.5, 0.8, 1.25, 2.0, 5.0, 10.0)      # nine classes, symmetric in log about 1, open at both ends
N_CLASSES = len(CLASS_EDGES) + 1
CLASS_FRACS = tuple((i + 0.5) / N_CLASSES for i in range(N_CLASSES))
CMAP_NAME = "roma_r"                          # Scientific colour map (diverging, pale centre distinct from the land colour)
TICK_TEXT = ("0.1", "0.2", "0.5", "0.8", "1.25", "2", "5", "10")
FLAG_GREY = "#808080"                         # extrapolation flag: CIEDE2000 at least 19.5 to every class colour under all simulated deficiencies
MARKER_S = 22.0                               # pt2, the set A glyph area of Figure 1
EDGE_LW = 0.45
R_PT = 0.5 * math.sqrt(MARKER_S) + 0.5 * EDGE_LW      # marker radius with half the edge (pt)
SEP_TRUE_FRAC = 0.75                          # markers at their mouths: centres at least 0.75 of a diameter apart (the lower one keeps 86 % of its area)
GAP_DISP_PT = 0.4                             # a moved marker clears every other marker by this gap
LEADER_LW, LEADER_COLOUR = 0.5, "#333333"
LEADER_CLEAR_PT = 0.4                         # a leader passes at least this far from every marker it does not start under
LEADER_VIS_MIN_PT = 2.5                       # visible length of a leader outside every marker (development run: 1.8 pt read as a dumbbell)
DOT_S = 2.0                                   # black dot at a mouth whose marker was moved, where no other marker covers the mouth
DISP_STEP_DEG, DISP_D_STEP_PT, DISP_D_MAX_PT = 5, 0.5, 40.0
FRAME_MARGIN_PT = R_PT + 1.0
HOLE_MARGIN_PT = R_PT + 0.8
NOTEVAL_O = dict(marker="o", s=MARKER_S, facecolor="white", edgecolor="black", linewidth=EDGE_LW)
NOTEVAL_X = dict(marker="x", s=0.42 * MARKER_S, c="black", linewidths=0.75)
FLAG_STYLE = dict(marker="o", s=MARKER_S, facecolor=FLAG_GREY, edgecolor="black", linewidth=EDGE_LW)
DRAWN_COLOUR, DRAWN_GREY, DRAWN_NOTEVAL = "class colour", "grey (extrapolation flag)", "white circle with cross (not evaluated)"

# ------------------------------------------------------------------------------------------------ layout (cm from the lower left corner)
WIDTH = FI.WIDTH_FULL_CM                      # 17.0
MAP_BOX = MH.BOX_DEFAULT                      # (25, 45, 35.3, 42.7), the box of Figures 1 and 2
W_, E_, S_, N_ = MAP_BOX
MAP_X0, MAP_W = 1.45, 14.95                   # as Figure 2 (c)
MAP_H = MAP_W * (N_ - S_) * MH.ASPECT / (E_ - W_)       # 7.12 cm at the map aspect of 39° N
BOTTOM, GAP_MAPS, TOP = 0.55, 0.25, 0.25
MAP_B_Y0 = BOTTOM
MAP_A_Y0 = BOTTOM + MAP_H + GAP_MAPS
HEIGHT = math.ceil((MAP_A_Y0 + MAP_H + TOP) / 2.54 * FI.DPI - 1e-6) * 2.54 / FI.DPI     # whole print pixels
PPX = MAP_W / (E_ - W_) / 2.54 * 72.0         # pt per degree of longitude on the page
PPY = PPX * MH.ASPECT
LETTER_INSET_CM = 0.10
KEY_SPINE_GAP_MM = 1.0
KEY_EDGE, KEY_LW = "#333333", 0.6
CBAR_LON = (37.75, 44.55)                     # colour bar in the Syrian and Iraqi strip of (b), the extent of Figure 2 (c)
CBAR_LAT = (35.84, 36.04)
CBAR_LABEL = "Amplification factor, 1-year pair"
KEY_ROW_LAT = 35.94                           # keys of (a) in the Syrian and Iraqi strip
KEY_X0 = 37.80
TITLE_FS = 10.0                               # symbol of each map: mathtext at 10 pt, so that the subscript is 7.0 pt
TITLE_XY = (44.70, 42.22)                     # right end and centre of the symbol, Georgian zone north of the border
WM_FS, WM_COLOUR, WM_ALPHA = 16.0, "#8c8c8c", 0.40
LABEL_GAP_MM = 1.0
MARMARA_LEADER_END = (27.62, 40.84)           # sea point of the Sea of Marmara (Figure 2)


# ------------------------------------------------------------------------------------------------ helpers
def refuse(msg):
    """Real-mode refusal: a message on stderr, exit code 2, nothing written."""
    sys.stderr.write("105_p2_ijc_fig10_amplification_map: refused (exit 2, nothing written): %s\n" % msg)
    return 2


def guard_inputs(paths):
    """No cache/p2_p2_*, cache/p2_p3_*, logs/realrun_* file and no P2 table (p2_dependence_*, p2_power_*, p2_sensitivity_*)."""
    out = []
    for p in paths:
        b = os.path.basename(str(p)).lower()
        if b.startswith(FORBIDDEN_PREFIXES) or b.startswith(("p2_dependence_", "p2_power_", "p2_sensitivity_")):
            raise ValueError("input not allowed for this figure: %s" % p)
        out.append(str(p).replace("\\", "/"))
    return out


def json_safe(o):
    if isinstance(o, dict):
        return {str(k): json_safe(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [json_safe(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return f if math.isfinite(f) else ("inf" if f > 0 else "-inf") if math.isinf(f) else None
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def fnum(v, nd=2):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "NaN"
    if isinstance(v, float) and math.isinf(v):
        return "inf"
    return ("%%.%df" % nd) % float(v)


def latest_jrp_table(root):
    """(csv, meta) of the highest revision of p2_jrp_v1.csv in root (p2_config.fresh numbering: none = 1, _r2, _r3 ...), or
    (None, reason). Only file names are listed; nothing is opened."""
    if not os.path.isdir(root):
        return None, "folder %s does not exist" % root
    cands = []
    for f in os.listdir(root):
        m = JRP_RE.match(f)
        if m:
            cands.append((int(m.group(1) or 1), f))
    if not cands:
        return None, "no p2_jrp_v1.csv in %s (P3, driver 80, has not written its tables yet)" % root
    rev, f = max(cands)
    csv_path = os.path.join(root, f).replace("\\", "/")
    meta = csv_path[:-4] + "_meta.json"
    if not os.path.exists(meta):
        return None, "%s has no meta file %s" % (f, os.path.basename(meta))
    return (csv_path, meta), None


def class_index(v):
    """Class of a ratio: 0 below 0.1, 1 for 0.1 <= v < 0.2, ..., 8 for v >= 10 (inf included); -1 for NaN."""
    v = np.asarray(v, float)
    out = np.digitize(np.where(np.isnan(v), 1.0, v), CLASS_EDGES, right=False)
    return np.where(np.isnan(v), -1, out).astype(int)


def class_labels():
    lab = ["below %s" % TICK_TEXT[0]]
    lab += ["%s to %s" % (TICK_TEXT[i], TICK_TEXT[i + 1]) for i in range(len(TICK_TEXT) - 1)]
    lab += ["%s or more" % TICK_TEXT[-1]]
    return lab


def class_colours():
    from matplotlib.colors import to_hex
    cm_ = FS.cmap(CMAP_NAME)
    return [to_hex(cm_(f)) for f in CLASS_FRACS]


def seg_point_dist(a, b, p):
    """Distances from the points p (n x 2) to the segment a-b."""
    a = np.asarray(a, float); b = np.asarray(b, float); p = np.atleast_2d(np.asarray(p, float))
    d = b - a
    L2 = float(d @ d)
    t = np.zeros(len(p)) if L2 == 0 else np.clip(((p - a) @ d) / L2, 0.0, 1.0)
    return np.hypot(*(p - (a + t[:, None] * d)).T)


def segments_cross(a, b, c, d):
    """True when the segments a-b and c-d intersect (proper or touching)."""
    def orient(p, q, r):
        return np.sign((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))
    o1, o2, o3, o4 = orient(a, b, c), orient(a, b, d), orient(c, d, a), orient(c, d, b)
    return bool(o1 != o2 and o3 != o4)


def visible_length(a, b, discs, r):
    """Length (pt) of the segment a-b outside every disc (centres discs, radius r), by sampling at 0.05 pt."""
    L = float(np.hypot(*(np.asarray(b) - np.asarray(a))))
    n = max(int(L / 0.05), 2)
    t = np.linspace(0.0, 1.0, n)
    pts = np.asarray(a)[None, :] + t[:, None] * (np.asarray(b) - np.asarray(a))[None, :]
    inside = np.zeros(n, bool)
    for c in np.atleast_2d(discs):
        inside |= np.hypot(*(pts - c).T) < r
    return L * float((~inside).mean())


# ------------------------------------------------------------------------------------------------ inputs
def load_selection(csv_path, meta_path, master_path, synthetic, log):
    """The S00, Q_TWLd, 1yr, combined rows of the jrp table, one per mouth, joined to the master positions by hyriv; asserts the
    selection, the definitions A = T_ref / T_AND and the extrapolation flag against the code of driver 80 and p2lib.jrp."""
    with open(meta_path, encoding="utf-8") as f:
        meta = json.load(f)
    d = pd.read_csv(csv_path, keep_default_na=True, low_memory=False)
    miss = [c for c in KEEP_COLS if c not in d.columns]
    if miss:
        raise ValueError("jrp table lacks the columns %s" % miss)
    configs = sorted(d.config_id.astype(str).unique())
    s = d[(d.config_id.astype(str) == SEL["config_id"]) & (d.pair == SEL["pair"]) & (d.level == SEL["level"]) & (d["sample"] == SEL["sample"])].copy()
    if s.empty:
        raise ValueError("no rows with %s" % SEL)
    if s.hyriv.duplicated().any():
        raise ValueError("more than one selected row per mouth")
    if set(s.level_var.astype(str)) != {"TWLd"}:
        raise ValueError("level_var of the P3 rows is %s, expected TWLd" % sorted(set(s.level_var.astype(str))))
    windows = sorted(set(s.window.astype(str)))
    if len(windows) != 1 or windows[0] not in RECORD_YEARS:
        raise ValueError("window %s" % windows)
    for c in ("T_AND", "T_AND_lo", "T_AND_hi", "T_AND_null", "T_AND_season", "A_null", "A_null_lo", "A_null_hi", "A_null_inner_lo",
              "A_null_inner_hi", "A_season", "A_season_lo", "A_season_hi", "A_ind", "A_ind_lo", "A_ind_hi", "n_and_events",
              "extrapolation_flag", "gof_flag", "headline", "upland_km2", "q_level", "h_level"):
        s[c] = pd.to_numeric(s[c], errors="coerce")
    m = pd.read_csv(master_path, keep_default_na=True, low_memory=False)
    m = m[["hyriv", "lon_mouth", "lat_mouth", "sea_r2", "river_basin_name", "set_b"] + (["set_a_pre_g1"] if "set_a_pre_g1" in m.columns else [])]
    m = m.rename(columns={"river_basin_name": "name_master"})
    s = s.merge(m, on="hyriv", how="left", validate="one_to_one")
    if s.lon_mouth.isna().any():
        raise ValueError("mouths without a master position: %s" % s.loc[s.lon_mouth.isna(), "hyriv"].tolist())
    bad_sea = s[s.sea.astype(str) != s.sea_r2.astype(str)]
    if len(bad_sea):
        raise ValueError("sea label of the jrp table differs from the master table at %s" % bad_sea.hyriv.tolist())
    # definitions, code of p2lib.jrp: A = T_ref / T_AND (amplification: rate of T_AND over the rate of T_ref); flag
    chk = {}
    for q, ref in (("A_null", "T_AND_null"), ("A_season", "T_AND_season")):
        ok = np.isfinite(s[q]) & np.isfinite(s[ref]) & np.isfinite(s["T_AND"]) & (s["T_AND"] > 0)
        rel = np.abs(s.loc[ok, q] - s.loc[ok, ref] / s.loc[ok, "T_AND"]) / np.maximum(np.abs(s.loc[ok, q]), 1e-12)
        if len(rel) and float(rel.max()) > 1e-5:
            raise ValueError("%s differs from %s / T_AND by %.2e (relative)" % (q, ref, float(rel.max())))
        chk[q] = dict(rows_checked=int(ok.sum()), max_rel_diff=float(rel.max()) if len(rel) else None)
    ry = RECORD_YEARS[windows[0]]
    T = s["T_AND"].to_numpy(float)
    nev = s["n_and_events"].to_numpy(float)
    flag_code = (~np.isfinite(T)) | (np.nan_to_num(T, nan=np.inf) > 2.0 * ry) | (np.nan_to_num(nev, nan=0.0) < MIN_AND_EVENTS)
    have_flag = np.isfinite(s["extrapolation_flag"].to_numpy(float))
    agree = flag_code[have_flag] == (s["extrapolation_flag"].to_numpy(float)[have_flag] == 1)
    if not agree.all():
        raise ValueError("extrapolation_flag differs from the rule of p2lib.jrp.extrapolation_flag at %s" % s.hyriv.to_numpy()[have_flag][~agree].tolist())
    chk["extrapolation_flag"] = dict(rule="T_AND not finite, or T_AND > 2 x %d water years (%s), or n_and_events < %d" % (ry, windows[0], MIN_AND_EVENTS),
                                     rows_checked=int(have_flag.sum()), rows_agree=int(agree.sum()))
    gate = meta.get("gate") or {}
    facts = dict(configs_in_table=configs, n_rows_table=int(len(d)), n_selected=int(len(s)), window=windows[0], record_years=ry,
                 script=meta.get("script"), version=meta.get("version"), created=meta.get("created"), gate_real=gate.get("real"),
                 g2_decision=meta.get("g2_decision"), synthetic_input=meta.get("synthetic_input"), headline_rivers=meta.get("headline_rivers"),
                 B_boot=sorted(set(s.B_boot.dropna().astype(int).tolist())), B_null_median=sorted(set(s.B_null_median.dropna().astype(int).tolist())),
                 definition_checks=chk)
    unnamed_labels = MN.labels()        # v2: shared naming table (Durusu outlet 20583903, ...), else 'unnamed'
    s["name"] = [str(a) if isinstance(a, str) and a.strip() else (str(b) if isinstance(b, str) and b.strip() else
                                                                   unnamed_labels.get(int(h), "unnamed"))
                 for a, b, h in zip(s.river_basin_name, s.name_master, s.hyriv)]
    s["sea_display"] = [FI.sea_display(x) for x in s.sea]
    log("selection %s: %d mouths of %d table rows (configurations in the table %s, window %s, record %d water years); definitions %s" % (
        SEL, len(s), len(d), configs, windows[0], ry, json.dumps(json_safe(chk))))
    return s.reset_index(drop=True), facts, meta


# ------------------------------------------------------------------------------------------------ marker placement
def place_markers(lon, lat, upland, ids, holes_deg, log=None, label="mouths"):
    """Marker positions on the page (pt): a marker stays at its mouth unless it comes closer than SEP_TRUE_FRAC of a diameter to a
    marker already placed (or reaches a moved marker or a leader); larger rivers (upland area) are placed first. A marker that must
    move goes to the nearest position (steps of DISP_D_STEP_PT, directions every DISP_STEP_DEG degrees, the smallest turn from the
    direction away from the markers it meets) that clears every placed marker by GAP_DISP_PT, stays HOLE_MARGIN_PT off every legend
    box and letter box and FRAME_MARGIN_PT inside the frame, keeps its leader LEADER_CLEAR_PT from every marker it does not start
    under, shows at least LEADER_VIS_MIN_PT of leader outside every marker and crosses no other leader. Returns the positions in
    degrees and the records."""
    T = np.column_stack([np.asarray(lon, float) * PPX, np.asarray(lat, float) * PPY])
    n = len(T)
    R = R_PT
    need_true, need_disp = SEP_TRUE_FRAC * 2.0 * R, 2.0 * R + GAP_DISP_PT
    lead_need = R + LEADER_CLEAR_PT + 0.5 * LEADER_LW
    fx0, fx1 = W_ * PPX + FRAME_MARGIN_PT, E_ * PPX - FRAME_MARGIN_PT
    fy0, fy1 = S_ * PPY + FRAME_MARGIN_PT, N_ * PPY - FRAME_MARGIN_PT
    holes = [(h[0] * PPX - HOLE_MARGIN_PT, h[1] * PPY - HOLE_MARGIN_PT, h[2] * PPX + HOLE_MARGIN_PT, h[3] * PPY + HOLE_MARGIN_PT) for h in holes_deg]
    up = np.nan_to_num(np.asarray(upland, float), nan=0.0)
    order = sorted(range(n), key=lambda i: (-up[i], int(ids[i])))
    P = np.full((n, 2), np.nan)
    moved = np.zeros(n, bool)
    placed, leaders, recs = [], {}, []
    in_hole_true = [int(ids[i]) for i in range(n) if any(h[0] <= T[i, 0] <= h[2] and h[1] <= T[i, 1] <= h[3] for h in holes)]
    for i in order:
        p = T[i]
        ok = True
        for j in placed:
            if np.hypot(*(p - P[j])) < (need_disp if moved[j] else need_true):
                ok = False
                break
        if ok:
            for j, (a, b) in leaders.items():
                if float(seg_point_dist(a, b, p)[0]) < lead_need:
                    ok = False
                    break
        if ok:
            P[i] = p
            placed.append(i)
            continue
        conflict = [j for j in placed if np.hypot(*(p - P[j])) < (need_disp if moved[j] else need_true) + 1e-9]
        nat = p - (P[conflict].mean(axis=0) if conflict else p - np.array([0.0, 1.0]))
        th0 = float(np.arctan2(nat[1], nat[0])) if np.hypot(*nat) > 1e-6 else 0.5 * np.pi
        covering = [j for j in placed if np.hypot(*(p - P[j])) < R]
        others = [j for j in placed if j not in covering]
        best, why = None, {"frame": 0, "hole": 0, "marker": 0, "leader_near_marker": 0, "short_leader": 0, "marker_on_leader": 0, "leader_cross": 0}
        for D in np.arange(need_disp, DISP_D_MAX_PT + 1e-9, DISP_D_STEP_PT):
            for deg in range(0, 360, DISP_STEP_DEG):
                th = math.radians(deg)
                q = p + D * np.array([math.cos(th), math.sin(th)])
                if not (fx0 <= q[0] <= fx1 and fy0 <= q[1] <= fy1):
                    why["frame"] += 1
                    continue
                if any(h[0] <= q[0] <= h[2] and h[1] <= q[1] <= h[3] for h in holes):
                    why["hole"] += 1
                    continue
                if placed and float(np.min(np.hypot(*(P[placed] - q).T))) < need_disp:
                    why["marker"] += 1
                    continue
                if others and float(np.min(seg_point_dist(p, q, P[others]))) < lead_need:
                    why["leader_near_marker"] += 1
                    continue
                if visible_length(p, q, np.vstack([P[covering], q[None, :]]) if covering else q[None, :], R) < LEADER_VIS_MIN_PT:
                    why["short_leader"] += 1
                    continue
                if any(float(seg_point_dist(a, b, q)[0]) < lead_need for a, b in leaders.values()):
                    why["marker_on_leader"] += 1
                    continue
                if any(segments_cross(p, q, a, b) for a, b in leaders.values()):
                    why["leader_cross"] += 1
                    continue
                dev = abs((th - th0 + np.pi) % (2.0 * np.pi) - np.pi)
                if best is None or dev < best[0]:
                    best = (dev, q.copy(), D, deg)
            if best is not None:
                break
        if best is None:
            raise AssertionError("no position for the marker of %s %d (rejected candidates: %s)" % (label, int(ids[i]), why))
        P[i] = best[1]
        moved[i] = True
        leaders[i] = (p.copy(), best[1].copy())
        placed.append(i)
        recs.append(dict(hyriv=int(ids[i]), shift_pt=round(float(best[2]), 2), direction_deg=int(best[3]),
                         turn_from_preferred_deg=int(round(math.degrees(best[0]))), covered_by=[int(ids[j]) for j in covering],
                         met=[int(ids[j]) for j in conflict]))
    out = dict(T=T, P=P, moved=moved, leaders=leaders, order=order, records=recs, in_hole_true=in_hole_true,
               lon_drawn=P[:, 0] / PPX, lat_drawn=P[:, 1] / PPY)
    out["verify"] = verify_placement(out, ids)
    if log:
        log("marker placement (%s): %d markers, %d moved %s; check %s" % (label, n, int(moved.sum()), json.dumps(recs), json.dumps(json_safe(out["verify"]))))
    return out


def verify_placement(pl, ids):
    """Asserted properties of a placement: marker separations, leaders clear of markers, no crossing leaders, visible leaders."""
    T, P, moved, leaders = pl["T"], pl["P"], pl["moved"], pl["leaders"]
    n = len(P)
    R = R_PT
    need_true, need_disp = SEP_TRUE_FRAC * 2.0 * R, 2.0 * R + GAP_DISP_PT
    lead_need = R + LEADER_CLEAR_PT + 0.5 * LEADER_LW
    bad, dmin_true, dmin_disp = [], np.inf, np.inf
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.hypot(*(P[i] - P[j])))
            if moved[i] or moved[j]:
                dmin_disp = min(dmin_disp, d)
                if d < need_disp - 1e-9:
                    bad.append(("moved pair", int(ids[i]), int(ids[j]), round(d, 2)))
            else:
                dmin_true = min(dmin_true, d)
                if d < need_true - 1e-9:
                    bad.append(("pair", int(ids[i]), int(ids[j]), round(d, 2)))
    vis, lclear = [], np.inf
    for i, (a, b) in leaders.items():
        cov = [k for k in range(n) if k != i and np.hypot(*(a - P[k])) < R]
        oth = [k for k in range(n) if k != i and k not in cov]
        if oth:
            c = float(np.min(seg_point_dist(a, b, P[oth])))
            lclear = min(lclear, c - R - 0.5 * LEADER_LW)
            if c < lead_need - 1e-9:
                bad.append(("leader near marker", int(ids[i]), round(c, 2)))
        vis.append(visible_length(a, b, P[[i] + cov], R))
        for k, (c1, c2) in leaders.items():
            if k > i and segments_cross(a, b, c1, c2):
                bad.append(("leaders cross", int(ids[i]), int(ids[k])))
    if vis and min(vis) < LEADER_VIS_MIN_PT - 0.05:
        bad.append(("leader shorter than %.1f pt outside the markers" % LEADER_VIS_MIN_PT, round(min(vis), 2)))
    if bad:
        raise AssertionError("marker placement check failed: %s" % bad[:8])
    return dict(n=n, n_moved=int(moved.sum()), min_centre_distance_unmoved_pt=round(dmin_true, 2) if np.isfinite(dmin_true) else None,
                min_centre_distance_with_moved_pt=round(dmin_disp, 2) if np.isfinite(dmin_disp) else None,
                required_unmoved_pt=round(need_true, 2), required_with_moved_pt=round(need_disp, 2),
                leader_min_clearance_pt=round(lclear, 2) if np.isfinite(lclear) else None,
                leader_min_visible_pt=round(min(vis), 2) if vis else None, max_shift_pt=round(max((r["shift_pt"] for r in pl["records"]), default=0.0), 2),
                mouths_inside_legend_boxes=pl["in_hole_true"], ok=True)


def stress_test(holes_deg, log):
    """Placement of the 59 set A positions of the real master table with the same rule (geometry only, no value)."""
    m = pd.read_csv(REAL_MASTER, low_memory=False)
    a = m[m.set_a_pre_g1 == 1]
    pl = place_markers(a.lon_mouth.to_numpy(float), a.lat_mouth.to_numpy(float), a.upland_km2.to_numpy(float), a.hyriv.to_numpy(),
                       holes_deg, log=log, label="real set A positions, stress test")
    v = pl["verify"]
    return dict(source=REAL_MASTER, n_positions=int(len(a)), n_moved=v["n_moved"], max_shift_pt=v["max_shift_pt"],
                min_centre_distance_unmoved_pt=v["min_centre_distance_unmoved_pt"], leader_min_clearance_pt=v["leader_min_clearance_pt"],
                leader_min_visible_pt=v["leader_min_visible_pt"], moved=[dict(hyriv=r["hyriv"], shift_pt=r["shift_pt"]) for r in pl["records"]], ok=v["ok"])


# ------------------------------------------------------------------------------------------------ drawing
def letter(fig, ax, txt):
    """Panel letter of p2_figstyle_ijc with its box LETTER_INSET_CM inside the left and top spines, opaque (Figure 2 practice)."""
    fig.canvas.draw()
    pos = ax.get_position()
    w_cm, h_cm = pos.width * fig.get_figwidth() * 2.54, pos.height * fig.get_figheight() * 2.54
    pad_cm = 0.25 * FI.FS_TITLE / 72.0 * 2.54
    t = FI.panel_letter(ax, txt, x=(LETTER_INSET_CM + pad_cm) / w_cm, y=1.0 - (LETTER_INSET_CM + pad_cm) / h_cm)
    t.get_bbox_patch().set_alpha(1.0)
    return t


def spine_gaps(box):
    """Gaps (mm on the page) of a degree box to the four map spines."""
    mmx, mmy = 10.0 * MAP_W / (E_ - W_), 10.0 * MAP_H / (N_ - S_)
    return dict(left=(box[0] - W_) * mmx, right=(E_ - box[2]) * mmx, bottom=(box[1] - S_) * mmy, top=(N_ - box[3]) * mmy)


def draw_title(fig, ax, math_text):
    """The symbol of the map (A_null or A_season, italic A with an upright subscript) in a key box in the Georgian zone."""
    t = FI.key_text(ax, TITLE_XY[0], TITLE_XY[1], math_text, ha="right", va="center", fs=TITLE_FS)
    x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t)
    return MH.deg_box(ax, x0 - 0.14, y0 - 0.06, x1 + 0.12, y1 + 0.06)


def draw_keys(fig, ax, show_noteval):
    """Keys of (a) in the Syrian and Iraqi strip: grey marker, Extrapolation flag; and, when present, Not evaluated."""
    texts = []
    x = KEY_X0
    MH.key_marker(ax, x, KEY_ROW_LAT, FLAG_STYLE)
    texts.append(FI.key_text(ax, x + 0.20, KEY_ROW_LAT, "Extrapolation flag"))
    if show_noteval:
        tb = MH._text_box_deg(fig, ax, texts[-1])
        x2 = tb[2] + 0.55
        MH.key_marker(ax, x2, KEY_ROW_LAT, NOTEVAL_O)
        MH.key_marker(ax, x2, KEY_ROW_LAT, dict(NOTEVAL_X), zorder=MH.Z_KEY + 1.01)
        texts.append(FI.key_text(ax, x2 + 0.20, KEY_ROW_LAT, "Not evaluated"))
    bxs = [MH._text_box_deg(fig, ax, t) for t in texts]
    r_deg = R_PT / PPX
    x0 = KEY_X0 - r_deg - 0.10
    return MH.deg_box(ax, x0, min(b[1] for b in bxs) - 0.09, max(b[2] for b in bxs) + 0.10, max(b[3] for b in bxs) + 0.09)


def draw_colourbar(fig, ax, colours):
    """Class colour bar (vector polygons, legend gid): nine classes of equal width, the two end classes as triangles (open ends),
    tick marks and labels at the eight inner edges below, the label above."""
    lon0, lon1 = CBAR_LON
    lat0, lat1 = CBAR_LAT
    xs = np.linspace(lon0, lon1, N_CLASSES + 1)
    mid = 0.5 * (lat0 + lat1)
    polys = []
    for i in range(N_CLASSES):
        if i == 0:
            polys.append([(xs[0], mid), (xs[1], lat0), (xs[1], lat1)])
        elif i == N_CLASSES - 1:
            polys.append([(xs[i], lat0), (xs[i + 1], mid), (xs[i], lat1)])
        else:
            polys.append([(xs[i], lat0), (xs[i + 1], lat0), (xs[i + 1], lat1), (xs[i], lat1)])
    ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="black", linewidths=0.4, zorder=MH.Z_KEY + 1,
                                     gid=MH.GID_LEGEND, joinstyle="miter"))
    texts = []
    tl = 0.05
    for k, lab in enumerate(TICK_TEXT):
        x = xs[k + 1]
        ax.plot([x, x], [lat0 - tl, lat0], color="black", linewidth=0.5, zorder=MH.Z_KEY + 1.1, gid=MH.GID_LEGEND, solid_capstyle="butt")
        texts.append(FI.key_text(ax, x, lat0 - tl - 0.035, lab, ha="center", va="top"))
    texts.append(FI.key_text(ax, 0.5 * (lon0 + lon1), lat1 + 0.035, CBAR_LABEL, ha="center", va="bottom"))
    bxs = [(lon0, lat0 - tl, lon1, lat1)] + [MH._text_box_deg(fig, ax, t) for t in texts]
    x0, y0, x1, y1 = min(b[0] for b in bxs), min(b[1] for b in bxs), max(b[2] for b in bxs), max(b[3] for b in bxs)
    return MH.deg_box(ax, x0 - 0.10, y0 - 0.06, x1 + 0.10, y1 + 0.06), xs


def watermark(ax):
    """Large light diagonal watermark of the synthetic preview, one per panel, along the panel diagonal (basemap gid, so that the
    layout checks read it as part of the background; drawn below the mouths)."""
    ang = math.degrees(math.atan2(MAP_H, MAP_W))
    return ax.text(0.5, 0.5, WATERMARK, transform=ax.transAxes, rotation=ang, rotation_mode="anchor", ha="center", va="center",
                   fontsize=WM_FS, fontweight="bold", color=WM_COLOUR, alpha=WM_ALPHA, zorder=MH.Z_SEALABEL + 0.1, gid=MH.GID_BASEMAP,
                   clip_on=True)


def draw_markers(ax, pv):
    """Leaders, mouth dots and markers of one panel from the rows of the values table (in drawing order)."""
    pv = pv.sort_values("draw_order")
    mv = pv[pv.moved == 1]
    if len(mv):
        segs = [[(r.lon_mouth, r.lat_mouth), (r.lon_drawn, r.lat_drawn)] for r in mv.itertuples()]
        ax.add_collection(LineCollection(segs, colors=LEADER_COLOUR, linewidths=LEADER_LW, zorder=MH.Z_DATA - 0.1, capstyle="butt"))
        dots = mv[mv.mouth_covered == 0]
        if len(dots):
            ax.scatter(dots.lon_mouth, dots.lat_mouth, s=DOT_S, c="black", marker="o", linewidths=0, zorder=MH.Z_DATA - 0.05)
    ax.scatter(pv.lon_drawn, pv.lat_drawn, s=MARKER_S, c=list(pv.fill_hex), marker="o", edgecolors="black", linewidths=EDGE_LW, zorder=MH.Z_DATA)
    ne = pv[pv.drawn_as == DRAWN_NOTEVAL]
    if len(ne):
        ax.scatter(ne.lon_drawn, ne.lat_drawn, s=NOTEVAL_X["s"], c="black", marker="x", linewidths=NOTEVAL_X["linewidths"], zorder=MH.Z_DATA + 0.01)
    return dict(markers=int(len(pv)), leaders=int(len(mv)), mouth_dots=int((mv.mouth_covered == 0).sum()) if len(mv) else 0,
                crosses=int(len(ne)))


def sea_label_artist(ax, text):
    for t in ax.texts:
        if t.get_gid() == MH.GID_BASEMAP and t.get_text().replace("\n", " ") == text:
            return t
    raise KeyError(text)


def keep_labels_off_spines(fig, ax, labels, coast, pts, log):
    """Move a sea label inward when its text lies less than LABEL_GAP_MM from a map spine; the moved box keeps its sea (or land)
    fraction and 0.15 degrees from every marker and mouth (adapted copy of the Figure 2 helper, script 90)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    axb = ax.get_window_extent(ren)
    out = {}
    for key, rec in labels.items():
        t = sea_label_artist(ax, rec["text"])
        bb = t.get_window_extent(ren)
        gaps = dict(left=(bb.x0 - axb.x0) / mm, right=(axb.x1 - bb.x1) / mm, bottom=(bb.y0 - axb.y0) / mm, top=(axb.y1 - bb.y1) / mm)
        dx_px = max(0.0, LABEL_GAP_MM - gaps["left"]) * mm - max(0.0, LABEL_GAP_MM - gaps["right"]) * mm
        dy_px = max(0.0, LABEL_GAP_MM - gaps["bottom"]) * mm - max(0.0, LABEL_GAP_MM - gaps["top"]) * mm
        moved = None
        if dx_px or dy_px:
            x, y = t.get_position()
            px, py = ax.transData.transform((x, y))
            nx, ny = ax.transData.inverted().transform((px + dx_px + np.sign(dx_px) * 1.0, py + dy_px + np.sign(dy_px) * 1.0))
            t.set_position((nx, ny))
            x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t)
            frac = MH.mask_fraction(coast, x0, y0, x1, y1, "land" if rec.get("on_land") else "sea")
            need = 1.0 - 1e-9 if rec.get("on_land") else 0.995
            dxm = np.clip(np.abs(pts[:, 0] - 0.5 * (x0 + x1)) - 0.5 * (x1 - x0), 0, None)
            dym = np.clip(np.abs(pts[:, 1] - 0.5 * (y0 + y1)) - 0.5 * (y1 - y0), 0, None)
            dm = float(np.hypot(dxm, dym).min())
            assert frac >= need and dm >= 0.15, "sea label %s moved off the spine breaks its checks: fraction %.3f, distance %.3f" % (key, frac, dm)
            rec.update(lon=float(nx), lat=float(ny), sea_fraction=MH.mask_fraction(coast, x0, y0, x1, y1, "sea"), box=(x0, y0, x1, y1), moved=True)
            moved = dict(shift_deg=(round(float(nx - x), 3), round(float(ny - y), 3)), fraction=round(float(frac), 4), distance_deg=round(dm, 3))
            fig.canvas.draw(); bb = t.get_window_extent(ren)
            gaps = dict(left=(bb.x0 - axb.x0) / mm, right=(axb.x1 - bb.x1) / mm, bottom=(bb.y0 - axb.y0) / mm, top=(axb.y1 - bb.y1) / mm)
        assert min(gaps.values()) >= LABEL_GAP_MM - 0.05, "sea label %s still %.2f mm from a spine" % (key, min(gaps.values()))
        out[key] = dict(min_gap_mm=round(float(min(gaps.values())), 2), moved=moved)
    log("sea labels off the spines (at least %.1f mm): %s" % (LABEL_GAP_MM, out))
    return out


def marmara_leader(fig, ax, labels, coast, pts, log):
    """Thin leader from the Sea of Marmara label on Thracian land to a sea point of the Sea of Marmara (adapted copy of the Figure 2
    helper); the end point is sea on the mask and the leader keeps 0.15 degrees from every marker and mouth."""
    rec = labels["Marmara"]
    if not rec.get("on_land"):
        return None
    t = sea_label_artist(ax, rec["text"])
    x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t)
    ex, ey = MARMARA_LEADER_END
    sx, sy = 0.5 * (x0 + x1) + 0.12, y0 - 0.02
    assert MH.mask_fraction(coast, ex - 0.03, ey - 0.03, ex + 0.03, ey + 0.03, "sea") >= 1.0 - 1e-9, "leader end is not sea"
    dist = float(np.min(seg_point_dist((sx, sy), (ex, ey), pts)))
    assert dist >= 0.15, "Marmara leader passes %.3f degrees from a marker or mouth" % dist
    ax.add_line(Line2D([sx, ex], [sy, ey], color=FI.NEUTRALS["sea_text"], linewidth=0.5, zorder=MH.Z_SEALABEL, gid=MH.GID_BASEMAP,
                       solid_capstyle="round"))
    out = dict(start=(round(sx, 3), round(sy, 3)), end=(ex, ey), distance_deg=round(dist, 3))
    log("Sea of Marmara leader: %s" % out)
    return out


def letter_margins(fig, axes, log):
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    out = {}
    for ax in axes:
        axb = ax.get_window_extent(ren)
        for t in [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LETTER]:
            bb = t.get_bbox_patch().get_window_extent(ren)
            gl, gt = (bb.x0 - axb.x0) / mm, (axb.y1 - bb.y1) / mm
            out[t.get_text()] = dict(left_mm=round(float(gl), 2), top_mm=round(float(gt), 2))
            assert gl >= 0.5 and gt >= 0.5, "letter %s box too close to the spines" % t.get_text()
    log("letter boxes inside the spines: %s" % out)
    return out


def text_overlaps(fig, axes, log):
    """No two drawn texts of a map (letters, keys, sea labels; tick labels and the watermark left out) overlap, and no sea label meets
    a key box (ink boxes as in p2_map_helpers.check_layout)."""
    from matplotlib.transforms import Bbox
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    bad, n = [], 0
    for ax in axes:
        items = []
        for t in ax.texts:
            if not t.get_visible() or not t.get_text().strip() or t.get_text() == WATERMARK:
                continue
            e = t.get_bbox_patch().get_window_extent(ren) if t.get_bbox_patch() is not None else t.get_window_extent(ren)
            dy = 0.12 * e.height
            items.append((t.get_text().replace("\n", " "), t.get_gid(), Bbox([[e.x0 + 0.5, e.y0 + dy], [e.x1 - 0.5, e.y1 - dy]])))
        boxes = [p.get_window_extent(ren) for p in ax.patches if p.get_gid() == MH.GID_LEGEND]
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                n += 1
                if items[i][2].overlaps(items[j][2]):
                    bad.append((items[i][0], items[j][0]))
            if items[i][1] == MH.GID_BASEMAP:
                for b in boxes:
                    if items[i][2].overlaps(b):
                        bad.append((items[i][0], "key box"))
    log("text overlaps: %d pairs tested, %d overlaps %s" % (n, len(bad), bad[:6]))
    assert not bad, "overlapping texts: %s" % bad[:6]
    return dict(pairs=n, overlaps=0)


def cvd_classes(colours, log):
    """CIEDE2000 between adjacent class colours, from the grey of the flag to every class colour, and from every class colour to the
    land and sea colours, under normal vision and the three simulated deficiencies (p2_cvd)."""
    import p2_cvd
    from matplotlib.colors import to_rgb
    rgb = [np.array(to_rgb(c)) for c in colours]
    grey = np.array(to_rgb(FLAG_GREY))
    ls = {k: np.array(to_rgb(FI.NEUTRALS[k])) for k in ("land", "sea")}
    out = {}
    for k in p2_cvd.KINDS:
        lab = [p2_cvd.rgb_to_lab(p2_cvd.simulate(c, k)) for c in rgb]
        g = p2_cvd.rgb_to_lab(p2_cvd.simulate(grey, k))
        adj = [float(p2_cvd.delta_e_2000(lab[i], lab[i + 1])) for i in range(len(lab) - 1)]
        dg = [float(p2_cvd.delta_e_2000(g, x)) for x in lab]
        dls = [float(p2_cvd.delta_e_2000(p2_cvd.rgb_to_lab(p2_cvd.simulate(v, k)), x)) for v in ls.values() for x in lab]
        out[k] = dict(adjacent_min=round(min(adj), 2), grey_to_class_min=round(min(dg), 2), class_to_land_or_sea_min=round(min(dls), 2))
    lstar = [round(float(p2_cvd.rgb_to_lab(c)[0]), 1) for c in rgb]
    worst = dict(adjacent_min=min(v["adjacent_min"] for v in out.values()), grey_to_class_min=min(v["grey_to_class_min"] for v in out.values()),
                 class_to_land_or_sea_min=min(v["class_to_land_or_sea_min"] for v in out.values()))
    log("class colours %s: L* %s; CIEDE2000 %s; worst %s" % (colours, lstar, out, worst))
    assert worst["adjacent_min"] >= p2_cvd.LEVELS_PASS, "adjacent class colours too close under a simulated deficiency: %s" % worst
    return dict(per_kind=out, worst=worst, lstar=lstar)


# ------------------------------------------------------------------------------------------------ values and notes
def write_values_local(df, name, version, tables_dir, scope, definitions, inputs, gate_text, data_status, extra):
    """The values table of the IJC practice (p2_figstyle_ijc.write_values) written here, because that helper refuses any input named
    jrp (the gate G2 guard of batch 1) and writes a gate text that does not hold for a P3 figure. Never overwrites."""
    os.makedirs(tables_dir, exist_ok=True)
    stem = "%s/p2_%s_values_v%d" % (tables_dir, name, int(version))
    p_csv, p_meta, n = stem + ".csv", stem + "_meta.json", 2
    while os.path.exists(p_csv) or os.path.exists(p_meta):
        p_csv, p_meta = "%s_r%d.csv" % (stem, n), "%s_r%d_meta.json" % (stem, n)
        n += 1
    text = df.to_csv(index=False, float_format="%.6f", lineterminator="\n")
    FI.assert_text_rules([text], "values table", allow_turkey=True)
    data = text.encode("utf-8")
    sha = hashlib.sha256(data).hexdigest()
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, script_version=SCRIPT_VERSION, figure=name, version=int(version),
                journal=FI.JOURNAL, data_status=data_status, scope=scope, gate=gate_text, definitions=definitions,
                inputs={k: FS.file_facts(v) for k, v in inputs.items()}, n_rows=int(len(df)), columns=list(df.columns), csv_bytes=len(data),
                csv_sha256=sha)
    meta.update(extra or {})
    mtxt = json.dumps(json_safe(meta), indent=1, ensure_ascii=False)
    FI.assert_text_rules([mtxt], "values meta", allow_turkey=True)
    with open(p_csv, "xb") as f:
        f.write(data)
    with open(p_meta, "x", encoding="utf-8") as f:
        f.write(mtxt)
    return dict(csv=p_csv.replace("\\", "/"), meta=p_meta.replace("\\", "/"), sha256=sha, n_rows=int(len(df)))


TALLY_MARK = "IJC_TALLY_PENDING"


def write_notes_local(record, drawn, data_files, counts, colours, colormaps, layout_checks, extra, values, log):
    """The notes file of the IJC practice (p2_figstyle_ijc.write_notes) through p2_figstyle.write_notes under the IJC constants,
    without the gate G2 input guard of batch 1 (this figure reads a P3 table by design; guard_inputs applies instead). The widths are
    written as spec r9 gives them (8.3 and 17.0 cm, provisional). The notes are rendered once as a draft in the tool cache folder
    outside the workspace (p2_config.TOOL_CACHE_ROOT, as scripts 90, 91 and 98 do), the PNG size of the Files line is replaced by the
    size read from its pixels (p2_figstyle.write_notes prints the figure width, 17.00 cm, for a PNG of 2,007 px, 16.99 cm; the record
    issue of Figures 1 and S2), the IJC checker runs on the PNG, the PDF and the draft, its tally replaces TALLY_MARK, and the text is
    written to record['notes'] (never overwritten)."""
    if os.path.exists(record["notes"]):
        raise FileExistsError("never overwrite: %s" % record["notes"])
    data_files = guard_inputs(list(data_files) + [values["csv"], values["meta"]])
    FI.assert_text_rules(list(drawn), "notes (what is drawn)", allow_turkey=True)
    ex = dict(journal=FI.JOURNAL, widths_ijc_cm="8.3 single column and 17.0 full width (provisional, design_spec_paper2_2026-09-11_r9.md, "
                                                 "section Layout revision, consequence 2)",
              width_this_figure="%.2f cm (full width)" % record["width_cm"], max_height_cm=FI.MAX_HEIGHT_CM, min_font_pt=FI.MIN_FONT_PT,
              font_sizes_pt="minimum %.1f, legend %.1f, base %.1f, label %.1f, panel letter %.1f, map symbol %.1f with its subscript at %.1f" % (
                  FI.FS_MIN, FI.FS_LEGEND, FI.FS_BASE, FI.FS_LABEL, FI.FS_TITLE, TITLE_FS, 0.7 * TITLE_FS))
    s = record.get("ijc_checks")
    if s:
        ex["ijc_file_checks_png_pdf"] = "%d fail, %d warn, %d pass, %d info (code/88_p2_ijc_fig_checks.py on the PNG and PDF inside save_figure, before this notes file)%s" % (
            s["fail"], s["warn"], s["pass"], s["info"], ("; warnings: %s" % "; ".join(s["warn_rows"][:4])) if s["warn_rows"] else "")
    ex["ijc_file_checks_png_pdf_notes"] = TALLY_MARK
    ex["values_table"] = "%s (%s rows, SHA-256 %s) with meta %s" % (values["csv"], FI.fmt_thousands(values["n_rows"]), values["sha256"][:16], values["meta"])
    ex.update(extra or {})
    FI.assert_text_rules([str(v) for v in ex.values()], "notes (other)", allow_turkey=True)
    base = os.path.basename(record["notes"])
    tmp_dir = "%s/ijc_fig10_notes_render/%s_%d" % (C.TOOL_CACHE_ROOT, time.strftime("%Y%m%d_%H%M%S"), os.getpid())
    os.makedirs(tmp_dir, exist_ok=False)
    draft = "%s/%s" % (tmp_dir, base)
    with FI.ijc_constants(WIDTHS_CM=(FI.WIDTH_ONE_COL_CM, FI.WIDTH_TWO_COL_CM)):       # the Style line names the two widths of spec r9 only
        FS.write_notes(dict(record, notes=draft), drawn, data_files=data_files, counts=json_safe(counts), colours=colours, colormaps=colormaps,
                       layout_checks=layout_checks, script=SCRIPT, extra=ex)
    with open(draft, encoding="utf-8") as f:
        text = f.read()
    png_w, png_h = (record["png_px"][0] / record["dpi"] * 2.54, record["png_px"][1] / record["dpi"] * 2.54)
    old = "%.1f dpi, %.2f x %.2f cm," % (record["dpi"], record["width_cm"], record["height_cm"])
    new = "%.1f dpi, %.2f x %.2f cm (from the pixels; the page of the PDF is %.2f x %.2f cm)," % (
        record["dpi"], png_w, png_h, record["pdf_page_cm"][0], record["pdf_page_cm"][1])
    png_line = [ln for ln in text.splitlines() if ln.startswith("- PNG: ")]
    assert len(png_line) == 1 and png_line[0].count(old) == 1, "PNG line of the notes draft not found: %r" % png_line
    text = text.replace(png_line[0], png_line[0].replace(old, new))
    _, _, s0 = FI.check_files([record["png"], record["pdf"], draft], write=False)
    tally = "%d fail, %d warn, %d pass, %d info (code/88_p2_ijc_fig_checks.py on the PNG, the PDF and the draft of this notes file%s)%s" % (
        s0["fail"], s0["warn"], s0["pass"], s0["info"], ", which differs from it only in this tally",
        ("; warnings: %s" % "; ".join(s0["warn_rows"][:4])) if s0["warn_rows"] else "")
    assert text.count(TALLY_MARK) == 1
    text = text.replace(TALLY_MARK, tally)
    FS.assert_no_dashes(text, "notes")
    FI.assert_text_rules([text], "notes", allow_turkey=True)
    with open(record["notes"], "x", encoding="utf-8") as f:
        f.write(text)
    log("notes draft %s rendered and checked (%s); PNG size %.2f x %.2f cm from its pixels" % (draft, tally, png_w, png_h))
    if s0["fail"]:
        raise AssertionError("IJC file checks failed on the PNG, PDF and notes draft: %s" % s0["fail_rows"][:6])
    return record["notes"]


# ------------------------------------------------------------------------------------------------ main
def parse(argv):
    ap = argparse.ArgumentParser(description="this study IJC Figure 10: A_null and A_season maps at the 1-year pair (17.0 cm)")
    ap.add_argument("--root", default="tables", help="folder of the real P3 tables (default tables/, the output folder of the real run)")
    ap.add_argument("--synthetic", action="store_true", help="read the synthetic P3 bench tables and write only a watermarked preview")
    ap.add_argument("--synthetic-bench", default="130616", choices=sorted(BENCHES), help="bench folder of the synthetic mode (default 130616, preferred)")
    ap.add_argument("--scratch", action="store_true", help="development only, with --synthetic: outputs under <SCRATCH>/fig10_ijc_dev")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse(sys.argv[1:] if argv is None else argv)
    synthetic = bool(args.synthetic)
    if args.scratch and not synthetic:
        return refuse("--scratch is for development runs of the synthetic mode only")
    # ---------------- inputs (the real mode refuses here, before anything is written)
    if synthetic:
        bench = BENCHES[args.synthetic_bench]
        found, why = latest_jrp_table(bench["tables"])
        if found is None:
            return refuse("synthetic bench: %s" % why)
        csv_path, meta_path = found
        master_path = bench["master"]
        if not os.path.exists(master_path):
            return refuse("synthetic master table missing: %s" % master_path)
    else:
        root = args.root if os.path.isabs(args.root) else os.path.join(C.P2, args.root)
        root = os.path.normpath(root).replace("\\", "/")
        found, why = latest_jrp_table(root)
        if found is None:
            return refuse("real input table missing: %s" % why)
        csv_path, meta_path = found
        master_path = REAL_MASTER
        if not os.path.exists(master_path):
            return refuse("master table missing: %s" % master_path)
    with open(meta_path, encoding="utf-8") as f:
        meta0 = json.load(f)
    real_flag = (meta0.get("gate") or {}).get("real")
    if not str(meta0.get("script", "")).replace("\\", "/").endswith(DRIVER):
        return refuse("%s does not name driver 80 (script %r)" % (meta_path, meta0.get("script")))
    if synthetic and real_flag is not False:
        return refuse("the bench meta %s does not record gate real false" % meta_path)
    if not synthetic and real_flag is not True:
        return refuse("the meta %s does not record gate real true (a synthetic table in the real folder?)" % meta_path)
    inputs = dict(jrp_table=csv_path, jrp_meta=meta_path, master=master_path, coast_cache=MH.COAST_CACHE_DEFAULT)
    if synthetic:
        inputs["master_for_stress_test"] = REAL_MASTER
    guard_inputs(inputs.values())

    # ---------------- outputs and log
    if synthetic:
        out_dir = (C.SCRATCH + "/fig10_ijc_dev") if args.scratch else PREVIEW_DIR
        figures_dir = values_dir = out_dir
        os.makedirs(out_dir, exist_ok=True)
        name = NAME_SYN
        log = C.logger(out_dir + "/%s_SYNTHETIC.log" % LOG_STEM)
    else:
        FI.ensure_dirs()
        figures_dir, values_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        name = NAME
        log = FI.logger(LOG_STEM)
    T0 = time.time()
    log("=== %s %s (%s); mode %s" % (SCRIPT, SCRIPT_VERSION, " ".join(sys.argv[1:] if argv is None else argv),
                                     "SYNTHETIC (bench %s: %s)" % (args.synthetic_bench, BENCHES[args.synthetic_bench]["note"]) if synthetic else "real"))
    k = FI.next_version(name, figures_dir=figures_dir)
    log("figure version v%d (first free) in %s; layout %.2f x %.2f cm, maps %.2f x %.3f cm" % (k, figures_dir, WIDTH, HEIGHT, MAP_W, MAP_H))
    sel, facts, meta = load_selection(csv_path, meta_path, master_path, synthetic, log)
    colours = class_colours()
    cvd = cvd_classes(colours, log)

    # ---------------- figure skeleton: maps, letters, symbols, keys, colour bar (the legend boxes are the holes of the placement)
    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT)
    ax_a = FI.add_axes_cm(fig, MAP_X0, MAP_A_Y0, MAP_W, MAP_H)
    ax_b = FI.add_axes_cm(fig, MAP_X0, MAP_B_Y0, MAP_W, MAP_H)
    coast = MH.load_coast(log=log)
    base = {}
    for key_, ax in (("a", ax_a), ("b", ax_b)):
        base[key_] = FI.draw_basemap(ax, coast, log=log)
    ax_a.tick_params(labelbottom=False)
    letters = {"a": letter(fig, ax_a, "(a)"), "b": letter(fig, ax_b, "(b)")}
    boxes = {"a": {}, "b": {}}
    boxes["a"]["symbol"] = draw_title(fig, ax_a, QUANTITIES[0][3])
    boxes["b"]["symbol"] = draw_title(fig, ax_b, QUANTITIES[1][3])
    ne_any = bool(sel.A_null.isna().any() or sel.A_season.isna().any())
    boxes["a"]["keys"] = draw_keys(fig, ax_a, show_noteval=ne_any)
    boxes["b"]["colour_bar"], cbar_edges_lon = draw_colourbar(fig, ax_b, colours)
    gaps = {}
    for p_, bx in boxes.items():
        for k_, b_ in bx.items():
            g_ = spine_gaps(b_)
            gaps["%s_%s" % (p_, k_)] = {s_: round(float(v_), 2) for s_, v_ in g_.items()}
            assert min(g_.values()) >= KEY_SPINE_GAP_MM - 1e-9, "key %s of (%s) is %.2f mm from a map spine" % (k_, p_, min(g_.values()))
    log("key frames to the map spines (mm): %s" % gaps)
    wm = []
    if synthetic:
        wm = [watermark(ax_a), watermark(ax_b)]
    holes = [b_ for bx in boxes.values() for b_ in bx.values()] + [MH.letter_box_deg(fig, ax_a, letters["a"]), MH.letter_box_deg(fig, ax_b, letters["b"])]

    # ---------------- marker placement (one placement for both maps)
    pl = place_markers(sel.lon_mouth.to_numpy(float), sel.lat_mouth.to_numpy(float), sel.upland_km2.to_numpy(float), sel.hyriv.to_numpy(), holes, log=log)
    stress = stress_test(holes, log) if synthetic else None

    # ---------------- values table (every drawn number), then read back and drawn from the file
    order_pos = {i: n_ for n_, i in enumerate(pl["order"])}
    covered = {}
    for i, (a, b) in pl["leaders"].items():
        covered[i] = int(any(np.hypot(*(a - pl["P"][j])) < R_PT for j in range(len(sel)) if j != i))
    labs = class_labels()
    rows = []
    for panel, q, ref, _ in QUANTITIES:
        for i, r in sel.iterrows():
            v = float(r[q]) if np.isfinite(r[q]) or np.isinf(r[q]) else np.nan
            ci = int(class_index([v])[0])
            flag = r.extrapolation_flag
            if np.isnan(v):
                drawn, fill = DRAWN_NOTEVAL, "#ffffff"
            elif flag == 1:
                drawn, fill = DRAWN_GREY, FLAG_GREY
            else:
                drawn, fill = DRAWN_COLOUR, colours[ci]
            rows.append(dict(panel=panel, quantity=q, hyriv=int(r.hyriv), river_basin_name=r["name"], sea_r2=r.sea, sea=r.sea_display,
                             value=v, band_lo=float(r[q + "_lo"]), band_hi=float(r[q + "_hi"]),
                             inner_lo=float(r.A_null_inner_lo) if q == "A_null" else np.nan, inner_hi=float(r.A_null_inner_hi) if q == "A_null" else np.nan,
                             class_index=ci, class_label=labs[ci] if ci >= 0 else "none", drawn_as=drawn, fill_hex=fill,
                             extrapolation_flag=r.extrapolation_flag, gof_flag=r.gof_flag, headline=r.headline, n_and_events=r.n_and_events,
                             T_AND=r.T_AND, T_AND_lo=r.T_AND_lo, T_AND_hi=r.T_AND_hi, T_AND_reference=float(r[ref]), reference=ref,
                             A_ind=r.A_ind, upland_km2=r.upland_km2, dam_flag=r.dam_flag,
                             lon_mouth=r.lon_mouth, lat_mouth=r.lat_mouth, lon_drawn=float(pl["lon_drawn"][i]), lat_drawn=float(pl["lat_drawn"][i]),
                             moved=int(pl["moved"][i]), mouth_covered=covered.get(i, 0), draw_order=order_pos[i],
                             config_id=r.config_id, member=r.member, window=r.window, mouth_set=r.mouth_set, pair=r.pair, level=r.level,
                             sample=r["sample"], level_var=r.level_var, B_boot=r.B_boot, B_null_median=r.B_null_median,
                             data_status="SYNTHETIC TEST DATA" if synthetic else "P3 result"))
    vdf = pd.DataFrame(rows)
    definitions = {
        "A_null": "T_AND,null / T_AND at the 1-year pair (spec 4.6, D18; code p2lib.jrp.amplification: the rate 1 / T_AND over the rate 1 / T_AND,null); "
                  "T_AND,null is the median over B_null_median N1 replicates (spec 4.6)",
        "A_season": "T_AND,season / T_AND at the 1-year pair; T_AND,season uses the month-matched P(Q_win > q) (spec 4.6); on the combined row the "
                    "code takes T_AND,season of the S_H sample (p2lib.jrp._pair_stats)",
        "T_AND": "combined sample: 1 / T_AND = (1 / T_AND,S_H + 1 / T_AND,S_Q) / 2 (spec 4.6), years",
        "value": "the drawn factor (inf kept, class 10 or more)", "band_lo, band_hi": "A_*_lo and A_*_hi of the jrp table: 90 % water-year bootstrap on log A (not drawn)",
        "inner_lo, inner_hi": "A_null_inner_lo and A_null_inner_hi: headline rivers only, inner N1 null in the first bootstrap replicates (not drawn)",
        "class_index": "0 below 0.1, 1 for 0.1 to 0.2, 2 for 0.2 to 0.5, 3 for 0.5 to 0.8, 4 for 0.8 to 1.25, 5 for 1.25 to 2, 6 for 2 to 5, 7 for 5 to 10, "
                       "8 for 10 or more (lower edge included); -1 for NaN",
        "drawn_as": "%s; %s (extrapolation_flag 1, whatever the value); %s (NaN value)" % (DRAWN_COLOUR, DRAWN_GREY, DRAWN_NOTEVAL),
        "extrapolation_flag": "1 when T_AND is above twice the record (%d years in %s) or fewer than %d observed events lie in the AND region, or T_AND is "
                              "undefined (spec 4.6; p2lib.jrp.extrapolation_flag); the combined row counts the S_H events" % (2 * facts["record_years"], facts["window"], MIN_AND_EVENTS),
        "gof_flag": "mouth-level multiplier Cramér-von Mises rejection after Benjamini-Hochberg, primary pair, S_H (not drawn)",
        "lon_drawn, lat_drawn, moved, mouth_covered": "marker position on the map; moved 1 when the marker was moved off its mouth (joined by a leader); "
                                                      "mouth_covered 1 when another marker covers the mouth point (no dot drawn there)",
        "draw_order": "placement and drawing order (larger upland area first; later markers on top)",
    }
    gate_text = ("SYNTHETIC TEST DATA: layout preview from the synthetic P3 bench %s; no real P2 or P3 result" % BENCHES[args.synthetic_bench]["tables"]
                 if synthetic else "P3 result of driver 80 (after gate G2; g2_decision %s)" % facts["g2_decision"])
    vals_rec = write_values_local(vdf, name, k, values_dir, scope="A_null and A_season at the 1-year pair per mouth (S00, Q_TWLd, combined) with their bands, flags and marker positions",
                                  definitions=definitions, inputs=inputs, gate_text=gate_text,
                                  data_status="SYNTHETIC TEST DATA: LAYOUT PREVIEW" if synthetic else "real",
                                  extra=dict(selection=SEL, table_facts=facts, class_edges=list(CLASS_EDGES), class_colours=colours, colour_map=CMAP_NAME,
                                             class_fractions=[round(f, 6) for f in CLASS_FRACS], flag_grey=FLAG_GREY, placement=pl["verify"],
                                             placement_moved=pl["records"], stress_test_real_set_a_positions=stress, cvd=cvd))
    log("wrote %s (%d rows, SHA-256 %s) and %s" % (vals_rec["csv"], vals_rec["n_rows"], vals_rec["sha256"][:16], vals_rec["meta"]))
    vals = pd.read_csv(vals_rec["csv"], keep_default_na=True)
    assert len(vals) == len(vdf)

    # ---------------- markers of both maps from the written table
    drawn_counts = {}
    for panel, q, ref, _ in QUANTITIES:
        ax = ax_a if panel == "a" else ax_b
        drawn_counts[panel] = draw_markers(ax, vals[vals.panel == panel])
    # sea labels in (a), avoiding markers, mouths and leaders
    pa = vals[vals.panel == "a"]
    lead_pts = []
    for r in pa[pa.moved == 1].itertuples():
        for t_ in np.linspace(0, 1, 9):
            lead_pts.append((r.lon_mouth + t_ * (r.lon_drawn - r.lon_mouth), r.lat_mouth + t_ * (r.lat_drawn - r.lat_mouth)))
    pts = np.vstack([pa[["lon_drawn", "lat_drawn"]].to_numpy(float), pa[["lon_mouth", "lat_mouth"]].to_numpy(float)] + ([np.array(lead_pts)] if lead_pts else []))
    labels = FI.place_sea_labels(fig, ax_a, coast, avoid=pts, log=log)
    assert all(v_.get("placed") for v_ in labels.values()), "a sea label was not placed: %s" % labels
    assert labels["Marmara"]["text"] == "Sea of Marmara", "Sea of Marmara not written in full: %r" % labels["Marmara"]
    spine_lab = keep_labels_off_spines(fig, ax_a, labels, coast, pts, log)
    leader_m = marmara_leader(fig, ax_a, labels, coast, pts, log)
    raster = [FI.rasterise_dense(ax_a), FI.rasterise_dense(ax_b)]
    FI.outer_frame(fig)
    frame = MH.assert_clear_of_frame(fig, log=log)
    margins = letter_margins(fig, [ax_a, ax_b], log)
    overl = text_overlaps(fig, [ax_a, ax_b], log)
    chk_a = MH.check_layout(fig, ax_a, boxes["a"], coast, log=log)
    chk_b = MH.check_layout(fig, ax_b, boxes["b"], coast, log=log)
    MH.assert_layout_ok(chk_a)
    MH.assert_layout_ok(chk_b)
    wm_rec = None
    if synthetic:
        fig.canvas.draw(); ren = fig.canvas.get_renderer()
        wm_rec = []
        for ax, t in ((ax_a, wm[0]), (ax_b, wm[1])):
            e, axe = t.get_window_extent(ren), ax.get_window_extent(ren)
            assert t.get_text() == WATERMARK and e.x0 >= axe.x0 and e.x1 <= axe.x1 and e.y0 >= axe.y0 and e.y1 <= axe.y1, "watermark outside its panel"
            wm_rec.append(dict(size_pt=WM_FS, angle_deg=round(float(t.get_rotation()), 2), width_cm=round(e.width / fig.dpi * 2.54, 2)))
        log("watermark %r on both panels: %s" % (WATERMARK, wm_rec))
    md = dict(Author="Anonymous")
    if synthetic:
        md["Subject"] = "%s: this study Figure 10 layout preview for the %s, not a result" % (WATERMARK, FI.JOURNAL)
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, expect_width_cm=WIDTH, metadata=md)
    assert rec["version"] == k, (rec["version"], k)
    for key_ in ("png", "pdf", "notes"):
        rec[key_] = rec[key_].replace("\\", "/")
    plt.close(fig)
    if synthetic:
        for p_ in (rec["png"], rec["pdf"], rec["notes"], vals_rec["csv"], vals_rec["meta"]):
            assert "SYNTHETIC" in os.path.basename(p_), p_
            assert os.path.abspath(p_).startswith(os.path.abspath(out_dir)), p_

    # ---------------- notes (facts only; the caption is the author's text)
    fmt = FI.fmt_thousands
    n_m = len(sel)
    by_sea = {FI.sea_display(s_): int((sel.sea == s_).sum()) for s_ in FI.SEA_ORDER}
    n_flag = int((sel.extrapolation_flag == 1).sum())
    cls_counts = {}
    for panel, q, _, _ in QUANTITIES:
        pv = vals[vals.panel == panel]
        cls_counts[q] = {labs[c_]: int(((pv.class_index == c_) & (pv.drawn_as == DRAWN_COLOUR)).sum()) for c_ in range(N_CLASSES)}
        cls_counts[q]["grey"] = int((pv.drawn_as == DRAWN_GREY).sum())
        cls_counts[q]["not evaluated"] = int((pv.drawn_as == DRAWN_NOTEVAL).sum())
    mouth_lines = []
    for r in sel.sort_values(["sea", "lon_mouth"]).itertuples():
        mouth_lines.append("%s (HYRIV %d, %s): A_null %s [%s, %s], A_season %s [%s, %s], T_AND %s years, events %s%s%s" % (
            r.name, int(r.hyriv), r.sea_display, fnum(r.A_null), fnum(r.A_null_lo), fnum(r.A_null_hi), fnum(r.A_season), fnum(r.A_season_lo),
            fnum(r.A_season_hi), fnum(r.T_AND, 1), fnum(r.n_and_events, 0), ", extrapolation flag" if r.extrapolation_flag == 1 else "",
            ", headline river" if r.headline == 1 else ""))
    moved_lines = []
    for rr in pl["records"]:
        nm = sel.loc[sel.hyriv == rr["hyriv"], "name"].iloc[0]
        moved_lines.append("%s (HYRIV %d) moved %.1f pt (%.2f mm) towards %d degrees (0 = east, counter-clockwise), mouth %s" % (
            nm, rr["hyriv"], rr["shift_pt"], rr["shift_pt"] * 25.4 / 72.0, rr["direction_deg"],
            "under the marker of %s" % ", ".join("HYRIV %d" % int(h) for h in rr["covered_by"]) if rr["covered_by"] else "marked by a black dot"))
    drawn = []
    if synthetic:
        drawn.append("SYNTHETIC TEST DATA: LAYOUT PREVIEW. Every value drawn here comes from the synthetic P3 bench %s (%s) and the synthetic mouths of %s "
                     "(names Synthetic 03 to Synthetic 19, positions on the coast of Türkiye chosen by the bench); nothing here is a result, and the "
                     "watermark SYNTHETIC TEST DATA: LAYOUT PREVIEW is drawn diagonally across both maps (%.0f pt bold, grey %s at opacity %.2f, along the "
                     "panel diagonal at %.1f degrees, below the markers)" % (BENCHES[args.synthetic_bench]["tables"], BENCHES[args.synthetic_bench]["note"],
                                                                            master_path, WM_FS, WM_COLOUR, WM_ALPHA, math.degrees(math.atan2(MAP_H, MAP_W))))
    drawn += [
        "layout at 17.0 cm: two maps stacked, (a) A_null above and (b) A_season below, each %.2f x %.2f cm (box 25 to 45° E, 35.3 to 42.7° N, aspect of "
        "39° N, the box of Figures 1 and 2), %.2f cm apart; x tick labels on (b) only; figure %.2f x %.2f cm; panel letters boxed 1 mm inside the spines; "
        "EMODnet land mask, coastline, no borders" % (MAP_W, MAP_H, GAP_MAPS, WIDTH, HEIGHT),
        "selection of the jrp table %s (written by %s, %s): config_id %s, pair %s (discharge Q and the return-period water level TWLd), level %s "
        "(the 1-year event-level pair of spec 4.4 and 4.6, H3), sample %s (1 / T_AND the mean of the reciprocals of the S_H and S_Q values); %d mouths "
        "(%s); window %s" % (csv_path, facts["script"], facts["version"], SEL["config_id"], SEL["pair"], SEL["level"], SEL["sample"], n_m,
                             ", ".join("%s %d" % kv for kv in by_sea.items()), facts["window"]),
        "(a) A_null = T_AND,null / T_AND, T_AND,null the median over %s N1 replicates of the bench run (B_null_median; 199 in the plan of spec 4.6); "
        "(b) A_season = T_AND,season / T_AND, T_AND,season with the month-matched P(Q_win > q); both checked against their definition on every row "
        "(largest relative difference %.1e and %.1e)" % (", ".join(str(b_) for b_ in facts["B_null_median"]), facts["definition_checks"]["A_null"]["max_rel_diff"] or 0.0,
                                                         facts["definition_checks"]["A_season"]["max_rel_diff"] or 0.0),
        "marker fill: nine classes of the factor on a logarithmic scale centred on 1, edges 0.1, 0.2, 0.5, 0.8, 1.25, 2, 5 and 10 (lower edge included; "
        "symmetric in log: 0.8 and 1.25, 0.5 and 2, 0.2 and 5, 0.1 and 10), colours sampled at the class centres (i + 0.5) / 9 of the Scientific colour "
        "map %s: %s; circle %.0f pt squared, black edge %.2f pt" % (CMAP_NAME, ", ".join("%s %s" % (l_, c_) for l_, c_ in zip(labs, colours)), MARKER_S, EDGE_LW),
        "greyed: the %d mouths with extrapolation_flag 1 are drawn grey %s in both maps whatever their value (a mid grey, not the house neutral flagged "
        "#b0b0b0, which comes within CIEDE2000 9.1 of the 0.5 to 0.8 class under simulated protanopia) (spec 4.6: T_AND above twice the record, %d years "
        "in %s, or fewer than %d observed events in the AND region; the code also flags an undefined T_AND; the combined row counts the S_H events); the flag "
        "was recomputed from T_AND and n_and_events and agrees on %d of %d rows" % (n_flag, FLAG_GREY, 2 * facts["record_years"], facts["window"], MIN_AND_EVENTS,
                                                                                  facts["definition_checks"]["extrapolation_flag"]["rows_agree"],
                                                                                  facts["definition_checks"]["extrapolation_flag"]["rows_checked"]),
        "not evaluated (NaN value): white circle with a black cross; %d in (a), %d in (b)%s" % (cls_counts["A_null"]["not evaluated"], cls_counts["A_season"]["not evaluated"],
                                                                                               "; key shown" if ne_any else "; no such mouth, so the key is not drawn"),
        "class counts of the coloured markers: A_null %s; A_season %s" % (json.dumps(cls_counts["A_null"], ensure_ascii=False), json.dumps(cls_counts["A_season"], ensure_ascii=False)),
        "colour bar in the Syrian and Iraqi strip of (b): nine class boxes of equal width from %.2f to %.2f° E and %.2f to %.2f° N, the two end classes as "
        "triangles (open classes below 0.1 and 10 or more), black edges 0.4 pt, tick marks and labels at the eight inner edges, label above: %s"
        % (CBAR_LON[0], CBAR_LON[1], CBAR_LAT[0], CBAR_LAT[1], CBAR_LABEL),
        "keys: the grey marker with Extrapolation flag in the Syrian and Iraqi strip of (a); the symbol of each map (italic A with the subscript null or season, "
        "mathtext at %.0f pt with the subscript at %.1f pt) in a box in the Georgian zone north of the border; every key frame at least %.1f mm from the map "
        "spines (%s)" % (TITLE_FS, 0.7 * TITLE_FS, KEY_SPINE_GAP_MM, json.dumps(gaps)),
        "marker placement (same positions in both maps): a marker stays on its mouth unless its centre comes closer than %.2f pt (0.75 of a diameter) to a "
        "marker placed before it, larger upland areas first; a marker that must move goes to the nearest free position at least %.2f pt from every other "
        "marker, off the key and letter boxes and inside the frame, joined to its mouth by a %.1f pt line %s drawn under the markers with at least %.1f pt "
        "visible outside the markers; %d of %d moved%s" % (
            SEP_TRUE_FRAC * 2 * R_PT, 2 * R_PT + GAP_DISP_PT, LEADER_LW, LEADER_COLOUR, LEADER_VIS_MIN_PT, len(pl["records"]), n_m, (": " + "; ".join(moved_lines)) if moved_lines else ""),
        "placement check: %s" % json.dumps(json_safe(pl["verify"])),
    ]
    if stress:
        drawn.append("placement stress test (synthetic mode only, geometry without values): the %d set A mouth positions of %s placed with the same rule "
                     "and the same key boxes: %d moved, largest move %.1f pt, smallest centre distance of unmoved markers %s pt, leaders at least %s pt clear "
                     "of other markers and at least %s pt visible; every check passes" % (
                         stress["n_positions"], REAL_MASTER, stress["n_moved"], stress["max_shift_pt"], stress["min_centre_distance_unmoved_pt"],
                         stress["leader_min_clearance_pt"], stress["leader_min_visible_pt"]))
    drawn += [
        "sea names in (a) only (p2_map_helpers.place_sea_labels, 0.15 degrees from every marker, mouth and leader): %s%s" % (
            "; ".join("%s at %.2f° E %.2f° N%s" % (v_["text"], v_["lon"], v_["lat"], " (on land beside the sea)" if v_.get("on_land") else "") for v_ in labels.values()),
            "; the Sea of Marmara label is joined to its sea by a thin leader" if leader_m else ""),
        "mouth values (factor [90 %% band]; bands not drawn): %s" % "; ".join(mouth_lines),
        "not drawn (values table only): the bands A_null_lo, A_null_hi, A_season_lo, A_season_hi, the inner-null bands A_null_inner_lo and A_null_inner_hi "
        "of the headline rivers, A_ind, the goodness-of-fit flag gof_flag (%d mouths with 1), the headline marker, the S_H and S_Q rows, the pair Q_S and "
        "the levels 2yr, u095, u098, 10yr and 50yr" % int((sel.gof_flag == 1).sum()),
        "colour vision (p2_cvd, CIEDE2000 under normal vision and simulated protanopia, deuteranopia and tritanopia): adjacent classes at least %.2f, grey of "
        "the flag to every class at least %.2f, classes to the land and sea colours at least %.2f" % (cvd["worst"]["adjacent_min"], cvd["worst"]["grey_to_class_min"],
                                                                                                    cvd["worst"]["class_to_land_or_sea_min"]),
        "terms for the caption: A_null and A_season with their definitions; the 1-year pair; the combined sample; the nine classes and the open end classes; "
        "grey for the extrapolation flag and its rule; the moved markers and their lines; the land mask (EMODnet); the Scientific colour map roma (Crameri 2023)",
    ]
    counts = dict(mouths=n_m, mouths_by_sea=by_sea, extrapolation_flag=n_flag, gof_flag=int((sel.gof_flag == 1).sum()),
                  headline=int((sel.headline == 1).sum()), moved_markers=len(pl["records"]), classes=cls_counts, drawn=drawn_counts,
                  stress_test_moved=stress["n_moved"] if stress else None)
    lay = dict(legends={}, letters={}, sea_labels=labels)
    for p_, ch in (("a", chk_a), ("b", chk_b)):
        for k_, v_ in ch["legends"].items():
            lay["legends"]["(%s) %s" % (p_, k_)] = v_
        lay["letters"].update(ch["letters"])
    la = [chk_a["legend_artists"], chk_b["legend_artists"]]
    lay["legend_artists"] = dict(n=sum(x["n"] for x in la), n_outside=sum(x["n_outside"] for x in la), n_text_overlaps=sum(x["n_text_overlaps"] for x in la),
                                 ok=all(x["ok"] for x in la))
    extra = dict(mode="SYNTHETIC TEST DATA: LAYOUT PREVIEW (bench %s)" % args.synthetic_bench if synthetic else "real",
                 script_version=SCRIPT_VERSION, table=csv_path, table_meta_created=facts["created"],
                 g2_decision=facts["g2_decision"] if facts["g2_decision"] else "none recorded in the table meta",
                 colours_note="no categorical colour: the class colours come from %s, the grey of the extrapolation flag is %s and the not-evaluated "
                              "marker is white with a black cross" % (CMAP_NAME, FLAG_GREY),
                 headline_rivers_of_the_run=facts["headline_rivers"], B_boot=facts["B_boot"],
                 frame_clearance=json.dumps(frame), letter_margins_mm=json.dumps(margins), text_overlaps=json.dumps(overl),
                 sea_labels_off_spines=json.dumps(spine_lab), rasterised=json.dumps(raster), watermark=json.dumps(wm_rec) if wm_rec else "none (real mode)",
                 spec="design_spec_paper2_2026-09-11_r10.md: retarget section, page decision, 4.4, 4.6, 4.8, 6 (figure 8 of the earlier layout list)",
                 runtime_s=round(time.time() - T0, 1))
    notes = write_notes_local(rec, drawn, data_files=list(inputs.values()), counts=counts, colours={},
                              colormaps=[CMAP_NAME], layout_checks=lay, extra=extra, values=vals_rec, log=log)
    log("wrote %s" % notes)
    log("=== done in %.1f s: %s, %s, %s" % (time.time() - T0, rec["png"], rec["pdf"], notes))
    return 0


if __name__ == "__main__":
    sys.exit(main())
