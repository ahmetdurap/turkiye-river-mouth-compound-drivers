"""99_p2_ijc_fig06_lags.py  Figure 6 (provisional number) of this study for the paper (IJC, the journal): lags between the discharge peaks and the water-level peaks at the river mouths of Türkiye.

Version
  v4 (26 September 2026, fix round of the Durusu outlet review; edited, not yet run). v3 kept as
  code/_prev/99_p2_ijc_fig06_lags_pre_hyrivform_2026-09-26.py.
  Change: the notes list of mouths without a value writes '<name> (HYRIV <id>)' (v3: '<name> <id>'), so HYRIV 20583903
  is written 'Durusu outlet (HYRIV 20583903)', the form of the author decision of 26 September 2026 and of the house rule
  that a HydroRIVERS identifier reads 'HYRIV <id>'. Drawing and values unchanged; the next run writes fig06 v2.
  v3 (26 September 2026, Durusu outlet round; edited, not yet run). v2 kept as code/_prev/99_p2_ijc_fig06_lags_pre_durusu_2026-09-26.py
  with its outputs (figures/IJC/fig06_lags_ijc_v1.*). Change: NAME_UNNAMED is read from the shared naming table
  tables/IJC/p2_mouth_display_names_v1.csv (code/p2_mouth_names.py), so HYRIV 20583903 is written "Durusu outlet" (author decision of
  26 September 2026) in the values table (name_tr) and the notes instead of "unnamed". Figure 6 draws no mouth name, so the drawn text
  does not change; the next run writes fig06 v2.
  v2 (25 September 2026). Review round 1 of v1. New layout of two rows of four boxed panels: row 1 is the centroid lag of every
  mouth against upland area, one panel per sea, 22 % wider and 24 % taller than the v1 sea panels, with the three discharge members
  offset side by side; row 2 holds the member lag differences (spec 3.6 and MS-m7) and the two lag physics panels on block means.
  The v1 sea panels against travel time are dropped (per-mouth travel time and upland area correlate strongly; the travel time test
  runs on block means and stays in panel (h)); the dashed reference line "l_c = travel time" (not a spec quantity) is dropped; the
  window confound of ERA5 is resolved in panel (f) by comparing MERRA-2 and ERA5 on the same window W2; the n of the travel time test
  is its own count; the y range of row 1 follows the data (multiples of 3 d inside the lag window) instead of the fixed -3 to +10 d, so
  that the cluster of small basins spreads over more height; panel letters always sit in the upper left corner (the y axes reserve
  the letter band above the data); tick labels
  are plain numbers with thousands separators and no text uses mathtext scripts, so no glyph is drawn below 7 pt apart from the
  house superscript of km2 (unit_label); the travel time item is no longer listed as a spec and code disagreement (HydroRIVERS
  DIST_UP_KM is the length of the longest upstream path, which is the spec definition).
  v1 (25 September 2026). First version. Its preview v1 came from an intermediate state of the script and its preview v2 from the
  final v1 state; the edit between the two was not copied to code/_prev/ (recorded here). The final v1 state is kept as
  code/_prev/99_p2_ijc_fig06_lags_pre_review1_2026-09-25.py.

Purpose
  Draw the centroid lag l_c of every set-A mouth against its upland area (log axis) for the three discharge members (MERRA-2, ERA5,
  GloFAS v4; house markers and colours), one panel per sea; the member lag differences MERRA-2 minus GloFAS v4 (the code's own
  quantity with its bootstrap band) and MERRA-2 minus ERA5 on the common window W2; and the block means of the MERRA-2 l_c against
  the block means of upland area and of travel time with the Spearman correlations and block-permutation p of driver 79 (spec 4.2,
  lag physics). Full IJC width 17.0 cm (provisional), 8.0 cm high. Nothing is computed here beyond reading, checking and plotting
  the driver 79 tables, one difference of two mouth-table values (panel (f)), and the travel time per mouth (the formula of
  p2lib.runner.travel_time_days, reproduced and checked against the block means of the lag table).

Modes
  real (default)  --root tables (default; the real output folder of driver 79). Refuses to run, and writes nothing (no figure, no
                  values, no log), when p2_dependence_lag_v1.csv, p2_dependence_mouth_v1.csv or one of their _meta.json files is
                  missing in the root, when a second copy (_r2, _r3 ...) of either table makes the choice ambiguous (name the files with
                  --lag-csv and --mouth-csv), when a meta says synthetic_input true, or when the root lies inside bench/.
  synthetic       --synthetic reads the bench folder named in BENCH_P2 below instead of --root (bench_20260911_20260914_170347/p2:
                  driver 79 v4 and runner v6, the current table schema, 15 synthetic mouths) and writes ONLY to
                  figures/IJC/_synthetic_previews/: the figure, notes, values table, values meta, checker report and log, every file name
                  holding the word SYNTHETIC; every panel carries the light diagonal watermark "SYNTHETIC TEST DATA: LAYOUT PREVIEW".
                  Nothing is written to figures/IJC/ proper, tables/IJC/, tables/, review/ or logs/ in this mode (asserted per path).
  --scratch       with --synthetic only: development run, every output goes to <p2_config.TOOL_CACHE_ROOT>/ijc_fig06_dev instead.

Panels (17.0 cm wide, 8.0 cm high; Arial, at least 7 pt; boxed panels; letters (a) to (h), always in the upper left corner, with a
short panel title beside the letter)
  Row 1, x = upland area (km2, log axis; upland_km2 of the mouth table, S00 rows), y = centroid lag l_c (days):
    (a) Black Sea, (b) Sea of Marmara, (c) Aegean Sea, (d) Mediterranean Sea (sea colour square in the title): l_c (lc_unrounded,
        positive when the discharge peak follows the water-level peak) of each mouth of the sea for ERA5 (S02, W2; open square,
        #999933), MERRA-2 (S00, W1; filled circle, #44AA99, drawn on top) with its 90 % water-year bootstrap band (vertical grey line;
        lc_lo and lc_hi of the mouth table S00 rows, all B_boot replicates) and GloFAS v4 (S03, W1, the set-A mouths paired with a
        GloFAS reach; open triangle, #882255). The three members of a mouth are offset side by side by DODGE_CM (ERA5 left, MERRA-2 at
        the true upland area, GloFAS v4 right). A mouth whose l_c is undefined (no lag of the window with positive adjusted Kendall
        tau; lc_unrounded empty) is drawn in the strip labelled "none" below the lag axis. y: multiples of 3 d covering every drawn l_c and band
        end, inside the lag window (lower end 0 or -3 d, upper end at least 3 and at most +10 d), shared by the four sea panels.
  Row 2:
    (e) member lag difference MERRA-2 minus GloFAS v4 on W1 (lc_diff_merra2_glofas of the lag table member rows) with its 90 % band
        (lc_diff_merra2_glofas_lo and _hi: paired bootstrap replicates, first B_secondary) against upland area, at the paired mouths;
        triangle filled with the sea colour.
    (f) member lag difference MERRA-2 minus ERA5 on W2: lc_unrounded of S01 (MERRA-2, W2) minus lc_unrounded of S02 (ERA5, W2) of
        the mouth table, against upland area; square filled with the sea colour; no band (the tables hold no paired replicates of
        this difference). (e) and (f) share their y axis (symmetric about 0, from the data and bands).
    (g) block means (lag table row_type block): lc_block (nanmean of the MERRA-2 l_c over the mouths of the block) against
        exp(log_area_block) (geometric mean upland area of the block), diamond filled with the sea colour; below the panel the
        Spearman correlation spearman_area and its block-permutation p_perm_area (summary row); n in the title (blocks with a
        defined block mean, n_blocks of the summary row).
    (h) lc_block against travel_time_d_block (mean travel time of the block; DIST_UP_KM / 86.4 per mouth) with spearman_travel and
        p_perm_travel; n in the title is the count of blocks with both a defined block mean and a travel time (recounted here,
        because the summary row stores the n of the area test only). (g) and (h) share their y axis (from the block means).
  Every panel: dotted zero line, light grey guides at the other labelled y ticks, a thin separator above the "none" strip. The x
  limits of the area panels ((a) to (g)) are the same and are set from the mouths and blocks (PAD_CM beyond the extreme values);
  a tick is labelled only when its label fits inside the panel and clear of its neighbours.

Quantities (named as spec 4.1, 4.2 and the code define them)
  l_c: tau-weighted centroid lag over the lags of the window [-3, +10] d with positive adjusted Kendall tau (3-day block maxima, adjusted
  on the day-of-year PIT), l_c = sum_l l tau_l+ / sum_l tau_l+ (p2lib.events.centroid_lag; lag l = day of Q minus day of H). The
  unrounded value is drawn (lc_unrounded; the lag table uses the same). Band: 90 % percentile interval over the water-year bootstrap
  replicates. Member lag difference (spec 3.6 "MERRA-2 minus GloFAS lag differences"; MS-m7 "member lag differences"): MERRA-2 l_c
  minus the other member's l_c on the same window. Spearman correlation on block means with the two-sided block-permutation
  p = [1 + #{b: |r_b| >= |r_obs|}] / (B_perm + 1) (p2lib.inference.spearman_block_permutation; blocks with an undefined block mean are
  left out). Travel time: DIST_UP_KM / 86.4 d (1 m s-1 along the longest upstream path; HydroRIVERS DIST_UP_KM is the distance from
  the reach outlet to the most upstream source, that is the sum of LENGTH_KM along the longest upstream path of spec 4.2).

Inputs (read only)
  real       <root>/p2_dependence_lag_v1.csv and _meta.json (driver 79 lag_rows: block, summary and member rows)
             <root>/p2_dependence_mouth_v1.csv and _meta.json (driver 79 mouth rows: S00 attributes and bands; S01, S02 and S03 for
             panels (e) and (f) and the checks; S04 as a not-drawn control)
             the HydroRIVERS attributes named in travel_time_source (p2_config.P1_HYRIV_ATTRS for the real run)
  synthetic  bench/bench_20260911_20260914_170347/p2/ with the same file names; travel time source
             bench/bench_20260911_20260914_170347/input/hydrorivers_tr_bbox_attrs.csv (named in the bench lag table)
  Never read: cache/p2_p2_*, cache/p2_p3_*, logs/realrun_* (refused by the input guard), any P3 table.
Outputs (never overwritten; k is the first free version of the figure stem)
  real       figures/IJC/fig06_lags_ijc_v<k>.png, .pdf, _notes.md; tables/IJC/figvalues/p2_fig06_lags_ijc_values_v<k>.csv and
             _meta.json; review/p2_ijc_fig_checks_fig06_lags_ijc_v<k>.csv (checker report); logs/99_p2_ijc_fig06_lags.log
  synthetic  figures/IJC/_synthetic_previews/fig06_lags_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md,
             p2_fig06_lags_ijc_SYNTHETIC_values_v<k>.csv and _meta.json, fig06_lags_ijc_SYNTHETIC_v<k>_checks.csv,
             fig06_lags_ijc_SYNTHETIC.log

Checks in the run (the run stops on the first failure)
  table schema (every column read exists); prefix of the lag rows (S00, merra2, W1, level_var S); one mouth row per mouth and run,
  dropped rows (dropped_reason not empty) left out; the lag member rows name the same mouths as the S00 mouth rows; lc_merra2,
  lc_era5 and lc_glofas of the lag table equal lc_unrounded of the S00, S02 and S03 mouth rows; lc_diff_merra2_glofas equals
  lc_merra2 minus lc_glofas; lc_block, log_area_block and travel_time_d_block recomputed from the mouths reproduce the lag table,
  and the Spearman correlations recomputed from the block means reproduce spearman_area and spearman_travel, with n_blocks equal to
  the recounted n of the area test; window lengths 43 (W1) and 26 (W2) water years; drawn markers inside their panels and at least
  0.3 pt from the frames; no data under a panel letter or title; titles inside their panels; no two texts overlap; free texts
  outside the data panels; legends outside the panels and clear of the outer frame; IJC live checks, export checks and the file
  checks of code/88_p2_ijc_fig_checks.py on the PNG, PDF and notes.

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  Retarget to the IJC (widths), author decision on the page budget (12 figures, 1.5 line spacing; Figure 6 about 8 cm high, sharing a
  page with Figure 5); 2.3 (set A), 2.5 (W1 and W2); 3.6 (discharge timing: MERRA-2 minus GloFAS lag differences rather than absolute
  lags); 3.7 (spatial blocks); 4.1 (lag window, lag sign); 4.2 item 1 (centroid lag, band) and the lag physics paragraph (Spearman
  on block means, block permutation, travel time); 4.8 (members S00, S01, S02, S03; S04 as a not-drawn control); 6 (Figure 5 of the
  earlier layout list: centroid lag against upland area and travel time, by member); 11 (MS-m7, lag physics); index
  figures/IJC/README_IJC_figures_v4.md section 3 (Figure 6 of the IJC plan).

Spec and code (the code is followed; reported in the notes)
  1. Bands: the spec sets B = 1,000 bootstrap replicates; the lag table bands (lc_merra2_lo, lc_era5_lo, lc_glofas_lo and the band of
     lc_diff_merra2_glofas drawn in (e)) use only the first B_secondary replicates (compute plan K1), while lc_lo and lc_hi of the
     mouth table use all B_boot replicates. The MERRA-2 band drawn in row 1 is the mouth table band.
  2. Where no adjusted tau is positive the code sets lc (rounded) to 0 with a flag and lc_unrounded empty, yet computes a band from the
     replicates that have a defined l_c (also for lc_diff_merra2_glofas); the figure draws such a mouth in the "none" strip without a
     band.
  3. Blocks with an undefined block mean are dropped from the Spearman tests; the summary row stores n_blocks of the area test only.
  4. Spec 4.8 compares MERRA-2 and ERA5 on W2, but the lag table carries only S00 (MERRA-2, W1), S02 (ERA5, W2) and S03 (GloFAS v4, W1)
     and no MERRA-2 minus ERA5 difference; panel (f) takes the difference of the S01 and S02 mouth rows, without a band.

Usage
  cd Paper2_RiverMouths
  set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1
  python -B code/99_p2_ijc_fig06_lags.py --synthetic
  python -B code/99_p2_ijc_fig06_lags.py [--root tables]
  Needs numpy, pandas, matplotlib 3.11, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle, p2_figstyle_ijc,
  p2_map_helpers and 88_p2_ijc_fig_checks.py (imported, not edited). p2lib is not imported (its loggers write to the shared logs of
  the running computation).

Rules applied
  No driver 79 to 82 is run; no file of cache/ is read or written; outputs get new names and are never overwritten; the style modules
  and scripts 83 to 88 are imported, not edited; the input guard of p2_figstyle_ijc (which refuses every dependence table before gate
  G2) is replaced here by a guard that admits only the two driver 79 tables, their metas and the travel time source; captions are the
  author's text, the notes file holds facts only. Text: no en or em dashes, no double hyphen dash, British spelling, "Türkiye",
  thousands separators, italic statistical symbols (r, p, n, tau).
"""
import os
import re
import sys
import json
import time
import hashlib
import argparse

sys.dont_write_bytecode = True
_here = os.path.dirname(os.path.abspath(__file__))
if _here not in sys.path:
    sys.path.insert(0, _here)
import p2_mouth_names as MN      # noqa: E402  (v3: shared naming table reader; standard library only, no import side effect)

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

NAME = "fig06_lags_ijc"
NAME_SYN = NAME + "_SYNTHETIC"
SCRIPT = "code/99_p2_ijc_fig06_lags.py"
VERSION_NOTE = ("v4 (26 September 2026, mouth names written '<name> (HYRIV <id>)' in the notes; v3 Durusu outlet: names of "
                "unnamed outlets from tables/IJC/p2_mouth_display_names_v1.csv; v2 of "
                "25 September 2026, review round 1: two rows of four panels, member lag differences, block panels for both "
                "Spearman tests; checked in synthetic mode)")
P2_DIR = os.path.dirname(_here).replace("\\", "/")
BENCH_NAME = "bench_20260911_20260914_170347"
BENCH_P2 = P2_DIR + "/bench/" + BENCH_NAME + "/p2"
BENCH_ATTRS = P2_DIR + "/bench/" + BENCH_NAME + "/input/hydrorivers_tr_bbox_attrs.csv"
LAG_CSV = "p2_dependence_lag_v1.csv"
MOUTH_CSV = "p2_dependence_mouth_v1.csv"
SYN_DIR = P2_DIR + "/figures/IJC/_synthetic_previews"
FORBIDDEN_PREFIXES = ("p2_p2_", "p2_p3_", "realrun_")
ALLOWED_TABLE_RE = re.compile(r"^p2_dependence_(lag|mouth)_v1(_r\d+)?(\.csv|_meta\.json)$")


def _norm(p):
    return os.path.normcase(os.path.abspath(str(p))).replace("\\", "/")


def _inside(p, root):
    a, b = _norm(p), _norm(root).rstrip("/")
    return a == b or a.startswith(b + "/")


def guard_inputs(paths, attrs_ok=()):
    """Admit only the driver 79 lag and mouth tables with their metas and the travel time source (attrs_ok); refuse cache/p2_p2_*,
    cache/p2_p3_*, logs/realrun_* and anything else. Returns the list of paths."""
    out = []
    for p in paths:
        b = os.path.basename(str(p)).lower()
        if b.startswith(FORBIDDEN_PREFIXES) or _inside(p, P2_DIR + "/cache") or "/cache/" in _norm(p):
            raise ValueError("input refused (cache of the P2 or P3 computation, or a running computation's log): %s" % p)
        if not (ALLOWED_TABLE_RE.match(os.path.basename(str(p))) or any(_norm(p) == _norm(a) for a in attrs_ok)):
            raise ValueError("input not admitted by the figure 6 guard: %s" % p)
        out.append(str(p).replace("\\", "/"))
    return out


def refuse(msg):
    """Real mode without its inputs: say why, write nothing, exit code 2."""
    print("99_p2_ijc_fig06_lags: REFUSED (real mode): %s. Nothing was written." % msg, file=sys.stderr, flush=True)
    return 2


def resolve_inputs(args):
    """(root, lag csv, mouth csv) or an int exit code after a refusal. Uses os only (nothing is imported or written)."""
    if args.synthetic:
        if args.root is not None and _norm(args.root) != _norm(BENCH_P2):
            raise SystemExit("--root is read in real mode only; --synthetic reads %s" % BENCH_P2)
        root = BENCH_P2
    else:
        if args.scratch:
            raise SystemExit("--scratch is a development option of the synthetic mode only")
        root = args.root if args.root is not None else "tables"
        if not os.path.isabs(root):
            root = P2_DIR + "/" + root
        root = os.path.abspath(root).replace("\\", "/")
        if _inside(root, P2_DIR + "/bench"):
            return refuse("the root %s lies inside bench/ (use --synthetic for bench tables)" % root)
    if not os.path.isdir(root):
        if args.synthetic:
            raise FileNotFoundError("bench folder missing: %s" % root)
        return refuse("the root folder %s does not exist" % root)
    lag = root + "/" + (args.lag_csv or LAG_CSV)
    mouth = root + "/" + (args.mouth_csv or MOUTH_CSV)
    need = [lag, lag[:-4] + "_meta.json", mouth, mouth[:-4] + "_meta.json"]
    missing = [p for p in need if not os.path.isfile(p)]
    if missing:
        if args.synthetic:
            raise FileNotFoundError("bench tables missing: %s" % missing)
        return refuse("the real input tables are missing: %s (the P2 run of driver 79 writes them at its end)" % ", ".join(
            os.path.basename(p) for p in missing))
    if not args.synthetic and not (args.lag_csv or args.mouth_csv):
        dup = sorted(f for f in os.listdir(root) if re.match(r"^p2_dependence_(lag|mouth)_v1_r\d+\.csv$", f))
        if dup:
            return refuse("more than one copy of the lag or mouth table in %s (%s); name the files with --lag-csv and --mouth-csv" % (
                root, ", ".join(dup)))
    guard_inputs(need)
    for p in (need[1], need[3]):
        with open(p, encoding="utf-8") as f:
            syn = json.load(f).get("synthetic_input")
        if not args.synthetic and syn is not False:
            return refuse("%s says synthetic_input %s; the real mode reads real tables only" % (os.path.basename(p), syn))
        if args.synthetic and syn is not True:
            raise ValueError("%s is not a synthetic bench table (synthetic_input %s)" % (p, syn))
    return root, lag, mouth


# ================================================================================================ everything below runs after the inputs passed
def _imports():
    global C, FS, FI, MH, np, pd, plt, Line2D, Rectangle, FixedLocator, FixedFormatter, NullFormatter, LogLocator
    import p2_config as C_
    import numpy as np_
    import pandas as pd_
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt_
    from matplotlib.lines import Line2D as L2
    from matplotlib.patches import Rectangle as Rc
    from matplotlib.ticker import FixedLocator as FL, FixedFormatter as FF, NullFormatter as NF, LogLocator as LL
    import p2_figstyle as FS_
    import p2_figstyle_ijc as FI_
    import p2_map_helpers as MH_
    C, np, pd, plt, FS, FI, MH = C_, np_, pd_, plt_, FS_, FI_, MH_
    Line2D, Rectangle, FixedLocator, FixedFormatter, NullFormatter, LogLocator = L2, Rc, FL, FF, NF, LL


C = FS = FI = MH = np = pd = plt = None
Line2D = Rectangle = FixedLocator = FixedFormatter = NullFormatter = LogLocator = None

SEAS = ("Black Sea", "Marmara", "Aegean", "Mediterranean")      # table labels (master r2 rule)
MEMBERS = (("MERRA-2", "S00", "merra2", "lc_merra2"), ("ERA5", "S02", "era5", "lc_era5"), ("GloFAS v4", "S03", "glofas", "lc_glofas"))
DRAW_ORDER = ("ERA5", "GloFAS v4", "MERRA-2")                     # MERRA-2 (primary) on top
DODGE = {"ERA5": -1, "MERRA-2": 0, "GloFAS v4": 1}                # side-by-side offsets of the members, in units of DODGE_CM
WINDOW_YEARS = {"W1": ("1981 to 2023", 43), "W2": ("1997 to 2022", 26)}   # water years (runner column doc of window)
LETTERS = (("(a)", "(b)", "(c)", "(d)"), ("(e)", "(f)", "(g)", "(h)"))
GID_WM = "p2_synthetic_watermark"
WM_TEXT = "SYNTHETIC TEST DATA:\nLAYOUT PREVIEW"
WM_COLOUR = "#c4c4c4"
WM_FS = 8.0

# layout in cm (figure 17.0 x HEIGHT_CM)
HEIGHT_CM = 8.0
X0, GAP, GAP_MID = 1.56, 0.20, 0.82                 # first panel; gap between panels; gap before the third column (its y tick labels)
X_RIGHT = 16.74                                     # right edge of the fourth column
PW = (X_RIGHT - X0 - 2 * GAP - GAP_MID) / 4.0       # 3.49
Y_ROW2, PH2 = 1.18, 2.12
GAP_ROW = 0.82                                      # row 1 tick labels and x title
Y_ROW1 = Y_ROW2 + PH2 + GAP_ROW                     # 4.12
PH1 = 6.97 - Y_ROW1                                 # 2.85
XLAB_DY = 0.57                                      # x title centre below its panel
STATS_DY = 0.87                                     # Spearman line centre below panels (g) and (h)
Y_LEG1, Y_LEG2 = 7.62, 7.27
X_LEG_HEAD, X_LEG = 2.25, 2.35
X_YLAB = 0.49
# y axes: lowest labelled tick LOW_CM above the panel bottom; the none strip and its separator below it; the letter band on top
LOW_CM, SEP_CM, STRIP_CM = 0.45, 0.28, 0.12
LETTER_CLEAR_CM = 0.10                              # between the highest drawn value and the bottom of the letter box
LAG_WINDOW = (-3.0, 10.0)
X_PAD_CM = 0.25                                     # between the extreme x value and the panel edge (area panels: dodge + marker)
X_PAD_TT_CM = 0.16                                  # the same for the travel time panel (no dodge)
DODGE_CM = 0.11
TICK_EDGE_CM, TICK_GAP_CM = 0.03, 0.15              # labelled x ticks: inside the panel, and apart from each other
# markers (pt across) and lines
MS = {"MERRA-2": 3.1, "ERA5": 3.0, "GloFAS v4": 3.5, "block": 3.6, "diff_glofas": 3.6, "diff_era5": 3.1}
MEW_FILLED, MEW_OPEN = 0.3, 0.75
LW_BAND = 0.6
COL_BAND = "#666666"
COL_REF = "#555555"
TITLE_FS = (7.5, 7.0)                               # in-panel titles: the first size at which every title fits


def fmt_num(v, nd=2):
    """Number with a Unicode minus (U+2212, not a dash) for negative values, nd decimals."""
    s = ("%." + str(nd) + "f") % abs(float(v))
    return ("\u2212" + s) if float(v) < 0 and float(s) != 0 else s


def fmt_tick(v):
    """Tick label: thousands separators for 1,000 and above, %g below (0.5, 2, 20)."""
    return FS.fmt_thousands(v) if v >= 1000 else ("%g" % v)


def file_sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ reading and checks
LAG_COLS = ("config_id", "member", "window", "mouth_set", "level_var", "row_type", "block", "sea", "lc_block", "log_area_block",
            "travel_time_d_block", "spearman_area", "p_perm_area", "spearman_travel", "p_perm_travel", "n_blocks", "B_perm", "hyriv",
            "lc_merra2", "lc_merra2_lo", "lc_merra2_hi", "lc_era5", "lc_era5_lo", "lc_era5_hi", "lc_glofas", "lc_glofas_lo",
            "lc_glofas_hi", "lc_diff_merra2_glofas", "lc_diff_merra2_glofas_lo", "lc_diff_merra2_glofas_hi", "travel_time_source")
MOUTH_COLS = ("config_id", "member", "window", "mouth_set", "level_var", "hyriv", "river_basin_name", "sea", "block", "upland_km2",
              "glofas_paired", "n_wy", "lc", "lc_unrounded", "lc_lo", "lc_hi", "B_boot", "B_null_secondary", "screened", "rerun",
              "dropped_reason")

NAME_TR = {"Kizilirmak": "Kızılırmak", "Yesilirmak": "Yeşilırmak", "Buyuk Melen": "Büyük Melen", "Buyuk Menderes": "Büyük Menderes",
           "Aksu Antalya": "Aksu (Antalya)", "Goksu": "Göksu", "Koycegiz": "Köyceğiz", "Meric": "Meriç", "Firtina": "Fırtına",
           "Iznik-Karsak": "İznik-Karsak", "Kucuk Menderes": "Küçük Menderes", "Bakircay": "Bakırçay", "Saricay": "Sarıçay",
           "Bogacay": "Boğaçay", "Koprucay": "Köprüçay", "Harsit": "Harşit", "Iyidere": "İyidere", "Degirmendere": "Değirmendere",
           "Bartin": "Bartın", "Gonen": "Gönen", "Coruh": "Çoruh", "Esen": "Eşen"}
NAME_UNNAMED = MN.labels()      # v3: shared naming table (Durusu outlet 20583903, Saros outlet 20600865, İzmit Bay head outlet)


def name_tr(river, hyriv):
    if isinstance(river, str) and river.strip():
        return NAME_TR.get(river, river)
    return NAME_UNNAMED.get(int(hyriv), "unnamed")


def empty_str(v):
    return v is None or (isinstance(v, float) and np.isnan(v)) or str(v).strip() in ("", "nan", "NaN", "None")


def travel_time_days(hyriv, path):
    """DIST_UP_KM / 86.4 d per mouth from the HydroRIVERS attributes: the formula of p2lib.runner.travel_time_days (not imported,
    because p2lib writes to the shared logs of the running computation); checked against travel_time_d_block of the lag table."""
    import csv
    want = {int(h) for h in np.asarray(hyriv).tolist()}
    got = {}
    with open(path, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            try:
                h = int(float(r["HYRIV_ID"]))
            except (KeyError, ValueError):
                continue
            if h in want:
                v = r.get("DIST_UP_KM")
                try:
                    got[h] = (float(v) if v not in (None, "") else np.nan) / 86.4
                except (TypeError, ValueError):
                    got[h] = np.nan
    return np.array([got.get(int(h), np.nan) for h in np.asarray(hyriv).tolist()])


def close(a, b, tol=1e-6):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return bool(np.all((np.isnan(a) & np.isnan(b)) | (np.abs(a - b) <= tol * np.maximum(1.0, np.abs(b)))))


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 4:
        return np.nan, int(ok.sum())
    rx = pd.Series(x[ok]).rank(method="average").to_numpy()
    ry = pd.Series(y[ok]).rank(method="average").to_numpy()
    return float(np.corrcoef(rx, ry)[0, 1]), int(ok.sum())


def load(root, lag_csv, mouth_csv, synthetic, log):
    """Read and check the two driver 79 tables; returns dict(M mouths, B blocks, S summary, controls, runs, facts, inputs)."""
    lag = pd.read_csv(lag_csv, low_memory=False)
    mouth = pd.read_csv(mouth_csv, low_memory=False)
    with open(lag_csv[:-4] + "_meta.json", encoding="utf-8") as f:
        lag_meta = json.load(f)
    with open(mouth_csv[:-4] + "_meta.json", encoding="utf-8") as f:
        mouth_meta = json.load(f)
    miss = [c for c in LAG_COLS if c not in lag.columns] + [c for c in MOUTH_COLS if c not in mouth.columns]
    if miss:
        raise KeyError("columns missing from the driver 79 tables: %s" % miss)
    log("read %s (%s rows, %d columns) and %s (%s rows, %d columns); metas: synthetic_input %s and %s; driver %s" % (
        lag_csv, FI.fmt_thousands(len(lag)), lag.shape[1], mouth_csv, FI.fmt_thousands(len(mouth)), mouth.shape[1],
        lag_meta.get("synthetic_input"), mouth_meta.get("synthetic_input"), lag_meta.get("version", "?")))
    pre = lag[["config_id", "member", "window", "level_var"]].drop_duplicates()
    assert len(pre) == 1 and tuple(pre.iloc[0]) == ("S00", "merra2", "W1", "S"), "lag table prefix %s" % pre.to_dict("records")
    lm = lag[lag.row_type == "member"].copy()
    lb = lag[lag.row_type == "block"].copy()
    ls = lag[lag.row_type == "summary"]
    assert len(ls) == 1, "lag table: %d summary rows" % len(ls)
    ls = ls.iloc[0]
    lm["hyriv"] = lm["hyriv"].astype(np.int64)
    assert lm.hyriv.is_unique, "lag table: duplicate member rows"

    def run_rows(cid):
        g = mouth[(mouth.config_id == cid) & mouth.dropped_reason.map(empty_str)].copy()
        if len(g) and "screened" in g and "rerun" in g:
            g = g[(g.screened.fillna(0).astype(int) == 0) & (g.rerun.fillna(0).astype(int) == 0)]
        g["hyriv"] = g["hyriv"].astype(np.int64)
        assert g.hyriv.is_unique, "mouth table: more than one %s row per mouth" % cid
        return g.set_index("hyriv")

    dropped_s00 = int(((mouth.config_id == "S00") & ~mouth.dropped_reason.map(empty_str)).sum())
    runs = {cid: run_rows(cid) for cid in ("S00", "S01", "S02", "S03", "S04")}
    m0 = runs["S00"]
    assert len(m0), "no S00 rows in the mouth table"
    assert (m0.member == "merra2").all() and (m0.window == "W1").all() and (m0.level_var == "S").all()
    assert set(lm.hyriv) == set(m0.index), "lag member rows and S00 mouth rows name different mouths"
    for cid, (mem, win) in {"S01": ("merra2", "W2"), "S02": ("era5", "W2"), "S03": ("glofas", "W1"), "S04": ("glofas", "W2")}.items():
        g = runs[cid]
        if len(g):
            assert (g.member == mem).all() and (g.window == win).all(), cid
            yrs = WINDOW_YEARS[win][1]
            assert (g.n_wy == yrs).all(), "%s: n_wy %s, expected %d" % (cid, sorted(set(g.n_wy)), yrs)
    assert (m0.n_wy == WINDOW_YEARS["W1"][1]).all(), "S00: n_wy %s" % sorted(set(m0.n_wy))
    for cid in ("S01", "S02", "S03"):
        assert len(runs[cid]), "the %s run is missing from the mouth table" % cid
    lag_member_cols = ["sea", "lc_merra2", "lc_merra2_lo", "lc_merra2_hi", "lc_era5", "lc_era5_lo", "lc_era5_hi", "lc_glofas", "lc_glofas_lo",
                       "lc_glofas_hi", "lc_diff_merra2_glofas", "lc_diff_merra2_glofas_lo", "lc_diff_merra2_glofas_hi"]
    M = lm.set_index("hyriv")[lag_member_cols].join(m0[["river_basin_name", "sea", "block", "upland_km2", "glofas_paired", "n_wy",
                                                        "lc_unrounded", "lc_lo", "lc_hi", "B_boot", "B_null_secondary"]], rsuffix="_m")
    assert (M["sea"] == M["sea_m"]).all(), "sea labels differ between the lag and mouth tables"
    M = M.drop(columns=["sea_m"])
    bad = sorted(set(M.sea) - set(SEAS))
    assert not bad, "unknown sea labels %s" % bad
    # lag table l_c equals the mouth table lc_unrounded of S00, S02, S03; the lag table difference equals lc_merra2 minus lc_glofas
    checks = {}
    for label, cid, key, col in MEMBERS:
        ref = runs[cid]["lc_unrounded"].reindex(M.index)
        ok = close(M[col], ref)
        checks["%s_equals_%s_lc_unrounded" % (col, cid)] = ok
        assert ok, "%s of the lag table differs from lc_unrounded of %s" % (col, cid)
    checks["lc_diff_merra2_glofas_equals_difference"] = close(M.lc_diff_merra2_glofas, M.lc_merra2 - M.lc_glofas, 1e-9)
    assert checks["lc_diff_merra2_glofas_equals_difference"], "lc_diff_merra2_glofas differs from lc_merra2 minus lc_glofas"
    paired = set(runs["S03"].index)
    assert paired <= set(M.index), "S03 mouths outside the S00 set"
    M["paired"] = [h in paired for h in M.index]
    assert np.isnan(M.loc[~M.paired, "lc_glofas"].astype(float)).all(), "lc_glofas at an unpaired mouth"
    M["era5_run"] = [h in runs["S02"].index for h in M.index]
    # panel (f): MERRA-2 minus ERA5 on the common window W2 (S01 minus S02, mouth table)
    M["lc_s01"] = runs["S01"]["lc_unrounded"].reindex(M.index).astype(float)
    M["lc_s02"] = runs["S02"]["lc_unrounded"].reindex(M.index).astype(float)
    M["w2_pair"] = [(h in runs["S01"].index) and (h in runs["S02"].index) for h in M.index]
    M["diff_era5_w2"] = M.lc_s01 - M.lc_s02
    # MERRA-2 bands: mouth table (all B_boot replicates, drawn) and lag table (first B_secondary replicates, kept)
    B_boot = sorted(set(m0.B_boot.dropna().astype(int)))
    band_same = close(M.lc_lo, M.lc_merra2_lo) and close(M.lc_hi, M.lc_merra2_hi)
    log("MERRA-2 bands: mouth table B_boot %s; lag table band %s the mouth table band" % (B_boot, "equals" if band_same else "differs from"))
    # travel time per mouth (formula of runner.travel_time_days), from the source the lag table names
    src = str(ls["travel_time_source"]).replace("\\", "/")
    expected = BENCH_ATTRS if synthetic else C.P1_HYRIV_ATTRS
    if not os.path.isfile(src):
        log("travel_time_source %s not found; using %s (runner.input_paths rule)" % (src, expected))
        src = expected
    if _norm(src) != _norm(expected):
        log("NOTE: travel_time_source %s differs from the expected %s" % (src, expected))
    guard_inputs([src], attrs_ok=[src])
    M["travel_time_d"] = travel_time_days(M.index.values, src)
    M["name_tr"] = [name_tr(r, h) for r, h in zip(M.river_basin_name, M.index)]
    rho_area_tt, n_area_tt = spearman(np.log(M.upland_km2.astype(float)), M.travel_time_d)
    # block means recomputed from the mouths
    lb["block"] = lb["block"].astype(int)
    re_lc, re_la, re_tt, n_m, sea_b = [], [], [], [], []
    for bl in lb.block:
        mk = (M.block.astype(int) == bl).values
        assert mk.any(), "block %d has no mouth" % bl
        v = M.lc_merra2.values[mk].astype(float)
        re_lc.append(np.nanmean(v) if np.isfinite(v).any() else np.nan)
        re_la.append(float(np.mean(np.log(M.upland_km2.values[mk].astype(float)))))
        t = M.travel_time_d.values[mk].astype(float)
        re_tt.append(np.nanmean(t) if np.isfinite(t).any() else np.nan)
        n_m.append(int(mk.sum()))
        sea_b.append(sorted(set(M.sea.values[mk])))
    for (col, re_) in (("lc_block", re_lc), ("log_area_block", re_la), ("travel_time_d_block", re_tt)):
        ok = close(lb[col], re_)
        checks["%s_recomputed" % col] = ok
        assert ok, "%s of the lag table is not reproduced from the mouths" % col
    assert all(len(s) == 1 and s[0] == sb for s, sb in zip(sea_b, lb.sea)), "block sea labels"
    lb["n_mouths"] = n_m
    lb["area_gm_km2"] = np.exp(lb.log_area_block.astype(float))
    rs_a, n_a = spearman(lb.lc_block, lb.log_area_block)
    rs_t, n_t = spearman(lb.lc_block, lb.travel_time_d_block)
    checks["spearman_area_recomputed"] = close([rs_a], [ls.spearman_area], 1e-9)
    checks["spearman_travel_recomputed"] = close([rs_t], [ls.spearman_travel], 1e-9)
    assert checks["spearman_area_recomputed"] and checks["spearman_travel_recomputed"], (rs_a, ls.spearman_area, rs_t, ls.spearman_travel)
    checks["n_blocks_equals_area_test_n"] = int(ls.n_blocks) == n_a
    assert checks["n_blocks_equals_area_test_n"], (int(ls.n_blocks), n_a)
    log("checks passed: %s; n %d (area test), %d (travel time test), %d block rows; Spearman of log area and travel time over the "
        "mouths %s (n %d)" % (", ".join(k for k, v in checks.items() if v), n_a, n_t, len(lb), fmt_num(rho_area_tt, 3), n_area_tt))
    controls = {cid: runs[cid] for cid in ("S04",)}
    facts = dict(checks=checks, dropped_s00_rows=dropped_s00, B_boot=B_boot, B_secondary=sorted(set(m0.B_null_secondary.dropna().astype(int))),
                 band_lag_equals_mouth=band_same, travel_time_source=src, n_area_test=n_a, n_travel_test=n_t, n_block_rows=int(len(lb)),
                 spearman_log_area_travel_time_mouths=rho_area_tt, n_mouths_area_travel_time=n_area_tt,
                 lag_meta_version=lag_meta.get("version"), mouth_meta_version=mouth_meta.get("version"),
                 lag_meta_created=lag_meta.get("created"), synthetic_input=lag_meta.get("synthetic_input"),
                 runs={cid: dict(n=int(len(g)), window=(str(g.window.iloc[0]) if len(g) else None)) for cid, g in runs.items()})
    inputs = {"lag_table": lag_csv, "lag_meta": lag_csv[:-4] + "_meta.json", "mouth_table": mouth_csv,
              "mouth_meta": mouth_csv[:-4] + "_meta.json", "travel_time_source": src}
    return dict(M=M, B=lb, S=ls, controls=controls, runs=runs, facts=facts, inputs=inputs, n_t=n_t)


# ------------------------------------------------------------------------------------------------ axes geometry
def x_limits(vals, pad_cm, pw_cm=None):
    """Log x limits with pad_cm between the smallest (largest) value and the left (right) panel edge."""
    pw_cm = PW if pw_cm is None else pw_cm
    v = np.asarray(vals, float)
    v = v[np.isfinite(v) & (v > 0)]
    lo, hi = np.log10(v.min()), np.log10(v.max())
    span = max(hi - lo, 0.3)
    mid = 0.5 * (lo + hi)
    lo, hi = mid - 0.5 * span, mid + 0.5 * span
    f = pad_cm / pw_cm
    R = span / (1.0 - 2.0 * f)
    return 10.0 ** (lo - f * R), 10.0 ** (hi + f * R)


def dodge_factor(xlim, pw_cm=None):
    """Multiplicative x factor of one DODGE_CM step on a log axis with limits xlim and width pw_cm."""
    pw_cm = PW if pw_cm is None else pw_cm
    dec = np.log10(xlim[1]) - np.log10(xlim[0])
    return 10.0 ** (DODGE_CM * dec / pw_cm)


def lag_diff_range(M):
    """Symmetric y range of panels (e) and (f): D (days, a multiple of the tick step) covering every drawn difference and band."""
    v = []
    pe = M[M.paired]
    ok = np.isfinite(pe.lc_diff_merra2_glofas.astype(float))
    v += list(pe.lc_diff_merra2_glofas[ok]) + list(pe.lc_diff_merra2_glofas_lo[ok]) + list(pe.lc_diff_merra2_glofas_hi[ok])
    v += list(M.diff_era5_w2[M.w2_pair])
    v = np.abs(np.asarray(v, float))
    m = float(np.nanmax(v)) if np.isfinite(v).any() else 1.0
    step = 3.0 if m <= 6.0 else 6.0
    D = max(step, step * np.ceil(m / step - 1e-9))
    return D, step


def lag_range(M):
    """y range of row 1 (shared by the four sea panels): multiples of 3 d covering every drawn l_c and MERRA-2 band end, within the lag
    window (lower end 0 or -3, upper end at least 3 and at most +10 d)."""
    v = list(M.lc_merra2) + list(M.lc_era5[M.era5_run]) + list(M.lc_glofas[M.paired])
    ok = np.isfinite(M.lc_merra2.astype(float))
    v += list(M.lc_lo[ok]) + list(M.lc_hi[ok])
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if not v.size:
        return LAG_WINDOW
    lo = max(LAG_WINDOW[0], min(0.0, 3.0 * np.floor(v.min() / 3.0 + 1e-9)))
    hi = min(LAG_WINDOW[1], max(3.0, 3.0 * np.ceil(v.max() / 3.0 - 1e-9)))
    return lo, hi


def block_range(B):
    """y range of panels (g) and (h): multiples of 3 d covering every defined block mean, at least -3 to +3."""
    v = B.lc_block.to_numpy(float)
    v = v[np.isfinite(v)]
    lo = min(-3.0, 3.0 * np.floor(v.min() / 3.0)) if v.size else -3.0
    hi = max(3.0, 3.0 * np.ceil(v.max() / 3.0)) if v.size else 3.0
    return lo, hi


# ------------------------------------------------------------------------------------------------ values table
def build_values(D, lims):
    M, B, S = D["M"], D["B"], D["S"]
    xa = lims["area"]
    fac = dodge_factor(xa)
    rows = []
    for label, cid, key, col in MEMBERS:
        for h, m in M.iterrows():
            if label == "GloFAS v4" and not m.paired:
                continue
            if label == "ERA5" and not m.era5_run:
                continue
            j = SEAS.index(m.sea)
            lc = float(m[col])
            x = float(m.upland_km2)
            if label == "MERRA-2":
                lo, hi, bsrc = float(m.lc_lo), float(m.lc_hi), "mouth table lc_lo, lc_hi (all B_boot replicates)"
                lo2, hi2 = float(m.lc_merra2_lo), float(m.lc_merra2_hi)
            else:
                lo, hi, bsrc = float(m[col + "_lo"]), float(m[col + "_hi"]), "lag table (first B_secondary replicates)"
                lo2 = hi2 = np.nan
            drawn = "marker" if np.isfinite(lc) else "marker in the none strip (l_c undefined)"
            band_drawn = int(label == "MERRA-2" and np.isfinite(lc) and np.isfinite(lo) and np.isfinite(hi))
            rows.append(dict(panel=LETTERS[0][j][1], quantity="lc_unrounded", config_id=cid, member=key,
                             window=D["runs"][cid].window.iloc[0], sea_r2=m.sea, hyriv=int(h),
                             river=m.river_basin_name if isinstance(m.river_basin_name, str) else "", name_tr=m.name_tr,
                             block=int(m.block), x_quantity="upland_km2", x_value=x, x_drawn=x * fac ** DODGE[label], x_unit="km2",
                             value=lc, y_drawn=(lc if np.isfinite(lc) else D["strip"][0]), lo=lo, hi=hi, band_source=bsrc,
                             band_drawn=band_drawn, lo_lag_table=lo2, hi_lag_table=hi2, unit="d",
                             n=int(WINDOW_YEARS[D["runs"][cid].window.iloc[0]][1]), drawn=drawn))
    for h, m in M.iterrows():
        river = m.river_basin_name if isinstance(m.river_basin_name, str) else ""
        if m.paired:
            v, lo, hi = float(m.lc_diff_merra2_glofas), float(m.lc_diff_merra2_glofas_lo), float(m.lc_diff_merra2_glofas_hi)
            ok = np.isfinite(v)
            rows.append(dict(panel="e", quantity="lc_diff_merra2_glofas", config_id="S00 minus S03", member="merra2 minus glofas",
                             window="W1", sea_r2=m.sea, hyriv=int(h), river=river, name_tr=m.name_tr, block=int(m.block),
                             x_quantity="upland_km2", x_value=float(m.upland_km2), x_drawn=float(m.upland_km2), x_unit="km2", value=v,
                             y_drawn=(v if ok else D["strip"][1]), lo=lo, hi=hi,
                             band_source="lag table (paired replicate differences, first B_secondary)",
                             band_drawn=int(ok and np.isfinite(lo) and np.isfinite(hi)), unit="d", n=int(WINDOW_YEARS["W1"][1]),
                             drawn="triangle, sea colour" if ok else "triangle in the none strip (l_c undefined in one member)"))
        if m.w2_pair:
            v = float(m.diff_era5_w2)
            ok = np.isfinite(v)
            rows.append(dict(panel="f", quantity="lc_unrounded S01 minus S02", config_id="S01 minus S02", member="merra2 minus era5",
                             window="W2", sea_r2=m.sea, hyriv=int(h), river=river, name_tr=m.name_tr, block=int(m.block),
                             x_quantity="upland_km2", x_value=float(m.upland_km2), x_drawn=float(m.upland_km2), x_unit="km2", value=v,
                             y_drawn=(v if ok else D["strip"][1]), band_source="none (no paired replicates in the tables)",
                             band_drawn=0, unit="d", n=int(WINDOW_YEARS["W2"][1]),
                             drawn="square, sea colour" if ok else "square in the none strip (l_c undefined in one member)"))
            for cid, colm, mem in (("S01", "lc_s01", "merra2"), ("S02", "lc_s02", "era5")):
                rows.append(dict(panel="f_component", quantity="lc_unrounded", config_id=cid, member=mem, window="W2", sea_r2=m.sea,
                                 hyriv=int(h), river=river, name_tr=m.name_tr, block=int(m.block), value=float(m[colm]), unit="d",
                                 n=int(WINDOW_YEARS["W2"][1]), drawn="recorded (term of the panel f difference)"))
    for r, (xq, xb, xname) in enumerate((("area", "area_gm_km2", "exp(log_area_block)"), ("tt", "travel_time_d_block", "travel_time_d_block"))):
        letter = "g" if r == 0 else "h"
        for _, b in B.iterrows():
            lcb = float(b.lc_block)
            rows.append(dict(panel=letter, quantity="lc_block", config_id="S00", member="merra2", window="W1", sea_r2=b.sea,
                             block=int(b.block), x_quantity=xname, x_value=float(b[xb]), x_drawn=float(b[xb]),
                             x_unit="km2" if r == 0 else "days", value=lcb, y_drawn=(lcb if np.isfinite(lcb) else D["strip"][2]),
                             unit="d", n=int(b.n_mouths), log_area_block=float(b.log_area_block),
                             drawn="diamond, sea colour" if np.isfinite(lcb) else "diamond in the none strip (block mean undefined)"))
        key_r, key_p = ("spearman_area", "p_perm_area") if r == 0 else ("spearman_travel", "p_perm_travel")
        n_ = int(S.n_blocks) if r == 0 else int(D["n_t"])
        for q in (key_r, key_p):
            rows.append(dict(panel=letter, quantity=q, config_id="S00", member="merra2", window="W1", value=float(S[q]), unit="1",
                             n=n_, drawn="text below the panel (n in the panel title)"))
    for k_, (lo, hi) in lims.items():
        rows.append(dict(panel="not_drawn", quantity="x_limits_" + k_, lo=lo, hi=hi,
                         drawn="x limits of panels a to g" if k_ == "area" else "x limits of panel h"))
    rows.append(dict(panel="not_drawn", quantity="n_blocks", value=float(S.n_blocks), unit="blocks", n=int(S.n_blocks),
                     drawn="recorded (summary row: blocks with a defined block mean, area test)"))
    rows.append(dict(panel="not_drawn", quantity="B_perm", value=float(S.B_perm), unit="permutations", drawn="recorded"))
    for h, m in M.iterrows():
        rows.append(dict(panel="not_drawn", quantity="travel_time_d", config_id="S00", sea_r2=m.sea, hyriv=int(h),
                         river=m.river_basin_name if isinstance(m.river_basin_name, str) else "", name_tr=m.name_tr, block=int(m.block),
                         value=float(m.travel_time_d), unit="d", x_quantity="upland_km2", x_value=float(m.upland_km2), x_unit="km2",
                         drawn="recorded (per-mouth travel time; enters panel h through the block means)"))
    for cid, g in D["controls"].items():
        for h, c in g.iterrows():
            rows.append(dict(panel="control_not_drawn", quantity="lc_unrounded", config_id=cid, member=str(c.member), window=str(c.window),
                             sea_r2=str(c.sea), hyriv=int(h), river=c.river_basin_name if isinstance(c.river_basin_name, str) else "",
                             name_tr=name_tr(c.river_basin_name, h), block=int(c.block), value=float(c.lc_unrounded), lo=float(c.lc_lo),
                             hi=float(c.lc_hi), band_source="mouth table lc_lo, lc_hi (all B_boot replicates of the run)", unit="d",
                             n=int(c.n_wy), drawn="recorded"))
    df = pd.DataFrame(rows)
    cols = ["panel", "quantity", "config_id", "member", "window", "sea_r2", "hyriv", "river", "name_tr", "block", "x_quantity", "x_value",
            "x_drawn", "x_unit", "value", "y_drawn", "lo", "hi", "band_source", "band_drawn", "lo_lag_table", "hi_lag_table",
            "log_area_block", "unit", "n", "drawn"]
    for c_ in cols:
        if c_ not in df:
            df[c_] = np.nan
    df = df[cols]
    for c_ in ("hyriv", "block", "band_drawn", "n"):
        df[c_] = df[c_].astype("Int64")
    return df


DEFINITIONS = {
    "lc_unrounded": "centroid lag l_c (days) = sum_l l tau_l+ / sum_l tau_l+ over the lags l of the window [-3, +10] d with positive "
                    "adjusted Kendall tau on 3-day block maxima (spec 4.2 item 1; p2lib.events.centroid_lag); lag l = day of Q minus day "
                    "of H, so l_c > 0 when the discharge peak follows the water-level peak; empty where no adjusted tau is positive "
                    "(drawn in the none strip); rows of panels a to d per mouth and member: MERRA-2 (S00, W1), ERA5 (S02, W2), GloFAS v4 "
                    "(S03, W1, set-A mouths paired with a GloFAS reach)",
    "x_value, x_drawn": "x_value: upland area of the mouth (km2; mouth table, S00 rows), for block rows exp(log_area_block) (geometric "
                        "mean upland area, km2) or travel_time_d_block (mean travel time, days); x_drawn: the x of the marker, which in "
                        "panels a to d is offset side by side by one DODGE_CM step (ERA5 left, MERRA-2 at the true area, GloFAS v4 right)",
    "lo, hi": "90 % percentile interval of the water-year bootstrap: MERRA-2 rows of panels a to d lc_lo and lc_hi of the mouth table "
              "(all B_boot replicates; drawn where band_drawn = 1); ERA5 and GloFAS rows the lag table bands (first B_secondary "
              "replicates; not drawn); panel e the band of the paired replicate differences (lag table, first B_secondary replicates; "
              "drawn); lo_lag_table and hi_lag_table: the lag table band of MERRA-2 (not drawn)",
    "lc_diff_merra2_glofas": "member lag difference MERRA-2 minus GloFAS v4 on W1 (lc_merra2 minus lc_glofas, lag table; spec 3.6) per "
                             "paired mouth; panel e",
    "lc_unrounded S01 minus S02": "member lag difference MERRA-2 minus ERA5 on the common window W2: lc_unrounded of the S01 row minus "
                                  "lc_unrounded of the S02 row of the mouth table (computed here; no band); panel f; the two terms are "
                                  "the f_component rows",
    "lc_block": "block mean of the MERRA-2 l_c (nanmean over the mouths of the block; lag table row_type block); diamond filled with the "
                "sea colour in panels g (against exp(log_area_block)) and h (against travel_time_d_block); empty when no mouth of the "
                "block has a defined l_c (drawn in the none strip)",
    "spearman_area, spearman_travel": "Spearman correlation of lc_block with log_area_block and with travel_time_d_block over the blocks "
                                      "with finite values (p2lib.inference.spearman_block_permutation); text below panels g and h; n = "
                                      "blocks used (area test: n_blocks of the summary row; travel time test: recounted here)",
    "p_perm_area, p_perm_travel": "two-sided block-permutation p = [1 + #{b: |r_b| >= |r_obs|}] / (B_perm + 1)",
    "travel_time_d": "DIST_UP_KM / 86.4 (days; HydroRIVERS attributes named in travel_time_source of the lag table; formula of "
                     "p2lib.runner.travel_time_days: 1 m s-1 along the longest upstream path, the spec 4.2 definition)",
    "control_not_drawn": "lc_unrounded of S04 (GloFAS v4, W2) from the mouth table; not drawn",
    "panel": "a to h: drawn in that panel; f_component: a term of the panel f difference; not_drawn and control_not_drawn: recorded only",
    "n": "water years of the configuration (mouth rows), mouths of the block (block rows), blocks used (Spearman rows)",
}


# ------------------------------------------------------------------------------------------------ drawing
def cm_to_fig(fig, x_cm, y_cm):
    W, H = fig.get_size_inches() * 2.54
    return x_cm / W, y_cm / H


def panel_x0(j):
    return X0 + j * (PW + GAP) + (GAP_MID - GAP if j >= 2 else 0.0)


_WCACHE = {}


def text_width_cm(fig, s, fs):
    """Rendered width of a text in cm (cached)."""
    key = (s, float(fs))
    if key not in _WCACHE:
        fig.canvas.draw()
        t = fig.text(0.0, 0.0, s, fontsize=fs)
        _WCACHE[key] = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi * 2.54
        t.remove()
    return _WCACHE[key]


def choose_ticks(fig, kind, xlim, pw_cm=None):
    """Labelled x ticks: candidates in priority order, each kept when its label lies TICK_EDGE_CM inside the panel and TICK_GAP_CM
    clear of the labels already kept. Area: powers of ten (then 2 and 5 times powers of ten when fewer than two fit); travel time:
    1, 10, 0.1, 100, then 2, 5, 20, 0.2, 0.5, 50."""
    pw_cm = PW if pw_cm is None else pw_cm
    l0, l1 = np.log10(xlim[0]), np.log10(xlim[1])

    def pos(v):
        return (np.log10(v) - l0) / (l1 - l0) * pw_cm

    if kind == "area":
        groups = [[10.0 ** k for k in range(1, 8)], [f * 10.0 ** k for k in range(1, 7) for f in (2.0, 5.0)]]
    else:
        groups = [[1.0, 10.0, 0.1, 100.0, 2.0, 5.0, 20.0, 0.2, 0.5, 50.0, 0.05]]
    kept = []
    for gi, cand in enumerate(groups):
        if gi > 0 and len(kept) >= 2:
            break
        for v in cand:
            if not (xlim[0] <= v <= xlim[1]):
                continue
            w = text_width_cm(fig, fmt_tick(v), FI.FS_BASE)
            p = pos(v)
            if p - w / 2 < TICK_EDGE_CM or p + w / 2 > pw_cm - TICK_EDGE_CM:
                continue
            if any(abs(p - pk) < (w + wk) / 2 + TICK_GAP_CM for _, pk, wk in kept):
                continue
            kept.append((v, p, w))
    vals = sorted(v for v, _, _ in kept)
    assert len(vals) >= 2, "fewer than two labelled x ticks (%s, limits %s)" % (kind, xlim)
    return vals


def add_watermark(ax, yfrac):
    """Large light diagonal watermark of the synthetic mode, centred on the data band of the panel, below the data markers."""
    fig = ax.figure
    bb = ax.get_position()
    W, H = fig.get_size_inches()
    ang = float(np.degrees(np.arctan2(bb.height * H * 0.75, bb.width * W)))
    return ax.text(0.5, yfrac, WM_TEXT, transform=ax.transAxes, ha="center", va="center", rotation=ang, rotation_mode="anchor",
                   fontsize=WM_FS, fontweight="bold", color=WM_COLOUR, zorder=1.5, clip_on=True, gid=GID_WM, linespacing=1.15)


def fit_y(ax, letter, lo, hi):
    """y limits that put the lowest labelled tick lo LOW_CM above the panel bottom and the highest drawn value hi
    LETTER_CLEAR_CM below the bottom of the panel letter box (the letter band never holds data); returns (ylim, strip y, separator y,
    data band as axes fractions)."""
    fig = ax.figure
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    bb = letter.get_bbox_patch().get_window_extent(ren)
    ab = ax.get_window_extent(ren)
    px_cm = fig.dpi / 2.54
    f_hi = (bb.y0 - ab.y0 - LETTER_CLEAR_CM * px_cm) / ab.height
    f_lo = LOW_CM * px_cm / ab.height
    k = (hi - lo) / (f_hi - f_lo)                       # data units per axes height
    yb = lo - f_lo * k
    ylim = (yb, yb + k)
    strip = yb + STRIP_CM * px_cm / ab.height * k
    sep = yb + SEP_CM * px_cm / ab.height * k
    return ylim, strip, sep, (f_lo, f_hi)


def style_axes(ax, kind, xlim, ylim, yticks, strip, sep, label_y):
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ticks = choose_ticks(ax.figure, kind, xlim)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FixedFormatter([fmt_tick(t) for t in ticks]))
    ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=tuple(range(1, 10))))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_yticks(list(yticks) + [strip])
    ax.set_yticklabels([fmt_num(t, 0) for t in yticks] + ["none"])
    ax.tick_params(axis="y", which="both", labelleft=label_y, length=2.0, pad=1.5, labelsize=FI.FS_BASE)
    ax.tick_params(axis="x", which="major", length=2.0, pad=1.5, labelsize=FI.FS_BASE)
    ax.tick_params(axis="x", which="minor", length=1.2, width=0.5)
    for yv in yticks:
        if yv == 0:
            continue
        g = ax.axhline(yv, color=FI.NEUTRALS["grid"], linewidth=0.4, zorder=0.6)
        g.set_gid(MH.GID_BASEMAP)
    z = ax.axhline(0.0, color=COL_REF, linewidth=0.6, linestyle=(0, (1.0, 1.4)), zorder=0.8)
    z.set_gid(MH.GID_BASEMAP)
    s = ax.axhline(sep, color=FI.NEUTRALS["coast"], linewidth=0.5, zorder=0.8)
    s.set_gid(MH.GID_BASEMAP)
    FI.box_panel(ax)
    return ticks


def draw_members(ax, sub, xlim, strip):
    """One sea panel: ERA5 open squares, GloFAS v4 open triangles, MERRA-2 band and filled circles (on top); members side by side."""
    counts = {}
    fac = dodge_factor(xlim)
    for label in DRAW_ORDER:
        col = [m for m in MEMBERS if m[0] == label][0][3]
        if label == "GloFAS v4":
            g = sub[sub.paired]
        elif label == "ERA5":
            g = sub[sub.era5_run]
        else:
            g = sub
        x = g.upland_km2.to_numpy(float) * fac ** DODGE[label]
        y = g[col].to_numpy(float)
        okx = np.isfinite(x)
        yd = np.where(np.isfinite(y), y, strip)
        colour = FI.MEMBER_COLOURS[label]
        bk = np.zeros(len(g), bool)
        if label == "MERRA-2":
            lo, hi = g.lc_lo.to_numpy(float), g.lc_hi.to_numpy(float)
            bk = okx & np.isfinite(y) & np.isfinite(lo) & np.isfinite(hi)
            if bk.any():
                ax.vlines(x[bk], lo[bk], hi[bk], colors=COL_BAND, linewidth=LW_BAND, zorder=2.9, capstyle="butt")
            ax.scatter(x[okx], yd[okx], s=MS[label] ** 2, marker=FI.MEMBER_MARKERS[label], facecolors=colour, edgecolors="black",
                       linewidths=MEW_FILLED, zorder=3.4)
        else:
            ax.scatter(x[okx], yd[okx], s=MS[label] ** 2, marker=FI.MEMBER_MARKERS[label], facecolors="none", edgecolors=colour,
                       linewidths=MEW_OPEN, zorder=3.1 if label == "ERA5" else 3.2)
        counts[label] = dict(drawn=int(okx.sum()), none_strip=int((okx & ~np.isfinite(y)).sum()), band=int(bk.sum()))
    return counts


def draw_diffs(ax, M, which, strip):
    """Panel (e) (MERRA-2 minus GloFAS v4, W1, band) or (f) (MERRA-2 minus ERA5, W2): markers filled with the sea colour."""
    if which == "e":
        g = M[M.paired]
        y = g.lc_diff_merra2_glofas.to_numpy(float)
        lo, hi = g.lc_diff_merra2_glofas_lo.to_numpy(float), g.lc_diff_merra2_glofas_hi.to_numpy(float)
        marker, ms = FI.MEMBER_MARKERS["GloFAS v4"], MS["diff_glofas"]
    else:
        g = M[M.w2_pair]
        y = g.diff_era5_w2.to_numpy(float)
        lo = hi = np.full(len(g), np.nan)
        marker, ms = FI.MEMBER_MARKERS["ERA5"], MS["diff_era5"]
    x = g.upland_km2.to_numpy(float)
    ok = np.isfinite(y)
    bk = ok & np.isfinite(lo) & np.isfinite(hi)
    if bk.any():
        ax.vlines(x[bk], lo[bk], hi[bk], colors=COL_BAND, linewidth=LW_BAND, zorder=2.9, capstyle="butt")
    yd = np.where(ok, y, strip)
    ax.scatter(x, yd, s=ms ** 2, marker=marker, facecolors=[FI.sea_colour(s) for s in g.sea], edgecolors="black",
               linewidths=MEW_FILLED, zorder=3.2)
    return dict(drawn=int(len(g)), none_strip=int((~ok).sum()), band=int(bk.sum()), negative=int((y[ok] < 0).sum()),
                positive=int((y[ok] > 0).sum()))


def draw_blocks(ax, B, xcol, strip):
    xb = B[xcol].to_numpy(float)
    yb = B.lc_block.to_numpy(float)
    ok = np.isfinite(xb)
    ydb = np.where(np.isfinite(yb), yb, strip)
    cols = [FI.sea_colour(s) for s in B.sea]
    ax.scatter(xb[ok], ydb[ok], s=MS["block"] ** 2, marker="D", facecolors=[c for c, o in zip(cols, ok) if o], edgecolors="black",
               linewidths=MEW_FILLED, zorder=3.2)
    return dict(drawn=int(ok.sum()), none_strip=int((ok & ~np.isfinite(yb)).sum()), no_x=int((~ok).sum()))


def letter_hits(ax, letter, extra=()):
    """Data artists under the letter box or a panel title (watermark hidden for the test)."""
    wm = [a for a in ax.texts if a.get_gid() == GID_WM]
    for a in wm:
        a.set_visible(False)
    fig = ax.figure
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    n = int(MH.data_hits(ax, letter.get_bbox_patch().get_window_extent(ren), pad=1.0))
    for t in extra:
        n += int(MH.data_hits(ax, t.get_window_extent(ren), pad=1.0))
    for a in wm:
        a.set_visible(True)
    return n


def add_title(ax, letter, text, fs, square=None):
    """Panel title beside the letter box (vertically centred on it); square = sea colour of a small square drawn before the text."""
    fig = ax.figure
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    bb = letter.get_bbox_patch().get_window_extent(ren)
    inv = fig.transFigure.inverted()
    px_cm = fig.dpi / 2.54
    x = bb.x1 + 0.09 * px_cm
    yc = 0.5 * (bb.y0 + bb.y1)
    arts = []
    if square is not None:
        s = 0.20 * px_cm
        (fx0, fy0), (fx1, fy1) = inv.transform([(x, yc - s / 2), (x + s, yc + s / 2)])
        arts.append(fig.add_artist(Rectangle((fx0, fy0), fx1 - fx0, fy1 - fy0, transform=fig.transFigure, facecolor=square,
                                             edgecolor="black", linewidth=0.4, zorder=5)))
        x += s + 0.07 * px_cm
    xa, ya = ax.transAxes.inverted().transform((x, yc))
    t = ax.text(xa, ya, text, transform=ax.transAxes, ha="left", va="center_baseline", fontsize=fs, zorder=5, gid=MH.GID_LEGEND)
    return t, arts


def legend_line(fig, handles, labels, head, y_cm):
    if head:
        xf, yf = cm_to_fig(fig, X_LEG_HEAD, y_cm)
        fig.text(xf, yf, head, ha="right", va="center", fontsize=FI.FS_LEGEND)
    xf, yf = cm_to_fig(fig, X_LEG, y_cm)
    return fig.legend(handles, labels, loc="center left", bbox_to_anchor=(xf, yf), ncol=len(handles), frameon=False, fontsize=FI.FS_LEGEND,
                      handlelength=1.6, handleheight=0.7, columnspacing=1.1, handletextpad=0.45, borderaxespad=0.0, borderpad=0.0)


R_SYM = "$\\mathit{r}$"
P_SYM = "$\\mathit{p}$"
N_SYM = "$\\mathit{n}$"
TAU_SYM = "$\\mathit{\\tau}$"


def fmt_p(p):
    """p with 2 decimals from 0.01 upwards and 3 decimals below (B_perm = 999 resolves 0.001)."""
    return fmt_num(p, 2) if p >= 0.01 else fmt_num(p, 3)


def panel_specs(D):
    """Title text, sea colour square and y range of the eight panels."""
    Dd, step = lag_diff_range(D["M"])
    blo, bhi = block_range(D["B"])
    llo, lhi = lag_range(D["M"])
    win = {lab: D["runs"][cid].window.iloc[0] for lab, cid, *_ in MEMBERS}
    specs = []
    lt = tuple(float(v) for v in np.arange(llo, lhi + 0.5, 3.0))
    for j, s in enumerate(SEAS):
        specs.append(dict(r=0, j=j, title=FI.sea_display(s), square=FI.sea_colour(s), lo=llo, hi=lhi, yticks=lt, kind="area"))
    dt = tuple(float(v) for v in np.arange(-Dd, Dd + 0.5 * step, step))
    specs.append(dict(r=1, j=0, title="GloFAS v4, %s" % WINDOW_YEARS[win["GloFAS v4"]][0], square=None, lo=-Dd, hi=Dd, yticks=dt, kind="area"))
    specs.append(dict(r=1, j=1, title="ERA5, %s" % WINDOW_YEARS[win["ERA5"]][0], square=None, lo=-Dd, hi=Dd, yticks=dt, kind="area"))
    bt = tuple(float(v) for v in np.arange(blo, bhi + 1.5, 3.0))
    specs.append(dict(r=1, j=2, title="Block means, %s = %d" % (N_SYM, int(D["S"].n_blocks)), square=None, lo=blo, hi=bhi, yticks=bt,
                      kind="area"))
    specs.append(dict(r=1, j=3, title="Block means, %s = %d" % (N_SYM, int(D["n_t"])), square=None, lo=blo, hi=bhi, yticks=bt, kind="tt"))
    return specs, dict(diff_D=Dd, diff_step=step, block_lo=blo, block_hi=bhi, lag_lo=llo, lag_hi=lhi)


def title_size(fig, specs):
    """The first of TITLE_FS at which every panel title fits inside its panel beside the letter (0.05 cm spare)."""
    ax = fig.add_axes([0, 0, 0.01, 0.01])
    t = FI.panel_letter(ax, "(a)")
    fig.canvas.draw()
    lw = t.get_bbox_patch().get_window_extent(fig.canvas.get_renderer()).width / fig.dpi * 2.54
    ax.remove()
    for fs in TITLE_FS:
        need = max(0.012 * PW + lw + 0.09 + (0.27 if s["square"] else 0.0) + text_width_cm(fig, s["title"], fs) for s in specs)
        if need <= PW - 0.05:
            return fs, need
    raise AssertionError("a panel title does not fit at %s pt (%.2f cm of %.2f cm)" % (TITLE_FS[-1], need, PW))


def draw(fig, D, lims, synthetic, log):
    M, B, S = D["M"], D["B"], D["S"]
    specs, yinfo = panel_specs(D)
    tfs, tneed = title_size(fig, specs)
    axes = [[None] * 4, [None] * 4]
    letters, counts, strips, xticks = [], {}, {}, {}
    for sp in specs:
        r, j = sp["r"], sp["j"]
        y0, h = (Y_ROW1, PH1) if r == 0 else (Y_ROW2, PH2)
        ax = FI.add_axes_cm(fig, panel_x0(j), y0, PW, h)
        xlim = lims["area"] if sp["kind"] == "area" else lims["tt"]
        ax.set_xscale("log")
        ax.set_xlim(*xlim)
        L = LETTERS[r][j]
        letter = FI.panel_letter(ax, L)
        ylim, strip, sep, band = fit_y(ax, letter, sp["lo"], sp["hi"])
        xticks[L] = style_axes(ax, sp["kind"], xlim, ylim, sp["yticks"], strip, sep, label_y=(j in (0, 2)))
        strips[L] = strip
        if r == 0:
            counts["%s_%s" % (L[1], SEAS[j])] = draw_members(ax, M[M.sea == SEAS[j]], xlim, strip)
        elif j in (0, 1):
            counts["%s_diff" % L[1]] = draw_diffs(ax, M, L[1], strip)
        else:
            counts["%s_blocks" % L[1]] = draw_blocks(ax, B, "area_gm_km2" if j == 2 else "travel_time_d_block", strip)
        title, sq = add_title(ax, letter, sp["title"], tfs, sp["square"])
        if synthetic:
            add_watermark(ax, 0.5 * (band[0] + band[1]))
        hits = letter_hits(ax, letter, extra=[title])
        if hits:
            log("WARN: panel letter or title %s over %d data artists" % (L, hits))
        letters.append(dict(letter=L, where="upper left", data_hits=hits, ylim=[round(float(v), 3) for v in ylim], strip=round(float(strip), 3),
                            title=sp["title"], title_fs=tfs))
        axes[r][j] = ax
    # titles inside their panels
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    for row in axes:
        for ax in row:
            ab = ax.get_window_extent(ren)
            for t in ax.texts:
                if t.get_gid() == MH.GID_LEGEND:
                    e = t.get_window_extent(ren)
                    assert e.x1 <= ab.x1 - 0.03 * fig.dpi / 2.54 and e.y1 <= ab.y1, "panel title outside its panel: %s" % t.get_text()
    # y labels (row 1; panels e and f)
    xf, yf = cm_to_fig(fig, X_YLAB, Y_ROW1 + PH1 / 2.0)
    fig.text(xf, yf, "Centroid lag (days)", ha="center", va="center", rotation=90, fontsize=FI.FS_LABEL)
    xf, yf = cm_to_fig(fig, X_YLAB, Y_ROW2 + PH2 / 2.0)
    fig.text(xf, yf, "Lag, MERRA-2 minus\nmember (days)", ha="center", va="center", rotation=90, fontsize=FI.FS_LABEL, linespacing=1.1)
    # x titles
    xt = []
    xt.append(("Upland area (%s)" % FI.unit_label("km2"), 0.5 * (panel_x0(0) + panel_x0(3) + PW), Y_ROW1 - XLAB_DY))
    xt.append(("Upland area (%s)" % FI.unit_label("km2"), 0.5 * (panel_x0(0) + panel_x0(1) + PW), Y_ROW2 - XLAB_DY))
    xt.append(("Upland area (%s)" % FI.unit_label("km2"), panel_x0(2) + PW / 2.0, Y_ROW2 - XLAB_DY))
    xt.append(("Travel time (days)", panel_x0(3) + PW / 2.0, Y_ROW2 - XLAB_DY))
    for s, x, y in xt:
        xf, yf = cm_to_fig(fig, x, y)
        fig.text(xf, yf, s, ha="center", va="center", fontsize=FI.FS_LABEL)
    # Spearman lines below (g) and (h)
    stats = []
    for j, (kr, kp) in ((2, ("spearman_area", "p_perm_area")), (3, ("spearman_travel", "p_perm_travel"))):
        rv, pv = float(S[kr]), float(S[kp])
        txt = ("Spearman %s = %s, %s = %s" % (R_SYM, fmt_num(rv, 2), P_SYM, fmt_p(pv))) if np.isfinite(rv) else "Spearman %s not computed" % R_SYM
        xf, yf = cm_to_fig(fig, panel_x0(j) + PW / 2.0, Y_ROW2 - STATS_DY)
        fig.text(xf, yf, txt, ha="center", va="center", fontsize=FI.FS_LEGEND)
        stats.append(txt)
    # legend line 1: members; line 2: band glyph, then notes as texts
    n_mouths = {lab: int(len(M) if lab == "MERRA-2" else (M.era5_run.sum() if lab == "ERA5" else M.paired.sum())) for lab, *_ in MEMBERS}
    wins = {lab: D["runs"][cid].window.iloc[0] for lab, cid, *_ in MEMBERS}
    h1, l1 = [], []
    for lab, cid, key, col in MEMBERS:
        filled = lab == "MERRA-2"
        h1.append(Line2D([0], [0], linestyle="none", marker=FI.MEMBER_MARKERS[lab], markersize=MS[lab],
                         markerfacecolor=FI.MEMBER_COLOURS[lab] if filled else "none",
                         markeredgecolor="black" if filled else FI.MEMBER_COLOURS[lab], markeredgewidth=MEW_FILLED if filled else MEW_OPEN))
        l1.append("%s, %s, %d mouths" % (lab, WINDOW_YEARS[wins[lab]][0], n_mouths[lab]))
    leg1 = legend_line(fig, h1, l1, "Discharge:", Y_LEG1)
    h2 = [Line2D([0], [0], linestyle="none", marker="|", markersize=7.0, markeredgewidth=LW_BAND, color=COL_BAND)]
    leg2 = legend_line(fig, h2, ["90 % band"], "", Y_LEG2)
    notes2 = ["Fill in (e) to (h): sea colour", "none: no positive adjusted %s" % TAU_SYM, "Lag > 0: discharge peak after water-level peak"]
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    x = leg2.get_window_extent(ren).x1
    inv = fig.transFigure.inverted()
    note_texts = []
    for s in notes2:
        x += 0.45 * fig.dpi / 2.54
        xf, _ = inv.transform((x, 0))
        _, yf = cm_to_fig(fig, 0, Y_LEG2)
        t = fig.text(xf, yf, s, ha="left", va="center", fontsize=FI.FS_LEGEND)
        fig.canvas.draw()
        x = t.get_window_extent(ren).x1
        note_texts.append(t)
    log("drawn: 2 x 4 panels; title size %.1f pt (widest need %.2f cm of %.2f cm); counts %s" % (tfs, tneed, PW, counts))
    return dict(axes=axes, letters=letters, counts=counts, legs=(leg1, leg2), note_texts=note_texts, leg_labels=dict(line1=l1, line2=["90 % band"] + notes2),
                n_mouths=n_mouths, wins=wins, strips=strips, xticks=xticks, yinfo=yinfo, title_fs=tfs, stats=stats)


# ------------------------------------------------------------------------------------------------ layout checks
def live_nonwm(fig):
    return [t for t in MH.live_texts(fig) if t.get_gid() != GID_WM]


def assert_no_text_overlap(fig, log, pad_px=1.0):
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    items = []
    for t in live_nonwm(fig):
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
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    boxes = [ax.get_window_extent(ren) for ax in axes]
    bad = []
    for t in list(fig.texts) + [t_ for ax in fig.axes for t_ in ax.texts if t_.get_gid() not in (MH.GID_LETTER, GID_WM)]:
        if not t.get_visible() or not t.get_text().strip():
            continue
        e = t.get_window_extent(ren)
        for i, b in enumerate(boxes):
            if e.x0 < b.x1 - pad_px and b.x0 < e.x1 - pad_px and e.y0 < b.y1 - pad_px and b.y0 < e.y1 - pad_px:
                if t.axes is axes[i]:
                    continue
                bad.append((t.get_text().replace("\n", " "), i))
    log("free texts clear of the data panels: %s" % ("ok" if not bad else bad[:6]))
    if bad:
        raise AssertionError("text inside a data panel: %s" % bad[:6])
    return dict(ok=True)


def legend_clear(fig, legs, extra_texts, axes, log):
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    hits = []
    boxes = [leg.get_window_extent(ren) for leg in legs] + [t.get_window_extent(ren) for t in extra_texts]
    for n, lb in enumerate(boxes):
        hits += [(n, i) for i, ax in enumerate(axes) if lb.overlaps(ax.get_window_extent(ren))]
    W = fig.canvas.get_width_height()[0]
    inset = (MH.FRAME_LW + 0.4) * fig.dpi / 72.0 + 1.0
    right = max(b.x1 for b in boxes)
    log("legend lines outside the panels: %s; right edge %.1f px of %d (frame band %.1f px)" % (
        "ok" if not hits else "overlaps %s" % hits, right, W, inset))
    if hits:
        raise AssertionError("legend over a panel")
    if right > W - inset:
        raise AssertionError("legend line reaches the outer frame band (%.1f px > %.1f px)" % (right, W - inset))
    return dict(outside_panels=True, n_legends=len(legs), right_px=round(float(right), 1))


def markers_inside(fig, axes, log, min_pt=0.3):
    """Every marker lies inside its panel with at least min_pt between the marker edge and the frame line."""
    fig.canvas.draw()
    px_pt = fig.dpi / 72.0
    out = {}
    for ax in axes:
        bb = ax.get_window_extent()
        worst = np.inf
        for coll in ax.collections:
            off = np.asarray(coll.get_offsets(), float)
            if not len(off) or coll.get_gid() == MH.GID_BASEMAP or not hasattr(coll, "get_sizes") or coll.get_sizes() is None \
                    or not len(coll.get_sizes()):
                continue
            xy = ax.transData.transform(off)
            rad = 0.5 * np.sqrt(coll.get_sizes().max()) * px_pt + 0.5 * MEW_OPEN * px_pt
            lw_half = 0.5 * MH.SPINE_LW * px_pt
            m = np.min(np.concatenate([xy[:, 0] - bb.x0, bb.x1 - xy[:, 0], xy[:, 1] - bb.y0, bb.y1 - xy[:, 1]])) - rad - lw_half
            worst = min(worst, m / px_pt)
        lab = [t.get_text() for t in ax.texts if t.get_gid() == MH.GID_LETTER]
        out[lab[0] if lab else str(id(ax))] = round(float(worst), 2) if np.isfinite(worst) else None
    ok = all(v is None or v >= min_pt for v in out.values())
    log("markers clear of the frames (pt): %s -> %s" % (out, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("marker on or outside a frame: %s" % out)
    return dict(min_clearance_pt=out, ok=ok)


# ------------------------------------------------------------------------------------------------ writers (own input guard)
def write_values(df, name, version, scope, inputs, tables_dir, extra, synthetic):
    """The house figure values table (p2_figstyle_ijc.write_values) with the figure 6 input guard instead of the pre-G2 guard: every
    plotted number in <tables_dir>/p2_<name>_values_v<version>.csv plus _meta.json; never overwrites (_r2, _r3 ...)."""
    guard_inputs(list(inputs.values()), attrs_ok=[inputs["travel_time_source"]])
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
    gate = ("SYNTHETIC TEST DATA: layout preview from the bench tables of driver 79 (%s, synthetic_input true); no result of the "
            "real run" % BENCH_NAME) if synthetic else ("P2 dependence tables of the real run (driver 79, tables/); figure prepared "
                                                         "for the author's gate G2")
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, script_version=VERSION_NOTE, figure=name, version=int(version),
                journal=FI.JOURNAL, synthetic=bool(synthetic), scope=scope, gate=gate, definitions=DEFINITIONS,
                inputs={k: FS.file_facts(v) for k, v in inputs.items()}, n_rows=int(len(df)), columns=list(df.columns),
                csv_bytes=len(data), csv_sha256=sha)
    meta.update(extra or {})
    mtxt = json.dumps(meta, indent=1, ensure_ascii=False, default=str)
    FI.assert_text_rules([mtxt], "values meta", allow_turkey=True)
    for p in (p_csv, p_meta):
        assert_output_path(p, synthetic, tables_dir)
    with open(p_csv, "xb") as f:
        f.write(data)
    with open(p_meta, "x", encoding="utf-8") as f:
        f.write(mtxt)
    return dict(csv=p_csv.replace("\\", "/"), meta=p_meta.replace("\\", "/"), sha256=sha, n_rows=int(len(df)))


def write_notes(record, drawn, data_files, counts, colours, script, extra, values, synthetic, inputs):
    """The house notes file (p2_figstyle.write_notes under the IJC constants, extras as p2_figstyle_ijc.write_notes) with the figure 6
    input guard; never overwrites."""
    data_files = list(data_files) + [values["csv"]]
    guard_inputs(data_files[:-1], attrs_ok=[inputs["travel_time_source"]])
    FI.assert_text_rules(list(drawn), "notes (what is drawn)", allow_turkey=True)
    ex = dict(journal=FI.JOURNAL, widths_ijc_cm="8.3 single column and 17.0 full width (provisional; 12.0 intermediate allowed by the style layer)",
              widths_status=FI.WIDTHS_STATUS,
              width_this_figure="%.2f cm (%s)" % (record["width_cm"], record.get("width_label") or FI.width_label(record["width_cm"])),
              max_height_cm=FI.MAX_HEIGHT_CM, min_font_pt=FI.MIN_FONT_PT,
              font_sizes_pt="minimum %.1f, legend %.1f, base %.1f, label %.1f, panel letter %.1f; no mathtext sub- or superscripts" % (
                  FI.FS_MIN, FI.FS_LEGEND, FI.FS_BASE, FI.FS_LABEL, FI.FS_TITLE))
    s = record.get("ijc_checks")
    if s:
        ex["ijc_file_checks_at_export"] = "PNG and PDF at export: %d fail, %d warn, %d pass, %d info (code/88_p2_ijc_fig_checks.py)%s" % (
            s["fail"], s["warn"], s["pass"], s["info"], ("; warnings: %s" % "; ".join(s["warn_rows"][:4])) if s["warn_rows"] else "")
    ex["values_table"] = "%s (%s rows, SHA-256 %s) with meta %s" % (values["csv"], FI.fmt_thousands(values["n_rows"]), values["sha256"][:16], values["meta"])
    ex.update(extra or {})
    FI.assert_text_rules([str(v) for v in ex.values()], "notes (other)", allow_turkey=True)
    assert_output_path(record["notes"], synthetic, os.path.dirname(record["notes"]))
    with FI.ijc_constants():
        return FS.write_notes(record, drawn, data_files=data_files, counts=counts, colours=colours, colormaps=(), layout_checks=None,
                              script=script, extra=ex)


OUT_DIRS = {}


def assert_output_path(p, synthetic, expect_dir):
    """Synthetic mode: every output inside figures/IJC/_synthetic_previews (or the --scratch folder) and named with SYNTHETIC; real mode:
    never inside bench/ or _synthetic_previews."""
    p = str(p).replace("\\", "/")
    if synthetic:
        root = OUT_DIRS["synthetic_root"]
        assert _inside(p, root), "synthetic output outside %s: %s" % (root, p)
        assert "SYNTHETIC" in os.path.basename(p), "synthetic output without SYNTHETIC in its name: %s" % p
    else:
        assert not _inside(p, SYN_DIR) and not _inside(p, P2_DIR + "/bench"), "real output in a synthetic folder: %s" % p
        assert "SYNTHETIC" not in os.path.basename(p), p
    return p


SPEC_CODE = [
    "bands: the spec sets B = 1,000; the lag table bands of the members and of lc_diff_merra2_glofas (drawn in e) use the first "
    "B_secondary replicates (compute plan K1); the MERRA-2 band drawn in a to d is the mouth table band (all B_boot replicates)",
    "an undefined l_c (flag, lc_unrounded empty) keeps a band from the replicates with a defined l_c, also in lc_diff_merra2_glofas; "
    "such mouths are drawn in the none strip without a band",
    "blocks with an undefined block mean are left out of the Spearman tests; the summary row stores n_blocks of the area test only, so "
    "the n of the travel time test in the title of h is recounted from the block rows",
    "spec 4.8 compares MERRA-2 and ERA5 on W2, but the lag table carries no MERRA-2 minus ERA5 difference and no S01 values; panel f "
    "takes lc_unrounded of S01 minus S02 from the mouth table, without a band",
]


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study, IJC figure 6: centroid lag against upland area by member, member lag "
                                             "differences, block means against area and travel time")
    ap.add_argument("--root", default=None, help="folder of the driver 79 tables in real mode (default tables)")
    ap.add_argument("--synthetic", action="store_true", help="read the bench tables named in the script; write only to figures/IJC/_synthetic_previews")
    ap.add_argument("--lag-csv", default=None, help="file name of the lag table in the root (default p2_dependence_lag_v1.csv)")
    ap.add_argument("--mouth-csv", default=None, help="file name of the mouth table in the root (default p2_dependence_mouth_v1.csv)")
    ap.add_argument("--scratch", action="store_true", help="with --synthetic: development run into <tool cache>/ijc_fig06_dev")
    args = ap.parse_args(argv)
    res = resolve_inputs(args)
    if isinstance(res, int):
        return res
    root, lag_csv, mouth_csv = res
    synthetic = bool(args.synthetic)
    _imports()
    if synthetic:
        base = (C.TOOL_CACHE_ROOT + "/ijc_fig06_dev") if args.scratch else SYN_DIR
        OUT_DIRS["synthetic_root"] = base
        figures_dir = tables_dir = base
        name = NAME_SYN
        log_path = base + "/fig06_lags_ijc_SYNTHETIC.log"
    else:
        FI.ensure_dirs()
        figures_dir, tables_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        name = NAME
        log_path = C.LOGS + "/99_p2_ijc_fig06_lags.log"
    os.makedirs(figures_dir, exist_ok=True)
    assert_output_path(log_path, synthetic, figures_dir)
    log = C.logger(log_path)
    T0 = time.time()
    log("=== %s %s (%s); mode %s; root %s" % (SCRIPT, VERSION_NOTE, " ".join(sys.argv[1:]), "SYNTHETIC" if synthetic else "real", root))
    k = FI.next_version(name, figures_dir=figures_dir)
    log("figure version v%d (first free) in %s" % (k, figures_dir))

    D = load(root, lag_csv, mouth_csv, synthetic, log)
    M, B, S = D["M"], D["B"], D["S"]
    lims = {"area": x_limits(np.concatenate([M.upland_km2.values, B.area_gm_km2.values]), X_PAD_CM),
            "tt": x_limits(B.travel_time_d_block.values, X_PAD_TT_CM)}
    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT_CM)
    R = draw(fig, D, lims, synthetic, log)
    D["strip"] = (R["strips"]["(a)"], R["strips"]["(e)"], R["strips"]["(g)"])
    df = build_values(D, lims)
    scope = ("centroid lag l_c (lc_unrounded) per set-A mouth for the discharge members MERRA-2 (S00, W1), ERA5 (S02, W2) and GloFAS v4 "
             "(S03, W1, paired mouths) against upland area, MERRA-2 90 % bootstrap band; member lag differences MERRA-2 minus GloFAS "
             "v4 on W1 with its band (lag table) and MERRA-2 minus ERA5 on W2 (S01 minus S02, mouth table); block means of the MERRA-2 "
             "l_c against geometric mean upland area and mean travel time with the Spearman correlations and block-permutation p of "
             "the lag physics test (spec 4.2); not drawn: the lag table bands of the members, per-mouth travel time, S04 as a control")
    if synthetic:
        scope = "SYNTHETIC TEST DATA (layout preview): " + scope
    extra_meta = dict(spec="design_spec_paper2_2026-09-11_r10.md: retarget and page decision sections, 2.3, 2.5, 3.6, 3.7, 4.1, 4.2 item 1 "
                           "and lag physics, 4.8, 6 (Figure 5 of the earlier layout list), 11 (MS-m7); README_IJC_figures_v4.md section 3 (Figure 6)",
                      checks=D["facts"]["checks"], facts={k_: v for k_, v in D["facts"].items() if k_ != "checks"},
                      display_rules=dict(none_strip="l_c undefined (no positive adjusted tau), or undefined in one member of a difference: "
                                                    "marker in the strip labelled none below the lowest labelled y tick",
                                         x_axes="log axes; panels a to g share the limits (%.2f cm beyond the extreme mouth or block); "
                                                "labelled ticks only where the label fits" % X_PAD_CM,
                                         dodge="panels a to d: members offset side by side by %.2f cm (ERA5 left, MERRA-2 at the true "
                                               "area, GloFAS v4 right); x_drawn in the values table" % DODGE_CM,
                                         y_axes="every panel reserves the band of the panel letter above the highest drawn value; row 1 from %s to "
                                                "%s d, e and f symmetric about 0 (D = %g d), g and h from %s to %s d" % (
                                                    R["yinfo"]["lag_lo"], R["yinfo"]["lag_hi"], R["yinfo"]["diff_D"], R["yinfo"]["block_lo"],
                                                    R["yinfo"]["block_hi"]),
                                         band="MERRA-2 in a to d (mouth table, all B_boot replicates); MERRA-2 minus GloFAS v4 in e "
                                              "(lag table, first B_secondary replicates)"),
                      spec_code=SPEC_CODE,
                      not_a_disagreement="travel time DIST_UP_KM / 86.4: HydroRIVERS DIST_UP_KM is the distance from the reach outlet to "
                                         "the most upstream source, that is the sum of LENGTH_KM along the longest upstream path of "
                                         "spec 4.2 (v1 listed it as a disagreement, withdrawn in v2)")
    axes = R["axes"]
    flat = [a for row in axes for a in row]
    FI.outer_frame(fig)
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = assert_no_text_overlap(fig, log)
    clear = texts_clear_of_axes(fig, flat, log)
    legc = legend_clear(fig, R["legs"], R["note_texts"], flat, log)
    mins = markers_inside(fig, flat, log)
    live = FI.check_live(fig)
    if not live["ok"]:
        raise ValueError("IJC live checks: %s" % live["problems"][:6])
    # the values table is written only once the layout checks passed (a failed draw leaves no orphan values file)
    vals = write_values(df, name, k, scope, D["inputs"], tables_dir, extra_meta, synthetic)
    log("values table %s (%s rows)" % (vals["csv"], FI.fmt_thousands(vals["n_rows"])))
    md = dict(Author="Anonymous")
    if synthetic:
        md.update(Title=name, Subject="SYNTHETIC TEST DATA: LAYOUT PREVIEW (this study figure 6 for the %s)" % FI.JOURNAL)
    for ext in ("png", "pdf"):
        assert_output_path("%s/%s_v%d.%s" % (figures_dir, name, k, ext), synthetic, figures_dir)
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, expect_width_cm="full", metadata=md)
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)
    for key in ("png", "pdf", "notes"):
        rec[key] = str(rec[key]).replace("\\", "/")

    # ---------------------------------------------------------------------------------------- notes (facts only)
    f = D["facts"]
    counts = R["counts"]
    per_sea = {s: int((M.sea == s).sum()) for s in SEAS}
    none_mouths = {lab: [("%s (HYRIV %d)" % (M.loc[h, "name_tr"], h)) for h in M.index if not np.isfinite(float(M.loc[h, col])) and
                         (lab != "GloFAS v4" or M.loc[h, "paired"])] for lab, cid, key, col in MEMBERS}
    n_none = {lab: len(v) for lab, v in none_mouths.items()}
    yi = R["yinfo"]
    drawn = []
    if synthetic:
        drawn.append("SYNTHETIC TEST DATA: every panel carries the light grey (%s) diagonal watermark 'SYNTHETIC TEST DATA: LAYOUT PREVIEW' "
                     "(%.1f pt bold, centred on the data band of the panel, below the markers); inputs are the bench tables of %s (15 "
                     "synthetic mouths, driver 79 v4); no number of this figure is a result" % (WM_COLOUR, WM_FS, BENCH_NAME))
    drawn.append("layout: 17.0 x %.1f cm; two rows of four boxed panels %.2f cm wide, row 1 %.2f cm and row 2 %.2f cm high; a wider gap "
                 "(%.2f cm) before the third column holds its y tick labels; panel letters (a) to (h) in the upper left corner of every "
                 "panel, each with a title beside it at %.1f pt (row 1 the sea name after its colour square; (e) and (f) the member "
                 "compared with MERRA-2 and the water years; (g) and (h) 'Block means' with n); the y axes reserve the band of the letter "
                 "above the highest drawn value, so no data lie under a letter or title" % (
                     HEIGHT_CM, PW, PH1, PH2, GAP_MID, R["title_fs"]))
    drawn.append("x axes (log): panels (a) to (g) upland area from %s to %s km2 (labelled ticks %s); panel (h) travel time from %.2f to "
                 "%.2f days (labelled ticks %s); a tick is labelled only when its label fits inside the panel" % (
                     FI.fmt_thousands(lims["area"][0]), FI.fmt_thousands(lims["area"][1]), ", ".join(fmt_tick(t) for t in R["xticks"]["(a)"]),
                     lims["tt"][0], lims["tt"][1], ", ".join(fmt_tick(t) for t in R["xticks"]["(h)"])))
    drawn.append("(a) to (d): per mouth of the sea, centroid lag l_c = lc_unrounded (days, positive when the discharge peak follows the "
                 "water-level peak; y from %s to %s d, multiples of 3 d covering every drawn value and band end inside the lag window of -3 "
                 "to +10 d) for ERA5 (S02, W2 water years %s; open square %.1f pt, edge %s), "
                 "MERRA-2 (S00, W1 water years %s; filled circle %.1f pt, %s, black edge, drawn on top) and GloFAS v4 (S03, W1, set-A "
                 "mouths paired with a GloFAS reach; open triangle %.1f pt, edge %s), offset side by side by %.2f cm (ERA5 left, MERRA-2 "
                 "at the true upland area, GloFAS v4 right); lag table member rows (lc_merra2, lc_era5, lc_glofas), equal to lc_unrounded "
                 "of the S00, S02 and S03 mouth rows (checked)" % (
                     fmt_num(yi["lag_lo"], 0), fmt_num(yi["lag_hi"], 0),
                     WINDOW_YEARS["W2"][0], MS["ERA5"], FI.MEMBER_COLOURS["ERA5"], WINDOW_YEARS["W1"][0], MS["MERRA-2"],
                     FI.MEMBER_COLOURS["MERRA-2"], MS["GloFAS v4"], FI.MEMBER_COLOURS["GloFAS v4"], DODGE_CM))
    drawn.append("MERRA-2 90 %% band in (a) to (d): vertical line (%.1f pt, %s) from lc_lo to lc_hi of the S00 mouth rows (water-year "
                 "bootstrap, all B_boot = %s replicates); the lag table band (first B_secondary replicates) %s it and is recorded in the "
                 "values table only; no band is drawn for ERA5 and GloFAS v4" % (
                     LW_BAND, COL_BAND, ", ".join(str(b) for b in f["B_boot"]), "equals" if f["band_lag_equals_mouth"] else "differs from"))
    drawn.append("(e): member lag difference MERRA-2 minus GloFAS v4 on W1 (lc_diff_merra2_glofas of the lag table, equal to lc_merra2 "
                 "minus lc_glofas, checked) at the %d paired mouths against upland area, triangle %.1f pt filled with the sea colour, black "
                 "edge, with its 90 %% band (lc_diff_merra2_glofas_lo and _hi: paired replicate differences, first B_secondary "
                 "replicates; vertical grey line); %d negative, %d positive, %d in the none strip" % (
                     counts["e_diff"]["drawn"], MS["diff_glofas"], counts["e_diff"]["negative"], counts["e_diff"]["positive"],
                     counts["e_diff"]["none_strip"]))
    drawn.append("(f): member lag difference MERRA-2 minus ERA5 on the common window W2 (%s): lc_unrounded of the S01 row (MERRA-2, W2) "
                 "minus lc_unrounded of the S02 row (ERA5, W2) of the mouth table, computed here, at %d mouths against upland area; "
                 "square %.1f pt filled with the sea colour, black edge; no band (the tables hold no paired replicates of this "
                 "difference); %d negative, %d positive, %d in the none strip; (e) and (f) share the y axis from %s to %s d (ticks every "
                 "%g d, symmetric about 0 from the largest drawn value or band end)" % (
                     WINDOW_YEARS["W2"][0], counts["f_diff"]["drawn"], MS["diff_era5"], counts["f_diff"]["negative"],
                     counts["f_diff"]["positive"], counts["f_diff"]["none_strip"], fmt_num(-yi["diff_D"], 0), fmt_num(yi["diff_D"], 0),
                     yi["diff_step"]))
    drawn.append("(g), (h): block means of the lag table (row_type block): lc_block (nanmean of the MERRA-2 l_c of the block's mouths) "
                 "against exp(log_area_block) (geometric mean upland area) in (g) and travel_time_d_block (mean travel time) in (h); "
                 "diamond %.1f pt filled with the sea colour of the block, black edge; y from %s to %s d (shared); below the panels the "
                 "Spearman correlation and the two-sided block-permutation p of the summary row: (g) r = %s, p = %s; (h) r = %s, p = %s; "
                 "n in the titles: (g) %d (n_blocks of the summary row), (h) %d (blocks with a defined block mean and travel time, "
                 "recounted); %d block rows, B_perm = %s" % (
                     MS["block"], fmt_num(yi["block_lo"], 0), fmt_num(yi["block_hi"], 0), fmt_num(S.spearman_area, 3),
                     fmt_num(S.p_perm_area, 3), fmt_num(S.spearman_travel, 3), fmt_num(S.p_perm_travel, 3), int(S.n_blocks),
                     int(D["n_t"]), len(B), FI.fmt_thousands(S.B_perm)))
    drawn.append("strip 'none' (every panel, below a thin separator): l_c undefined (no lag with positive adjusted Kendall tau; "
                 "lc_unrounded empty), or undefined in one member of a difference, or an undefined block mean; the marker is drawn "
                 "there without a band: MERRA-2 %d (%s), ERA5 %d (%s), GloFAS v4 %d (%s); block means %d" % (
                     n_none["MERRA-2"], "; ".join(none_mouths["MERRA-2"]) or "none", n_none["ERA5"], "; ".join(none_mouths["ERA5"]) or "none",
                     n_none["GloFAS v4"], "; ".join(none_mouths["GloFAS v4"]) or "none", counts["g_blocks"]["none_strip"]))
    drawn.append("reference lines: dotted zero line (%s, 0.6 pt) in every panel; light grey guides (%s, 0.4 pt) at the other labelled "
                 "y ticks; separator of the none strip (%s, 0.5 pt)" % (COL_REF, FI.NEUTRALS["grid"], FI.NEUTRALS["coast"]))
    drawn.append("travel time per mouth: DIST_UP_KM / 86.4 (days) from %s (the source named in travel_time_source of the lag table; formula "
                 "of p2lib.runner.travel_time_days); its block means reproduce travel_time_d_block (checked); per-mouth l_c against travel "
                 "time is not drawn (Spearman of log upland area and travel time over the %d mouths: %s); the travel time test on block "
                 "means is panel (h)" % (f["travel_time_source"], f["n_mouths_area_travel_time"],
                                         fmt_num(f["spearman_log_area_travel_time_mouths"], 3)))
    drawn.append("y labels: 'Centroid lag (days)' for row 1; 'Lag, MERRA-2 minus member (days)' for (e) and (f); (g) and (h) carry their "
                 "own y tick labels (block means of the MERRA-2 l_c, days); x titles 'Upland area (km2)' below row 1, below (e) and (f) "
                 "and below (g), 'Travel time (days)' below (h)")
    drawn.append("legend lines above row 1 (outside every panel): 'Discharge:' %s; second line: grey band glyph '90 %% band', then %s" % (
        "; ".join(R["leg_labels"]["line1"]), "; ".join(re.sub(r"\$|\\mathit\{|\}|\\", "", s) for s in R["leg_labels"]["line2"][1:])))
    drawn.append("panel letters: %s" % "; ".join("%s %s%s" % (d["letter"], d["where"], (", %d data hits" % d["data_hits"]) if d["data_hits"] else "")
                                                for d in R["letters"]))
    drawn.append("mouths per sea (S00): %s; paired with GloFAS v4 (S03): %d; ERA5 run (S02): %d; MERRA-2 and ERA5 on W2 (S01 and S02): %d; "
                 "S00 mouth rows dropped (dropped_reason): %d" % (
                     ", ".join("%s %d" % (FI.sea_display(s), per_sea[s]) for s in SEAS), int(M.paired.sum()), int(M.era5_run.sum()),
                     int(M.w2_pair.sum()), f["dropped_s00_rows"]))
    drawn.append("caption terms for the author: l_c and its sign (day of Q minus day of H, window -3 to +10 d, adjusted tau on 3-day block "
                 "maxima); the side-by-side offset of the members in (a) to (d); 90 % water-year bootstrap bands (MERRA-2 in (a) to (d), "
                 "the paired difference in (e)); the none strip; windows W1 and W2 (ERA5 only on W2, so (f) compares MERRA-2 and ERA5 on "
                 "W2); GloFAS v4 at the paired mouths only; the sign of the differences (negative: the MERRA-2 discharge peak comes "
                 "earlier relative to the water-level peak than that of the other member); block means, geometric mean area, Spearman r "
                 "and block-permutation p (B_perm), n; travel time at 1 m s-1 along the longest upstream path (DIST_UP_KM); log x axes; "
                 "fill in the sea colour in (e) to (h)")
    counts_notes = dict(mouths_S00=int(len(M)), mouths_by_sea=per_sea, glofas_paired=int(M.paired.sum()), era5_mouths=int(M.era5_run.sum()),
                        w2_pairs=int(M.w2_pair.sum()), blocks=int(len(B)), blocks_used_area=int(S.n_blocks), blocks_used_travel=int(D["n_t"]),
                        none_strip=n_none, per_panel=counts)
    colours = {FI.sea_display(s): FI.sea_colour(s) for s in SEAS}
    colours.update({lab: FI.MEMBER_COLOURS[lab] for lab, *_ in MEMBERS})
    extra = dict(mode="SYNTHETIC TEST DATA: LAYOUT PREVIEW (bench %s)" % BENCH_NAME if synthetic else "real (tables of driver 79)",
                 script_version=VERSION_NOTE,
                 spec="design_spec_paper2_2026-09-11_r10.md: retarget and page decision sections, 2.3, 2.5, 3.6, 3.7, 4.1, 4.2 item 1 and "
                      "lag physics, 4.8, 6, 11 (MS-m7); README_IJC_figures_v4.md section 3 (Figure 6)",
                 checks_in_run="; ".join("%s %s" % (k_, "ok" if v else "FAILED") for k_, v in f["checks"].items()),
                 layout_checks="frame clearance min %.1f px; %d texts without overlap; free texts clear of the panels; legends outside the "
                               "panels (right edge %.1f px); marker clearance to the frames (pt) %s; data under letters or titles: %s" % (
                                   frame["min_margin_px"], overlap["n_texts"], legc["right_px"], mins["min_clearance_pt"],
                                   sum(d["data_hits"] for d in R["letters"])),
                 spec_code_disagreements="; ".join("(%d) %s" % (i + 1, s) for i, s in enumerate(SPEC_CODE)),
                 not_a_disagreement=extra_meta["not_a_disagreement"],
                 runtime_s=round(time.time() - T0, 1))
    notes = write_notes(rec, drawn, data_files=list(D["inputs"].values()), counts=counts_notes, colours=colours, script=SCRIPT, extra=extra,
                        values=vals, synthetic=synthetic, inputs=D["inputs"])
    log("notes %s" % notes)
    report = ("%s/%s_v%d_checks.csv" % (figures_dir, name, k)) if synthetic else ("%s/p2_ijc_fig_checks_%s_v%d.csv" % (C.REVIEW, name, k))
    assert_output_path(report, synthetic, figures_dir)
    _, rpath, summ = FI.check_files([rec["png"], rec["pdf"], notes], out=report, write=True, log=log)
    log("IJC file checks of PNG, PDF and notes: %d fail, %d warn, %d pass, %d info; report %s%s" % (
        summ["fail"], summ["warn"], summ["pass"], summ["info"], rpath, ("; warn: %s" % summ["warn_rows"][:6]) if summ["warn_rows"] else ""))
    if summ["fail"]:
        raise AssertionError("IJC file checks failed: %s" % summ["fail_rows"][:6])
    log("=== done in %.1f s: %s, %s, %s, %s" % (time.time() - T0, rec["png"], rec["pdf"], notes, vals["csv"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
