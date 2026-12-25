"""97_p2_ijc_fig04_dependence_maps.py  Figure 4 (provisional number) of this study (compound flood drivers at the river mouths of
Türkiye) for the paper: dependence beyond the seasonal cycle per mouth at the
primary configuration S00, drawn at the full width of 17.0 cm.

Version
  v2 (25 September 2026, review round 1). The v1 script is kept as code/_prev/97_p2_ijc_fig04_dependence_maps_prev_review1.py and
  its synthetic outputs (figures/IJC/_synthetic_previews/fig04_dependence_maps_ijc_SYNTHETIC_v1.*, values v1, v1_r2, v1_r3) are
  kept unchanged. Changes from v1, one per review item:
    1. Maps (blocking item): markers that the neighbouring marker would hide are moved. A pair is moved apart when more than
       SEPARABLE_FRAC (0.35) of the diameter of one marker along the line of centres lies under the other (Figure 1 rule, v3 item 2,
       with a stricter share, because every marker here carries its own value and BH mark); all markers are tested with the radius
       of a BH-significant marker, so that the rule holds in (a) and (b) whatever their draw order. The mouth with the larger upland
       area keeps its position; the other marker is drawn beside it (candidate directions every 5 degrees, the free direction nearest
       to the natural offset, sea preferred) and joined to its mouth by a thin black leader with a small black dot at the true mouth
       position. Both maps use the same drawn positions. Asserted: no such pair remains; the moved markers are listed in the notes and
       their drawn positions are in the values table (lon_drawn, lat_drawn).
    2, 10. Panel (d) rebuilt: per scope a light margin strip with a square sea chip and the name (no chip on the E axis); per scope two
       sub-rows, E and E_storm, labelled outside the left spine at 9 pt; the mouths as a swarm of small sea-coloured dots with a dark
       edge (no duplicates hidden); the pooled value below the swarm as an open black circle, so no band can hide under it; the fixed-
       null 90 % band (E_pooled_lo, E_pooled_hi) as a black line with end caps drawn above the marker; the inner-null 90 % band of the
       primary run (E_pooled_inner_lo, E_pooled_inner_hi; the headline interval of code p2lib.inference, item F8, spec 4.3) as a grey
       bar under the marker. Option --pooled-band chooses both (default), fixed or inner; the key names every band drawn. Bands
       narrower than the marker and missing bands are counted in the notes.
    3. Panel (c): mouths without any positive adjusted tau (lc_unrounded NaN; the code sets l_c = 0 and takes both taus at lag 0,
       p2lib.events.centroid_lag) are drawn as triangles, keyed, and counted in the notes; the axis labels read "at l_c".
    4. Notes: the per-sea field tests use Benjamini-Hochberg within that sea, while the map rings use BH over all S00 mouths
       (national); the notes say so.
    6. The values table is written after the figure and every layout assertion passed (no orphan values file); points of (d)
       beyond the axis (1/L, L) are drawn as triangles at the axis end, counted in the notes and flagged in the values table.
    7. The development option --scratch is removed: synthetic mode writes only into figures/IJC/_synthetic_previews/.
    8, 9. Panel (c) has its own sea key in its empty triangle (square chips; placement tested against every data artist, the 1:1
       line included); the key of (d) sits inside (d), beside its letter (Figure 1 practice).
    11. The right spine moved to 16.55 cm; after export the PNG is scanned for the gap between the ink and the inner edge of the
       outer frame on every side (asserted at least MIN_INK_GAP_MM).
    12. Sea names need a margin of open sea: the Black Sea, Aegean Sea and Mediterranean Sea labels are placed by a search whose text
       box, grown by a buffer (0.8 mm for the Black Sea and the Mediterranean Sea), holds sea pixels only (the island-rich Aegean
       keeps the house share 0.995 without a buffer).
    13. Every label that holds E_storm is set at 9 pt or more (map titles, colour bar label, (d) axis and sub-row labels), so that
       the 7 pt subscript is about 0.75 of the base; the keys hold no E_storm.
    14. See 2: swarm with a dark edge instead of faint dots on one line.
    15. The watermark of (c) runs at -45 degrees, across the 1:1 line.
    16. Letters of the maps: boxed letter above the map with a short title beside it (Figure 3 practice); the BH key says that the
       ring means BH under N1 in (a) and under N3 in (b).
    17. See 6. Also: at L = 8 the colour bar and (d) label the ticks below 1 as 1/8, 1/4 and 1/2 (seven decimal labels touched on the
       3.7 cm colour bar in a real-path test); the gaps between neighbouring x tick labels are asserted (at least 0.6 mm).
  v1 (25 September 2026), IJC figure batch 2, item fig04: first version, kept as code/_prev/97_p2_ijc_fig04_dependence_maps_prev_review1.py.

Purpose
  Draw, for the set A mouths at the primary configuration S00 (MERRA-2 discharge, W1, P1 station, level variable S, p = 0.95):
    (a) map of the excess ratio E against the seasonal null N1 (E_i = (N_obs,i + 0.5) / (mean_b N_null,b,i + 0.5), spec 4.3), one
        marker per mouth on the diverging Scientific colour map vik centred on 1 (log scale, limits symmetric in log E); mouths that
        are significant under the local Benjamini-Hochberg rule at alpha_FDR = 0.10 on the local mid-p of T = N_J(0.95) against N1
        (column N1_bh, BH over all mouths of S00) carry a thick black ring, the others a thin grey edge;
    (b) the same map for E_storm against the storm-scale null N3 (column E_storm, BH marks from N3_bh);
    (c) raw against seasonally adjusted Kendall tau per mouth (tau_raw_lc, tau_adj_lc: Kendall tau of the 3-day block maxima at the
        centroid lag l_c, raw and on the day-of-year PIT, spec 4.2 item 1), sea colours, 1:1 line;
    (d) E and E_storm by sea: the mouths as a swarm, the pooled E_sea (E_pooled) and E_storm pooled (E_storm_pooled) of the sea table
        with their 90 % water-year bootstrap bands, for the four seas and nationally; the x axis shares the log scale and the limits
        of the colour bar of (a) and (b).
  The field test result of the same configuration (BH global decision, count test p_field_count, Walker minimum-p test, from
  p2_dependence_field_v1.csv, statistic NJ, nulls N1 and N3, national and per sea) is stated in the notes and the values table; it
  is not drawn. The figure holds no caption; the notes are a factual record without interpretation.

Modes
  real (default; used later by the orchestrator): reads <root>/p2_dependence_{mouth,sea,field}_v1.csv (root default tables/) and
    refuses to run, printing the reason and writing nothing (no folder, log, figure, notes or values file), when any of the three
    tables or its _meta.json is missing, or when a meta records synthetic input or a run that is not the real one (gate.real).
  --synthetic: reads the same three tables from the synthetic bench folder BENCH_P2 (bench/bench_20260911_20260914_170347/p2, the
    driver 79 v4 bench of 14 September 2026 whose nine P2 tables match the current code column for column; 15 synthetic mouths)
    and writes ONLY into figures/IJC/_synthetic_previews/: figure, notes, values table, checker report and log, all with the word
    SYNTHETIC in the file name, and a large light diagonal watermark "SYNTHETIC TEST DATA: LAYOUT PREVIEW" over every panel. It never
    writes into figures/IJC/ proper, tables/IJC/, review/ or logs/. Layout fill (default, --synthetic-layout set_a_positions): so
    that the preview shows the density of the real figure, the 15 synthetic bench rows of S00 are placed on the 59 set A mouth
    positions of tables/p2_outlets_master_v4.csv, sea by sea in coastline order, the bench rows of each sea repeated in turn (the
    values table records the bench hyriv behind every position); --synthetic-layout bench_positions draws the 15 bench mouths at the
    synthetic coordinates of the bench master table instead. Synthetic numbers are never results.
  --pooled-band both|fixed|inner (both modes; default both): which 90 % band of the pooled E and E_storm panel (d) draws.

Inputs (read only; all paths under <P2_ROOT>)
  real mode:
    tables/p2_dependence_mouth_v1.csv and _meta.json   rows config_id S00 (primary; set A; one row per mouth, dropped mouths with a
                                                        non-empty dropped_reason and empty statistics)
    tables/p2_dependence_sea_v1.csv and _meta.json     rows config_id S00, scopes Black Sea, Marmara, Aegean, Mediterranean, national
    tables/p2_dependence_field_v1.csv and _meta.json   rows config_id S00, statistic NJ, nulls N1 and N3 (notes only)
    tables/p2_outlets_master_v4.csv                    C.OUTPUTS["OUTLETS_MASTER_V4"]: lon_mouth, lat_mouth, upland_km2, set_a_pre_g1
    cache/p2_coast_box_v1.npz                          land mask and coastline through p2_map_helpers.load_coast (must exist)
  synthetic mode: the three tables and metas from bench/bench_20260911_20260914_170347/p2/ instead of tables/; the outlets master
    and the coast cache as in real mode; with --synthetic-layout bench_positions also bench/bench_20260911_20260914_170347/input/
    p2_outlets_master_v4.csv (synthetic coordinates).
  Never read: cache/p2_p2_*, cache/p2_p3_*, logs/realrun_*, any P3 table (jrp, copula, return period) (assert_p2_inputs).
Outputs (never overwritten; k is the first free version of the figure stem in the output folder)
  real mode:
    figures/IJC/fig04_dependence_maps_ijc_v<k>.png (300 dpi), .pdf (vector, land rasters at 300 dpi, Arial embedded), _notes.md
    tables/IJC/figvalues/p2_fig04_dependence_maps_ijc_values_v<k>.csv and _meta.json (every drawn number, the field test rows)
    review/p2_ijc_fig_checks_fig04_dependence_maps_ijc_v<k>.csv (file checks of code/88_p2_ijc_fig_checks.py)
    logs/97_p2_ijc_fig04_dependence_maps.log
  synthetic mode (figures/IJC/_synthetic_previews/ only):
    fig04_dependence_maps_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md
    p2_fig04_dependence_maps_ijc_SYNTHETIC_values_v<k>.csv and _meta.json
    p2_ijc_fig_checks_fig04_dependence_maps_ijc_SYNTHETIC_v<k>.csv
    fig04_dependence_maps_ijc_SYNTHETIC_v<k>.log

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  "Layout revision" (widths, 12 to 13 figures) and "Author decision on the
  page budget (24 September 2026)" (12 figures in the paper, 1.5 line spacing); 2.3 (set A, 59 mouths); 2.4 (sea labels); 4.1
  (events, joint count N_J(p), PIT adjustment); 4.2 (Kendall tau raw and adjusted at the centroid lag, bands); 4.3 (nulls N1 and N3,
  local mid-p, excess ratio E and E_storm, pooled E_sea with block weights and its band with the null mean fixed, the inner null of
  the headline numbers, BH at alpha_FDR 0.10, field significance (a) to (c)); 6 (Products, Figure 4 of the IJC plan in
  figures/IJC/README_IJC_figures_v4.md section 3; house figure rules); 8 (G2 criteria). Where the spec and the code differ, the
  figure follows the code (driver 79 v4, p2lib/inference.py, p2lib/events.py) and the notes say so.

Usage
  cd <P2_ROOT>
  set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1
  python -B code/97_p2_ijc_fig04_dependence_maps.py --synthetic
  python -B code/97_p2_ijc_fig04_dependence_maps.py [--root tables]
  Needs numpy, pandas, matplotlib 3.11, cmcrameri 1.8, scipy, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle,
  p2_figstyle_ijc, p2_map_helpers, p2_coastmask, p2_cvd, 83_p2_fig_checks.py and 88_p2_ijc_fig_checks.py.

Created 25 September 2026 (IJC batch 2, while the real P2 run was in progress; run here in synthetic mode only); v2 the same day.
"""
import io
import os
import sys
import json
import math
import time
import hashlib
import argparse
from itertools import combinations

import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
if _here not in sys.path:
    sys.path.insert(0, _here)
import p2_config as C            # noqa: E402
import p2_figstyle as FS         # noqa: E402
import p2_figstyle_ijc as FI     # noqa: E402
import p2_map_helpers as MH      # noqa: E402

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

# ------------------------------------------------------------------------------------------------ identity
SCRIPT = "code/97_p2_ijc_fig04_dependence_maps.py"
SCRIPT_VERSION = "v2 (25 September 2026, IJC batch 2, review round 1)"
NAME_REAL = "fig04_dependence_maps_ijc"
NAME_SYN = "fig04_dependence_maps_ijc_SYNTHETIC"
LOG_STEM = "97_p2_ijc_fig04_dependence_maps"
BENCH_ID = "bench_20260911_20260914_170347"
BENCH_P2 = C.BENCH + "/" + BENCH_ID + "/p2"
BENCH_MASTER = C.BENCH + "/" + BENCH_ID + "/input/p2_outlets_master_v4.csv"
PREVIEW_DIR = FI.FIGURES_IJC + "/_synthetic_previews"
WATERMARK = "SYNTHETIC TEST DATA:\nLAYOUT PREVIEW"
WATERMARK_ONE_LINE = "SYNTHETIC TEST DATA: LAYOUT PREVIEW"
GID_WATERMARK = "p2_watermark"
TABLES = ("mouth", "sea", "field")
PRIMARY = dict(config_id="S00", member="merra2", window="W1", mouth_set="set_a", level_var="S")
SEA_ORDER = FS.SEA_ORDER                                    # table labels: Black Sea, Marmara, Aegean, Mediterranean
SCOPES = SEA_ORDER + ("national",)
N_SET_A = 59                                                # spec 2.3 (Black Sea 28, Marmara 5, Aegean 10, Mediterranean 16)
ALPHA_FDR = 0.10
FORBIDDEN_PREFIXES = ("p2_p2_", "p2_p3_", "realrun_")
FORBIDDEN_WORDS_P3 = ("jrp", "copula", "return_period")
BAND_MODES = ("both", "fixed", "inner")

# ------------------------------------------------------------------------------------------------ layout (cm, from the lower left corner)
WIDTH = FI.WIDTH_FULL_CM                                    # 17.0
MAP_BOX = (25.4, 41.4, 35.55, 42.45)                        # (W, E, S, N): the 59 set A mouths lie at 26.21 to 40.96° E, 36.16 to 41.95° N;
                                                            # W below 25.5 keeps the Aegean seed of the strait check inside the map
MAP_X0 = 1.05
MAP_W = 10.30
MAP_H = round(MAP_W * (MAP_BOX[3] - MAP_BOX[2]) * MH.ASPECT / (MAP_BOX[1] - MAP_BOX[0]), 4)    # 5.72 cm at the map aspect of 39° N
MAP_B_Y0 = 1.72
TITLE_ROW = 0.70                                            # boxed letter and title above each map (Figure 3 practice)
MAP_A_Y0 = round(MAP_B_Y0 + MAP_H + TITLE_ROW, 4)
_RAW_H = MAP_A_Y0 + MAP_H + TITLE_ROW + 0.12
HEIGHT = round((math.floor(_RAW_H / 2.54 * FS.DPI) + 0.1) * 2.54 / FS.DPI, 5)      # whole pixels plus 0.1 px at 300 dpi: the frame stroke stays off the
                                                                                  # last PNG row (a height of 1,714.96 px put it there in v1)
RIGHT = 16.55                                               # right spine of (c) and (d) (16.70 in v1 put the last tick label 0.4 mm from the frame)
C_W = 3.75
C_X0 = round(RIGHT - C_W, 4)
C_Y0 = round(MAP_A_Y0 + MAP_H - C_W, 4)
C_XLABEL_SPACE = 0.80                                       # tick labels and x label under (c)
D_X0 = 12.50                                                # sub-row labels E and E_storm outside the left spine of (d)
D_Y0 = MAP_B_Y0
D_TOP = round(C_Y0 - C_XLABEL_SPACE - 0.12, 4)
CBAR = (1.35, 0.55, 3.70, 0.20)                             # colour bar axes: x0, y0, w, h
BH_KEY = (5.45, 0.16, 5.90, 1.10)                           # key of the map marks under map (b): two columns, three rows
LETTER_INSET_CM = 0.10
LABEL_GAP_MM = 1.0
MARMARA_LEADER_END = (27.62, 40.84)                         # sea point of the Sea of Marmara (as figure 2; asserted sea on the mask)
MIN_INK_GAP_MM = 1.2                                        # PNG: ink at least this far inside the inner edge of the outer frame

# ------------------------------------------------------------------------------------------------ marks
CMAP_NAME = "vik"
L_CHOICES = (1.5, 2.0, 3.0, 4.0, 6.0, 8.0)                  # colour limits 1/L to L (symmetric in log E), smallest that holds every drawn value
L_TICKS = {1.5: (1 / 1.5, 0.8, 1.0, 1.25, 1.5), 2.0: (0.5, 2 / 3, 1.0, 1.5, 2.0), 3.0: (1 / 3, 0.5, 1.0, 2.0, 3.0),
           4.0: (0.25, 0.5, 1.0, 2.0, 4.0), 6.0: (1 / 6, 1 / 3, 1.0, 3.0, 6.0), 8.0: (0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0)}
S_SIG, LW_SIG, EDGE_SIG = 22.0, 0.9, "#000000"             # BH-significant mouths: thick black ring
S_NS, LW_NS, EDGE_NS = 14.0, 0.45, "#5a5a5a"                # not significant: thin grey edge
S_NOVAL = 13.0                                              # mouth without a value (not dropped): grey open circle
S_DROP = 12.0                                               # dropped mouth: grey cross
S_TRUE_DOT = 1.6                                            # true mouth position of a moved marker (black dot)
LW_LEADER = 0.5                                             # leader of a moved marker (black)
SEPARABLE_FRAC = 0.35                                       # moved when more than this share of a marker's diameter lies under its neighbour
DISP_LEADER_VIS_PT = 1.6                                    # leader visible between the two marker edges
DISP_STEP_DEG = 5
DISP_EXTRA_PT = (0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0)
DISP_CLEAR_PT = 0.5                                         # moved marker at least this far from every other marker
DISP_LEADER_CLEAR_PT = 0.3                                  # leader at least this far from every marker except its own two
S_TAU, LW_TAU = 15.0, 0.35                                  # (c) markers
S_DOT, LW_DOT, EDGE_DOT = 5.0, 0.3, "#303030"               # (d) mouth dots (swarm)
S_POOL, LW_POOL = 14.0, 0.7                                 # (d) pooled marker: open black circle (1.6 mm across)
LW_FIXED, CAP_FIXED_MM = 0.9, 2.0                           # (d) fixed-null band: black line with end caps taller than the marker
LW_INNER, COL_INNER = 3.4, "#bdbdbd"                        # (d) inner-null band: grey bar
DRAW_ORDER = ("Black Sea", "Mediterranean", "Aegean", "Marmara")      # (c): dark to light so the light markers stay on top
MATH_TAU = "$\\mathit{\\tau}$"
NATIONAL_COLOUR = "#555555"
FS_RICH = 9.0                                               # labels that hold E_storm: the 7 pt subscript is 0.78 of the base
COLS = ["panel", "quantity", "scope", "null", "hyriv", "name", "sea", "lon", "lat", "lon_drawn", "lat_drawn", "value", "lo", "hi",
        "p_local", "bh", "unit", "flag", "drawn", "source_table", "source_columns", "synthetic_values_from_hyriv"]
# (d) vertical layout in mm
D_HEADER_TOP_MM, D_KEY_PITCH_MM, D_HEADER_BOTTOM_MM = 1.2, 2.8, 0.8
D_STRIP_MM, D_G_STRIP_MM, D_PL_MM, D_G_SW_MM, D_G_SUB_MM, D_G_SCOPE_MM = 2.8, 0.40, 0.90, 0.25, 0.80, 0.50
SWARM_GAP_MM = 0.08


# ------------------------------------------------------------------------------------------------ small helpers
def fmt3(x):
    return "nan" if x is None or not np.isfinite(x) else ("%.3f" % float(x))


TICK_TEXT = {0.125: "0.125", 1 / 6: "0.17", 0.25: "0.25", 1 / 3: "0.33", 0.5: "0.5", 1 / 1.5: "0.67", 0.8: "0.8", 1.0: "1", 1.25: "1.25",
             1.5: "1.5", 2.0: "2", 3.0: "3", 4.0: "4", 6.0: "6", 8.0: "8"}


TICK_TEXT_L8 = {0.125: "1/8", 0.25: "1/4", 0.5: "1/2"}          # L = 8: seven ticks on 3.7 to 4.05 cm; decimals below 1 would touch


def tick_label(v, L=None):
    if L is not None and L >= 8.0:
        for k_, s_ in TICK_TEXT_L8.items():
            if abs(v - k_) < 1e-9:
                return s_
    for k_, s_ in TICK_TEXT.items():
        if abs(v - k_) < 1e-9:
            return s_
    return ("%.2f" % v).rstrip("0").rstrip(".")


def pt2mm(v):
    return float(v) / 72.0 * 25.4


def assert_p2_inputs(paths):
    """Refuse an input named p2_p2_*, p2_p3_* or realrun_* (checkpoints and logs of the running computation) or a P3 table (jrp,
    copula, return period); Figure 4 reads only the P2 dependence tables of driver 79, the outlets master and the coast cache."""
    out = []
    for p in ([paths] if isinstance(paths, str) else list(paths)):
        b = os.path.basename(str(p)).lower()
        if b.startswith(FORBIDDEN_PREFIXES) or any(w in b for w in FORBIDDEN_WORDS_P3):
            raise ValueError("input not allowed for Figure 4 (checkpoint or log of the running computation, or a P3 table): %s" % p)
        out.append(str(p).replace("\\", "/"))
    return out


def table_paths(root):
    return {t: ("%s/p2_dependence_%s_v1.csv" % (root, t), "%s/p2_dependence_%s_v1_meta.json" % (root, t)) for t in TABLES}


def preflight(args):
    """Resolve the mode and the input files and check them without writing anything. Returns (ok, message, info)."""
    if args.synthetic and args.root:
        return False, "choose either --synthetic or --root, not both", None
    synthetic = bool(args.synthetic)
    root = (BENCH_P2 if synthetic else (args.root or C.TABLES)).replace("\\", "/")
    if not os.path.isabs(root):
        root = (C.P2 + "/" + root).replace("\\", "/")
    paths = table_paths(root)
    missing = [p for pair in paths.values() for p in pair if not os.path.exists(p)]
    if missing:
        return False, ("refused: %s input table(s) missing in %s: %s. Nothing was written." % (
            "synthetic bench" if synthetic else "real P2", root, ", ".join(os.path.basename(p) for p in missing))), None
    metas = {}
    for t, (csv, meta) in paths.items():
        with open(meta, encoding="utf-8") as f:
            m = json.load(f)
        metas[t] = m
        syn = bool(m.get("synthetic_input"))
        real = bool((m.get("gate") or {}).get("real"))
        if "79_p2_run_dependence" not in str(m.get("script", "")):
            return False, "refused: %s was not written by driver 79 (meta script %r). Nothing was written." % (csv, m.get("script")), None
        if synthetic and not syn:
            return False, "refused: --synthetic needs synthetic bench tables, but %s records synthetic_input false. Nothing was written." % meta, None
        if not synthetic and (syn or not real):
            return False, ("refused: real mode needs the real P2 tables, but %s records synthetic_input %s and gate.real %s. Nothing was written." % (
                meta, syn, real)), None
    extra = [C.OUTPUTS["OUTLETS_MASTER_V4"], MH.COAST_CACHE_DEFAULT]
    if synthetic and args.synthetic_layout == "bench_positions":
        extra.append(BENCH_MASTER)
    miss2 = [p for p in extra if not os.path.exists(p)]
    if miss2:
        return False, "refused: input missing: %s. Nothing was written." % ", ".join(miss2), None
    assert_p2_inputs([p for pair in paths.values() for p in pair] + extra)
    return True, "inputs present", dict(synthetic=synthetic, root=root, paths=paths, metas=metas, extra=extra)


# ------------------------------------------------------------------------------------------------ writers (P2 guard instead of the G2 guard of the batch 1 layer)
def write_values_p2(df, name, version, tables_dir, scope, definitions, inputs, gate, extra=None, float_format="%.6f"):
    """Figure values table in the form of p2_figstyle_ijc.write_values (csv plus meta with created, script, figure, version,
    journal, scope, gate, definitions, inputs with SHA-256, rows, columns, csv SHA-256), with the Figure 4 input guard: the batch 1
    guard refuses every file name that holds 'dependence', which is the input of this figure. Never overwrites (_r2, _r3 ...).
    Called only after the figure passed every layout assertion (v2, review item 6)."""
    os.makedirs(tables_dir, exist_ok=True)
    inp = dict(inputs)
    assert_p2_inputs(list(inp.values()))
    stem = "%s/p2_%s_values_v%d" % (tables_dir, name, int(version))
    p_csv, p_meta, n = stem + ".csv", stem + "_meta.json", 2
    while os.path.exists(p_csv) or os.path.exists(p_meta):
        p_csv, p_meta = "%s_r%d.csv" % (stem, n), "%s_r%d_meta.json" % (stem, n)
        n += 1
    text = df.to_csv(index=False, float_format=float_format, lineterminator="\n")
    FI.assert_text_rules([text], "values table %s" % os.path.basename(p_csv), allow_turkey=True)
    data = text.encode("utf-8")
    sha = hashlib.sha256(data).hexdigest()
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, script_version=SCRIPT_VERSION, figure=name, version=int(version),
                journal=FI.JOURNAL, scope=scope, gate=gate, definitions=definitions, inputs={k: FS.file_facts(v) for k, v in inp.items()},
                n_rows=int(len(df)), columns=list(df.columns), csv_bytes=len(data), csv_sha256=sha)
    meta.update(dict(extra or {}))
    mtxt = json.dumps(meta, indent=1, ensure_ascii=False, default=str)
    FI.assert_text_rules([mtxt], "values meta %s" % os.path.basename(p_meta), allow_turkey=True)
    with open(p_csv, "xb") as f:
        f.write(data)
    with open(p_meta, "x", encoding="utf-8") as f:
        f.write(mtxt)
    return dict(csv=p_csv.replace("\\", "/"), meta=p_meta.replace("\\", "/"), sha256=sha, n_rows=int(len(df)))


def write_notes_p2(record, drawn, data_files, counts, colours, colormaps, layout_checks, extra, values):
    """p2_figstyle_ijc.write_notes with the Figure 4 input guard (see write_values_p2); same notes format and IJC fields."""
    data_files = list(data_files) + [values["csv"]]
    assert_p2_inputs(data_files)
    FI.assert_text_rules(list(drawn), "notes (what is drawn)", allow_turkey=True)
    ex = dict(journal=FI.JOURNAL, widths_ijc_cm="8.3 single column, 17.0 full width (the style layer also accepts 12.0 cm)",
              widths_status=FI.WIDTHS_STATUS, width_this_figure="%.2f cm (%s)" % (record["width_cm"], record.get("width_label") or FI.width_label(record["width_cm"])),
              max_height_cm=FI.MAX_HEIGHT_CM, min_font_pt=FI.MIN_FONT_PT,
              font_sizes_pt="minimum %.1f, legend %.1f, base %.1f, label %.1f, panel letter %.1f; labels that hold E_storm %.1f with the subscript "
                            "at 7.0 as a separate text piece; mathtext scripts (tau, l_c) at 0.7 of the text size" % (
                  FI.FS_MIN, FI.FS_LEGEND, FI.FS_BASE, FI.FS_LABEL, FI.FS_TITLE, FS_RICH))
    s = record.get("ijc_checks")
    if s:
        ex["ijc_file_checks_at_export"] = "%d fail, %d warn, %d pass, %d info (code/88_p2_ijc_fig_checks.py)%s" % (
            s["fail"], s["warn"], s["pass"], s["info"], ("; warnings: %s" % "; ".join(s["warn_rows"][:4])) if s["warn_rows"] else "")
    ex["values_table"] = "%s (%s rows, SHA-256 %s) with meta %s" % (values["csv"], FS.fmt_thousands(values["n_rows"]), values["sha256"][:16], values["meta"])
    ex.update(dict(extra or {}))
    FI.assert_text_rules([str(v) for v in ex.values()], "notes (other)", allow_turkey=True)
    with FI.ijc_constants():
        return FS.write_notes(record, drawn, data_files=data_files, counts=counts, colours=colours, colormaps=colormaps,
                              layout_checks=layout_checks, script="%s %s" % (SCRIPT, SCRIPT_VERSION), extra=ex)


# ------------------------------------------------------------------------------------------------ inputs
def load_inputs(info, layout, log):
    """S00 rows of the mouth, sea and field tables, the mouth positions and the synthetic layout fill. Returns a dict."""
    import pandas as pd
    P = info["paths"]
    mt = pd.read_csv(P["mouth"][0], dtype={"dropped_reason": str})
    st = pd.read_csv(P["sea"][0])
    ft = pd.read_csv(P["field"][0])
    need_m = ["config_id", "member", "window", "mouth_set", "level_var", "hyriv", "river_basin_name", "sea", "block", "NJ", "N1_mean",
              "N3_mean", "N1_p", "N3_p", "N1_bh", "N3_bh", "E", "E_lo", "E_hi", "E_storm", "E_storm_lo", "E_storm_hi", "tau_raw_lc",
              "tau_adj_lc", "tau_adj_lc_lo", "tau_adj_lc_hi", "tau_adj_N1_p", "lc", "lc_unrounded", "B_null_primary", "B_boot", "screened",
              "rerun", "dropped_reason", "null_primary_kind", "null_storm_kind"]
    need_s = ["config_id", "scope", "n_mouths", "n_blocks", "n_eff", "E_pooled", "E_pooled_lo", "E_pooled_hi", "E_pooled_N1_p",
              "E_storm_pooled", "E_storm_pooled_lo", "E_storm_pooled_hi", "E_storm_pooled_N3_p", "bh_share_N1", "bh_share_N3",
              "E_pooled_inner_lo", "E_pooled_inner_hi", "E_storm_pooled_inner_lo", "E_storm_pooled_inner_hi", "tau_raw_pooled", "tau_adj_pooled"]
    need_f = ["config_id", "scope", "null", "statistic", "bh_global", "K_obs", "K_null_median", "p_field_count", "p_min_obs",
              "p_walker_ensemble", "p_walker_analytic", "walker_analytic_applicable", "m", "B"]
    for nm, df, need in (("mouth", mt, need_m), ("sea", st, need_s), ("field", ft, need_f)):
        miss = [c for c in need if c not in df.columns]
        assert not miss, "p2_dependence_%s_v1.csv lacks the columns %s" % (nm, miss)
    m = mt[mt.config_id == PRIMARY["config_id"]].copy()
    for k, v in PRIMARY.items():
        bad = m[m[k].astype(str) != v]
        assert bad.empty, "S00 rows with %s other than %s: %s" % (k, v, sorted(set(bad[k].astype(str))))
    assert (m.screened.fillna(0).astype(int) == 0).all() and (m.rerun.fillna(0).astype(int) == 0).all(), "S00 rows flagged as screen or rerun"
    assert m.hyriv.is_unique, "S00 holds a mouth twice"
    m["dropped_reason"] = m["dropped_reason"].fillna("").astype(str)
    dropped = m[m.dropped_reason.str.strip() != ""].copy()
    kept = m[m.dropped_reason.str.strip() == ""].copy()
    assert (kept.null_primary_kind.astype(str) == "N1").all() and (kept.null_storm_kind.astype(str) == "N3").all(), \
        "S00 null kinds are not N1 and N3: %s %s" % (sorted(set(kept.null_primary_kind.astype(str))), sorted(set(kept.null_storm_kind.astype(str))))
    assert set(kept.sea.astype(str)) <= set(SEA_ORDER), "unknown sea labels %s" % sorted(set(kept.sea.astype(str)))
    s = st[st.config_id == PRIMARY["config_id"]].copy()
    assert s.scope.is_unique and set(s.scope) <= set(SCOPES), "S00 sea rows are not one per scope: %s" % list(s.scope)
    f = ft[(ft.config_id == PRIMARY["config_id"]) & (ft.statistic == "NJ") & (ft["null"].isin(["N1", "N3"]))].copy()
    assert not f.duplicated(["scope", "null"]).any(), "S00 field rows for NJ are not one per scope and null"
    log("S00 rows: mouth table %d (%d kept, %d dropped), sea table %d scopes, field table %d NJ rows (N1 and N3)" % (len(m), len(kept), len(dropped), len(s), len(f)))

    master = pd.read_csv(C.OUTPUTS["OUTLETS_MASTER_V4"])
    setA = master[master.set_a_pre_g1.astype(int) == 1].copy()
    assert len(setA) == N_SET_A, "set A of the master holds %d mouths, expected %d" % (len(setA), N_SET_A)
    pos = setA.set_index("hyriv")[["lon_mouth", "lat_mouth", "sea_r2", "river_basin_name", "upland_km2"]]
    fill = None
    if not info["synthetic"]:
        allm = m.copy()
        missing = sorted(set(allm.hyriv) - set(pos.index))
        assert not missing, "S00 mouths not in set A of the master: %s" % missing[:8]
        allm["lon"] = allm.hyriv.map(pos.lon_mouth); allm["lat"] = allm.hyriv.map(pos.lat_mouth)
        allm["upland_pos"] = allm.hyriv.map(pos.upland_km2); allm["name_pos"] = allm.hyriv.map(pos.river_basin_name)
        allm["values_from"] = ""
        dif = allm[allm.sea.astype(str) != allm.hyriv.map(pos.sea_r2).astype(str)]
        assert dif.empty, "sea labels of the mouth table differ from the master at %s" % list(dif.hyriv)[:8]
        if len(allm) != N_SET_A:
            log("NOTE: the S00 mouth table holds %d set A mouths (kept and dropped), not %d" % (len(allm), N_SET_A))
    elif layout == "bench_positions":
        bm = pd.read_csv(BENCH_MASTER).set_index("hyriv")
        allm = m.copy()
        allm["lon"] = allm.hyriv.map(bm.lon_mouth); allm["lat"] = allm.hyriv.map(bm.lat_mouth)
        allm["upland_pos"] = allm.hyriv.map(bm.upland_km2) if "upland_km2" in bm.columns else 1.0
        allm["name_pos"] = allm.river_basin_name
        allm["values_from"] = allm.hyriv.astype(str)
        assert allm[["lon", "lat"]].notna().all().all(), "bench mouths without bench coordinates"
    else:
        # layout fill: the bench rows of each sea repeated in turn over the set A positions of that sea in coastline order
        rows = []
        for sea in SEA_ORDER:
            ps = setA[setA.sea_r2 == sea].copy()
            within = -ps.lon_mouth if sea == "Black Sea" else (-ps.lat_mouth if sea == "Aegean" else ps.lon_mouth)
            ps = ps.assign(_o=within.values).sort_values("_o")
            src = m[m.sea == sea].sort_values("hyriv")
            if src.empty:
                src = m.sort_values("hyriv")
            for j, (_, r) in enumerate(ps.iterrows()):
                b = src.iloc[j % len(src)].copy()
                b["values_from"] = str(int(b["hyriv"]))
                b["hyriv"] = int(r["hyriv"]); b["sea"] = sea
                b["river_basin_name"] = "%s at a set A position" % b["river_basin_name"]
                b["lon"] = float(r["lon_mouth"]); b["lat"] = float(r["lat_mouth"])
                b["upland_pos"] = float(r["upland_km2"]); b["name_pos"] = str(r["river_basin_name"])
                rows.append(b)
        allm = pd.DataFrame(rows)
        fill = dict(rule="the S00 bench rows of each sea (sorted by bench hyriv) repeated in turn over the set A positions of that sea, "
                         "sorted in coastline order (Black Sea east to west, Aegean north to south, Mediterranean and Marmara west to east)",
                    n_positions=int(len(allm)), n_bench_rows=int(len(m)),
                    bench_rows_per_sea={sea: int((m.sea == sea).sum()) for sea in SEA_ORDER},
                    positions_per_sea={sea: int((allm.sea == sea).sum()) for sea in SEA_ORDER})
        log("synthetic layout fill: %s" % fill)
    allm["dropped"] = allm.dropped_reason.fillna("").astype(str).str.strip() != ""
    allm["upland_pos"] = allm["upland_pos"].astype(float).fillna(0.0)
    return dict(mouth_all=allm, sea=s, field=f, n_rows_mouth=len(m), n_dropped=int(len(dropped)), dropped=dropped, fill=fill,
                master_path=C.OUTPUTS["OUTLETS_MASTER_V4"])


def colour_limit(vals):
    """Smallest L of L_CHOICES with every drawn ratio inside [1/L, L]; the largest choice (with extended colour bar ends) otherwise."""
    v = np.asarray([x for x in vals if x is not None and np.isfinite(x) and x > 0], float)
    mx = float(np.max(np.abs(np.log(v)))) if v.size else 0.0
    for L in L_CHOICES:
        if math.log(L) >= mx - 1e-12:
            return L, mx, False
    return L_CHOICES[-1], mx, True


def build_values(D, band_mode, log):
    """Long table of every drawn number (panels a to d), the not-drawn companions and the field test rows (panel notes). The
    columns lon_drawn, lat_drawn and flag are completed after the drawing (moved markers, points beyond the axis of (d))."""
    import pandas as pd
    rows = []
    mt_src = "p2_dependence_mouth_v1.csv"
    for _, r in D["mouth_all"].iterrows():
        base = dict(scope=r["sea"], null="", hyriv=str(int(r["hyriv"])), name=str(r["river_basin_name"]), sea=r["sea"], lon=float(r["lon"]),
                    lat=float(r["lat"]), unit="1", flag="", source_table=mt_src, synthetic_values_from_hyriv=str(r.get("values_from", "")))
        if r["dropped"]:
            rows.append(dict(base, panel="a,b", quantity="dropped_mouth", value=np.nan, lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan,
                             drawn="yes (grey cross)", source_columns="dropped_reason: %s" % r["dropped_reason"]))
            continue
        lc_flag = "lc_undefined_lag0" if not np.isfinite(float(r["lc_unrounded"])) else ""
        rows.append(dict(base, panel="a,d", quantity="E", null="N1", value=r["E"], lo=r["E_lo"], hi=r["E_hi"], p_local=r["N1_p"], bh=int(r["N1_bh"]),
                         drawn="yes (value and BH mark; band not drawn)", source_columns="E, E_lo, E_hi, N1_p, N1_bh"))
        rows.append(dict(base, panel="b,d", quantity="E_storm", null="N3", value=r["E_storm"], lo=r["E_storm_lo"], hi=r["E_storm_hi"],
                         p_local=r["N3_p"], bh=int(r["N3_bh"]), drawn="yes (value and BH mark; band not drawn)",
                         source_columns="E_storm, E_storm_lo, E_storm_hi, N3_p, N3_bh"))
        rows.append(dict(base, panel="c", quantity="tau_raw_lc", value=r["tau_raw_lc"], lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan,
                         flag=lc_flag, drawn="yes (x)", source_columns="tau_raw_lc"))
        rows.append(dict(base, panel="c", quantity="tau_adj_lc", null="N1", value=r["tau_adj_lc"], lo=r["tau_adj_lc_lo"], hi=r["tau_adj_lc_hi"],
                         p_local=r["tau_adj_N1_p"], bh=np.nan, flag=lc_flag, drawn="yes (y; band and p not drawn)",
                         source_columns="tau_adj_lc, tau_adj_lc_lo, tau_adj_lc_hi, tau_adj_N1_p"))
        rows.append(dict(base, panel="not_drawn", quantity="joint_count_NJ", value=r["NJ"], lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan,
                         unit="events", drawn="no", source_columns="NJ (T = N_J(0.95) under S00)"))
        rows.append(dict(base, panel="not_drawn", quantity="N1_mean", null="N1", value=r["N1_mean"], lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan,
                         unit="events", drawn="no", source_columns="N1_mean"))
        rows.append(dict(base, panel="not_drawn", quantity="N3_mean", null="N3", value=r["N3_mean"], lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan,
                         unit="events", drawn="no", source_columns="N3_mean"))
        rows.append(dict(base, panel="not_drawn", quantity="lc", value=r["lc"], lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan, unit="d",
                         flag=lc_flag, drawn="no", source_columns="lc (centroid lag of the adjusted tau, rounded; tau_raw_lc and tau_adj_lc are taken at it)"))
        rows.append(dict(base, panel="not_drawn", quantity="lc_unrounded", value=r["lc_unrounded"], lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan,
                         unit="d", flag=lc_flag, drawn="no (NaN: no positive adjusted tau, l_c set to 0; triangle in (c))", source_columns="lc_unrounded"))
    st_src = "p2_dependence_sea_v1.csv"
    fixed_drawn = band_mode in ("both", "fixed")
    inner_drawn = band_mode in ("both", "inner")
    for _, r in D["sea"].iterrows():
        base = dict(scope=r["scope"], hyriv="", name="", sea=r["scope"] if r["scope"] != "national" else "", lon=np.nan, lat=np.nan, bh=np.nan,
                    unit="1", flag="", source_table=st_src, synthetic_values_from_hyriv="")
        for q, nul, pcol in (("E_pooled", "N1", "E_pooled_N1_p"), ("E_storm_pooled", "N3", "E_storm_pooled_N3_p")):
            rows.append(dict(base, panel="d", quantity=q, null=nul, value=r[q], lo=r[q + "_lo"], hi=r[q + "_hi"], p_local=r[pcol],
                             drawn="yes (open marker; fixed-null band lo to hi %s)" % ("as a black capped line" if fixed_drawn else "not drawn"),
                             source_columns="%s, %s_lo, %s_hi, %s" % (q, q, q, pcol)))
            rows.append(dict(base, panel="d" if inner_drawn else "not_drawn", quantity=q + "_inner_band", null=nul, value=np.nan,
                             lo=r[q + "_inner_lo"], hi=r[q + "_inner_hi"], p_local=np.nan,
                             drawn=("yes (%s)" % ("grey bar" if band_mode == "both" else "black capped line")) if inner_drawn else "no",
                             source_columns="%s_inner_lo, %s_inner_hi" % (q, q)))
        for q, col, nul in (("bh_share_N1", "bh_share_N1", "N1"), ("bh_share_N3", "bh_share_N3", "N3"), ("n_mouths", "n_mouths", ""),
                            ("n_blocks", "n_blocks", ""), ("n_eff", "n_eff", ""), ("tau_raw_pooled", "tau_raw_pooled", ""),
                            ("tau_adj_pooled", "tau_adj_pooled", "")):
            rows.append(dict(base, panel="not_drawn", quantity=q, null=nul, value=r[col], lo=np.nan, hi=np.nan, p_local=np.nan, drawn="no",
                             source_columns=col))
    ft_src = "p2_dependence_field_v1.csv"
    for _, r in D["field"].iterrows():
        base = dict(scope=r["scope"], null=r["null"], hyriv="", name="", sea="", lon=np.nan, lat=np.nan, lo=np.nan, hi=np.nan, p_local=np.nan,
                    bh=np.nan, unit="1", flag="", drawn="no (stated in the notes)", source_table=ft_src, synthetic_values_from_hyriv="")
        for q in ("bh_global", "K_obs", "K_null_median", "p_field_count", "p_min_obs", "p_walker_ensemble", "p_walker_analytic",
                  "walker_analytic_applicable", "m", "B"):
            rows.append(dict(base, panel="notes", quantity="field_%s" % q, value=r[q], source_columns="%s (statistic NJ)" % q))
    df = pd.DataFrame(rows)
    for c in COLS:
        if c not in df.columns:
            df[c] = np.nan
    df = df[COLS]
    pooled = df[df.quantity.isin(["E_pooled", "E_storm_pooled"])]
    inner = df[df.quantity.isin(["E_pooled_inner_band", "E_storm_pooled_inner_band"])]
    drawn_ratios = list(df[df.quantity.isin(["E", "E_storm"])].value) + list(pooled.value)
    if fixed_drawn:
        drawn_ratios += list(pooled[["lo", "hi"]].to_numpy().ravel())
    if inner_drawn:
        drawn_ratios += list(inner[["lo", "hi"]].to_numpy().ravel())
    L, mx, clip = colour_limit(drawn_ratios)
    sc = dict(scope="all", null="", hyriv="", name="", sea="", lon=np.nan, lat=np.nan, lo=np.nan, hi=np.nan, p_local=np.nan, bh=np.nan, unit="1",
              flag="", source_table="", synthetic_values_from_hyriv="")
    extra_rows = [dict(sc, panel="a,b,d", quantity="colour_limit_L", value=L, drawn="yes (colour bar and (d) x axis from 1/L to L)",
                       source_columns="smallest of %s holding every drawn ratio" % (list(L_CHOICES),)),
                  dict(sc, panel="a,b,d", quantity="max_abs_log_ratio", value=mx, drawn="no", source_columns="largest |ln| of the drawn ratios")]
    ex = pd.DataFrame(extra_rows)
    for c in COLS:
        if c not in ex.columns:
            ex[c] = np.nan
    df = pd.concat([df, ex[COLS]], ignore_index=True)
    log("values: %d rows; colour limit L = %g (largest |ln ratio| %.4f%s); pooled bands drawn: %s" % (len(df), L, mx, ", clipped" if clip else "", band_mode))
    return df, dict(L=L, max_abs_log=mx, clipped=clip)


DEFINITIONS = {
    "panel": "a, b (maps), c (tau scatter), d (by sea); a,d and b,d rows are drawn in both; not_drawn rows are companions; notes rows are stated in the notes",
    "quantity E": "excess ratio against the seasonal null N1, E_i = (N_obs,i + 0.5) / (mean_b N_null,b,i + 0.5) with N_obs = T = N_J(0.95) (spec 4.3; code p2lib.inference.excess_ratio); lo and hi: 90 % water-year bootstrap band on log E with the null mean fixed (driver 79 mouth_stats)",
    "quantity E_storm": "excess ratio against the storm-scale null N3 (circular shift of H within each water year by s from [-45, -15] or [15, 45] d, one draw per replicate); same form as E",
    "bh": "1 when the mouth is significant under the Benjamini-Hochberg rule at alpha_FDR = 0.10 over all mouths of the configuration (national BH, driver 79 mouth_stats), on the local mid-p of T against the null named in column null (columns N1_bh, N3_bh); 0 otherwise",
    "p_local": "local mid-p [1 + #{b: T_b > T_obs} + 0.5 #{b: T_b = T_obs}] / (B + 1) (N1_p, N3_p; for tau_adj_lc the N1 p of the adjusted tau; for pooled rows the pooled E null p)",
    "quantity tau_raw_lc, tau_adj_lc": "Kendall tau of the 3-day block maxima of Q and H at the centroid lag l_c (rounded half away from zero), raw and on the day-of-year PIT a(t) (spec 4.1, 4.2 item 1); flag lc_undefined_lag0 where no adjusted tau is positive (lc_unrounded NaN; the code sets l_c = 0 and takes both taus at lag 0)",
    "quantity E_pooled": "pooled excess of the scope, sum_i w_i N_obs,i / sum_i w_i mean_b N_null,b,i with block weights w_i (spec form, no offset); lo and hi: fixed-null 90 % band, water-year bootstrap of log E with the null mean fixed and 0.5 added to both weighted sums (code p2lib.inference.pooled_excess_band), so the point can lie outside its band",
    "quantity E_storm_pooled": "as E_pooled against N3",
    "quantity *_inner_band": "inner-null 90 % band of the pooled E of the primary run: per bootstrap replicate the denominator is the mean of that replicate's inner null (99 replicates; N1 for E, N3 for E_storm), code p2lib.inference.pooled_excess_inner, the interval of the headline pooled E and E_storm (fix round item F8; spec 4.3 'for headline numbers')",
    "panel notes": "field tests of the statistic NJ (T) per scope and null (field table): bh_global (a; per sea: BH within the mouths of that sea), K_obs, K_null_median and p_field_count (b, inclusive ensemble form of the code), p_min_obs and p_walker_ensemble (c); p_walker_analytic is the analytic Walker LEVEL 1 - (1 - 0.05)^(1/m), not a p value",
    "lon, lat": "true mouth position (outlets master); lon_drawn, lat_drawn: centre of the drawn map marker (differs from lon, lat for moved markers, which are joined to the true position by a leader)",
    "flag": "lc_undefined_lag0 (see tau rows); beyond_axis_low or beyond_axis_high: a value of (d) outside 1/L to L drawn as a triangle at the axis end; moved_marker (map rows)",
    "synthetic_values_from_hyriv": "synthetic mode only: the bench hyriv whose S00 values are drawn at this position (layout fill); empty in real mode",
    "colour_limit_L": "the colour bar and the x axis of (d) run from 1/L to L on a log scale (vik centred on 1)",
}


# ------------------------------------------------------------------------------------------------ E and E_storm labels at 7 pt or more
PIECES_E = [("E", "it")]
PIECES_ES = [("E", "it"), ("storm", "sub")]
GID_RICH = "p2_rich_"
_RICH_N = [0]


def rich_text(fig, x_cm, y_cm, pieces, fs, ha="left", colour="#000000", zorder=3.0, rotation=0):
    """A label set from pieces (text, style) with style 'rm' (roman), 'it' (Arial italic, for E) or 'sub' (subscript): the subscript is
    drawn at max(7.0, 0.8 x fs) pt, lowered by 0.22 fs, as its own Text artist, because a mathtext subscript is drawn at 0.7 of the text
    size (4.9 pt at 7 pt), below the IJC minimum, and the five letters of 'storm' do not pass the checker's script rule (at most four
    characters). Labels that hold a subscript are set at FS_RICH (9 pt) or more, so that the subscript reads as one (review item 13).
    x_cm, y_cm: anchor in figure centimetres (y is the baseline); ha left, center or right. The pieces share one gid (GID_RICH plus a
    number) so that the text overlap test does not compare them with each other. rotation 90 sets the label upwards (y axis labels):
    x_cm is then the baseline and y_cm the anchor along it, and the subscript moves to the right. Returns the Text artists."""
    ren = fig.canvas.get_renderer()
    W, H = (float(v) * 2.54 for v in fig.get_size_inches())
    _RICH_N[0] += 1
    gid = "%s%d" % (GID_RICH, _RICH_N[0])
    fs_sub = max(FI.MIN_FONT_PT, round(0.8 * fs * 2.0) / 2.0)
    arts = []
    for txt, st in pieces:
        t = fig.text(0.0, 0.0, txt, ha="left", va="baseline", color=colour, zorder=zorder, gid=gid, rotation=rotation, rotation_mode="anchor",
                     fontsize=fs_sub if st == "sub" else fs, fontstyle="italic" if st == "it" else "normal")
        arts.append((t, st))
    ext = [t.get_window_extent(ren) for t, _ in arts]
    widths = [(e.height if rotation == 90 else e.width) / fig.dpi * 2.54 for e in ext]
    total = float(sum(widths))
    start = y_cm if rotation == 90 else x_cm
    cur = start - (total if ha == "right" else (0.5 * total if ha == "center" else 0.0))
    for (t, st), w in zip(arts, widths):
        d = 0.22 * fs / 72.0 * 2.54 if st == "sub" else 0.0
        if rotation == 90:
            t.set_position(((x_cm + d) / W, cur / H))
        else:
            t.set_position((cur / W, (y_cm - d) / H))
        cur += w
    return [t for t, _ in arts]


def baseline_for_centre(y_cm, fs):
    """Baseline that puts the cap height of an fs pt text on y_cm (Arial cap height 0.716 em)."""
    return y_cm - 0.358 * fs / 72.0 * 2.54


# ------------------------------------------------------------------------------------------------ drawing helpers
def letter(fig, ax, txt):
    """Panel letter of p2_figstyle_ijc with its box LETTER_INSET_CM inside the left and top spines, opaque fill (figure 2 practice)."""
    fig.canvas.draw()
    pos = ax.get_position()
    w_cm, h_cm = pos.width * fig.get_figwidth() * 2.54, pos.height * fig.get_figheight() * 2.54
    pad_cm = 0.25 * FI.FS_TITLE / 72.0 * 2.54
    t = FI.panel_letter(ax, txt, x=(LETTER_INSET_CM + pad_cm) / w_cm, y=1.0 - (LETTER_INSET_CM + pad_cm) / h_cm)
    t.get_bbox_patch().set_alpha(1.0)
    return t


def letter_above(fig, ax, txt, pieces, h_cm):
    """Boxed letter above the top left corner of ax with a short title beside it (Figure 3 practice, panels (i) to (l)); the title
    is set from rich pieces at FS_RICH. Returns (letter artist, title artists)."""
    t = FI.panel_letter(ax, txt, x=0.0, y=1.0 + 0.14 / h_cm)
    t.set_va("bottom")
    t.get_bbox_patch().set_alpha(1.0)
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    bb = t.get_bbox_patch().get_window_extent(ren)
    x1_cm = bb.x1 / fig.dpi * 2.54 + 0.14
    yc_cm = 0.5 * (bb.y0 + bb.y1) / fig.dpi * 2.54
    arts = rich_text(fig, x1_cm, baseline_for_centre(yc_cm, FS_RICH), pieces, FS_RICH, ha="left")
    return t, arts


def key_axes(fig, rect):
    x0, y0, w, h = rect
    ax = FI.add_axes_cm(fig, x0, y0, w, h)
    ax.set_xlim(0, w); ax.set_ylim(0, h); ax.set_axis_off()
    return ax


def watermark(fig, axes, log):
    """Large light diagonal text over every panel (figure-level artists, so the layout checks of the panels do not count them as
    data): two lines, rotated along a panel diagonal (the falling one in (c), across the 1:1 line; review item 15), sized so that the
    rotated box fills about 88 % of the panel."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    out = []
    for name, ax in axes.items():
        e = ax.get_window_extent(ren)
        ang = math.degrees(math.atan2(e.height, e.width)) * (-1.0 if name == "c" else 1.0)
        cx, cy = fig.transFigure.inverted().transform(((e.x0 + e.x1) / 2, (e.y0 + e.y1) / 2))
        t = fig.text(cx, cy, WATERMARK, ha="center", va="center", rotation=ang, rotation_mode="anchor", fontsize=10.0, color="#8c8c8c",
                     alpha=0.30, fontweight="bold", zorder=50, gid=GID_WATERMARK, linespacing=1.1, multialignment="center")
        fig.canvas.draw()
        te = t.get_window_extent(ren)
        k = min(0.88 * e.width / te.width, 0.88 * e.height / te.height)
        t.set_fontsize(float(np.clip(10.0 * k, 9.0, 30.0)))
        fig.canvas.draw()
        te = t.get_window_extent(ren)
        inside = te.x0 >= e.x0 - 0.5 and te.x1 <= e.x1 + 0.5 and te.y0 >= e.y0 - 0.5 and te.y1 <= e.y1 + 0.5
        assert inside, "watermark of panel %s runs past the panel" % name
        out.append(dict(panel=name, fontsize_pt=round(float(t.get_fontsize()), 1), angle_deg=round(ang, 1)))
    log("watermark on %d panels: %s" % (len(out), out))
    return out


# ------------------------------------------------------------------------------------------------ maps: moved markers
def river_name(v):
    """River name of the outlets master, or 'unnamed river' where the master has none."""
    return str(v) if isinstance(v, str) and v.strip() and v.strip().lower() != "nan" else "unnamed river"


def seg_dist(a, b, pts):
    """Distance from each point of pts (n x 2) to the segment a-b."""
    a = np.asarray(a, float); b = np.asarray(b, float); pts = np.asarray(pts, float).reshape(-1, 2)
    d = b - a; L2 = float(d @ d)
    if L2 <= 0:
        return np.hypot(*(pts - a).T)
    t = np.clip(((pts - a) @ d) / L2, 0.0, 1.0)
    return np.hypot(*(pts - (a + t[:, None] * d)).T)


def seg_seg_dist(a, b, c, d):
    """Smallest distance between segments a-b and c-d (no intersection test needed here beyond the end-point distances and a
    crossing test)."""
    def ccw(p, q, r):
        return (r[1] - p[1]) * (q[0] - p[0]) > (q[1] - p[1]) * (r[0] - p[0])
    a, b, c, d = (np.asarray(v, float) for v in (a, b, c, d))
    if ccw(a, c, d) != ccw(b, c, d) and ccw(a, b, c) != ccw(a, b, d):
        return 0.0
    return float(min(seg_dist(a, b, c)[0], seg_dist(a, b, d)[0], seg_dist(c, d, a)[0], seg_dist(c, d, b)[0]))


def displace_markers(fig, ax, coast, M, holes_deg, hole_segs_deg, log):
    """Drawn marker positions for the maps (review item 1, blocking). M: DataFrame of the mapped mouths (lon, lat, upland_pos,
    hyriv, name_pos, sea). All markers carry the radius q of a BH-significant marker (half the square root of S_SIG plus half LW_SIG),
    so the rule holds in (a) and (b) whatever the draw order. A pair is non-separable when more than SEPARABLE_FRAC of the diameter
    of one marker along the line of centres lies under the other: centre distance < q (2 - 2 SEPARABLE_FRAC). Mouths are visited by
    upland area (largest first); a mouth that is non-separable from an anchored one is moved beside the nearest such anchor at the
    distance 2 q + DISP_LEADER_VIS_PT (+ DISP_EXTRA_PT when no direction is free), in the free direction nearest to the natural offset
    (15 degree classes, sea preferred inside a class), clear of the map frame, the sea label boxes and the Marmara leader, at least
    DISP_CLEAR_PT from every other marker, and with its leader DISP_LEADER_CLEAR_PT from every marker except its own two. Returns
    (lon_drawn, lat_drawn, records, summary)."""
    fig.canvas.draw(); ax.apply_aspect()
    (x0, y0), (x1, y1) = ax.transData.transform([[MAP_BOX[0], MAP_BOX[2]], [MAP_BOX[1], MAP_BOX[3]]])
    to_pt = np.array([(x1 - x0) / (MAP_BOX[1] - MAP_BOX[0]), (y1 - y0) / (MAP_BOX[3] - MAP_BOX[2])]) * 72.0 / fig.dpi
    lon = M.lon.to_numpy(float); lat = M.lat.to_numpy(float)
    xy = np.column_stack([lon, lat]) * to_pt
    n = len(xy)
    q = 0.5 * math.sqrt(S_SIG) + 0.5 * LW_SIG
    thr = q * (2.0 - 2.0 * SEPARABLE_FRAC)

    def nonsep_pairs(P):
        return [(i, j) for i, j in combinations(range(n), 2) if float(np.hypot(*(P[i] - P[j]))) < thr - 1e-9]
    pairs_true = nonsep_pairs(xy)
    order = sorted(range(n), key=lambda k_: (-float(M.upland_pos.iloc[k_]), k_))
    anchored, cover_of = [], {}
    for i in order:
        cov = [j for j in anchored if float(np.hypot(*(xy[i] - xy[j]))) < thr - 1e-9]
        if cov:
            cover_of[i] = min(cov, key=lambda j: float(np.hypot(*(xy[i] - xy[j]))))
        else:
            anchored.append(i)
    holes_pt = [np.array([b[0] * to_pt[0], b[1] * to_pt[1], b[2] * to_pt[0], b[3] * to_pt[1]]) for b in holes_deg]
    segs_pt = [(np.asarray(a, float) * to_pt, np.asarray(b, float) * to_pt) for a, b in hole_segs_deg]
    xmin, xmax = MAP_BOX[0] * to_pt[0], MAP_BOX[1] * to_pt[0]
    ymin, ymax = MAP_BOX[2] * to_pt[1], MAP_BOX[3] * to_pt[1]
    draw = xy.copy()
    placed = set()
    recs = []
    for i in sorted(cover_of, key=lambda k_: order.index(k_)):
        j = cover_of[i]
        nat = xy[i] - xy[j]
        th0 = float(np.arctan2(nat[1], nat[0])) if np.hypot(*nat) > 1e-6 else 0.5 * np.pi
        others = [k_ for k_ in range(n) if k_ != i and (k_ not in cover_of or k_ in placed)]
        best, why = None, {"frame": 0, "hole": 0, "marker": 0, "leader": 0}
        for extra in DISP_EXTRA_PT:
            Dd = 2.0 * q + DISP_LEADER_VIS_PT + extra
            for deg in range(0, 360, DISP_STEP_DEG):
                th = math.radians(deg)
                p_ = xy[j] + Dd * np.array([math.cos(th), math.sin(th)])
                mrg = q + 1.0
                if not (xmin + mrg <= p_[0] <= xmax - mrg and ymin + mrg <= p_[1] <= ymax - mrg):
                    why["frame"] += 1; continue
                if any(h_[0] - mrg <= p_[0] <= h_[2] + mrg and h_[1] - mrg <= p_[1] <= h_[3] + mrg for h_ in holes_pt):
                    why["hole"] += 1; continue
                if any(seg_dist(a_, b_, p_)[0] < q + 0.8 for a_, b_ in segs_pt) or any(seg_seg_dist(xy[i], p_, a_, b_) < 0.8 for a_, b_ in segs_pt):
                    why["hole"] += 1; continue
                clr = float(np.min(np.hypot(*(draw[others] - p_).T) - 2.0 * q)) if others else np.inf
                if clr < DISP_CLEAR_PT:
                    why["marker"] += 1; continue
                ok_ = [k_ for k_ in others if k_ != j and float(np.hypot(*(draw[k_] - xy[i]))) >= q]   # a marker over the true position hides the leader start
                lclr = float(np.min(seg_dist(xy[i], p_, draw[ok_]) - q - 0.5 * LW_LEADER)) if ok_ else np.inf
                if lclr < DISP_LEADER_CLEAR_PT:
                    why["leader"] += 1; continue
                dev = abs((th - th0 + math.pi) % (2.0 * math.pi) - math.pi)
                lon_p, lat_p = p_[0] / to_pt[0], p_[1] / to_pt[1]
                land = MH.mask_fraction(coast, lon_p - 0.03, lat_p - 0.03, lon_p + 0.03, lat_p + 0.03, "land")
                key_ = (int(math.degrees(dev) // 15.0), round(float(land), 2), round(dev, 6))
                if best is None or key_ < best[0]:
                    best = (key_, p_.copy(), Dd, th, clr, lclr, land)
            if best is not None:
                break
        assert best is not None, "no position for the moved marker of %s (rejected candidates: %s)" % (M.hyriv.iloc[i], why)
        draw[i] = best[1]; placed.add(i)
        recs.append(dict(hyriv=str(M.hyriv.iloc[i]), name=river_name(M.name_pos.iloc[i]), sea=FI.sea_display(M.sea.iloc[i]),
                         beside=str(M.hyriv.iloc[j]), beside_name=river_name(M.name_pos.iloc[j]),
                         centre_distance_true_mm=round(pt2mm(np.hypot(*nat)), 2), shift_mm=round(pt2mm(np.hypot(*(best[1] - xy[i]))), 2),
                         direction_deg=int(round(math.degrees(best[3]))) % 360, clearance_mm=round(pt2mm(best[4]), 2),
                         leader_clearance_mm=round(pt2mm(best[5]), 2), on_land_share=round(float(best[6]), 2)))
    pairs_after = nonsep_pairs(draw)
    d_all = [float(np.hypot(*(draw[i] - draw[j]))) for i, j in combinations(range(n), 2)]
    summary = dict(rule="moved when more than %.0f %% of a marker's diameter along the line of centres lies under its neighbour (centre distance "
                        "below %.2f mm with the BH-significant marker radius %.2f mm for all)" % (100 * SEPARABLE_FRAC, pt2mm(thr), pt2mm(q)),
                   pairs_true=len(pairs_true), moved=len(recs), pairs_after=len(pairs_after),
                   min_centre_distance_true_mm=round(pt2mm(min(float(np.hypot(*(xy[i] - xy[j]))) for i, j in combinations(range(n), 2))), 2),
                   min_centre_distance_drawn_mm=round(pt2mm(min(d_all)), 2) if d_all else None)
    log("map markers: %s; moved: %s" % (summary, json.dumps(recs, ensure_ascii=False)))
    assert not pairs_after, "non-separable map marker pairs remain after the moves: %s" % pairs_after
    return draw[:, 0] / to_pt[0], draw[:, 1] / to_pt[1], recs, summary


def draw_map(fig, ax, vals, quantity, cmap, norm, log):
    """Markers of one map at their drawn positions (lon_drawn, lat_drawn), with the leaders and true-position dots of moved markers."""
    q = vals[vals.quantity == quantity].copy()
    fin = q[np.isfinite(q.value)]
    noval = q[~np.isfinite(q.value)]
    ns = fin[fin.bh != 1].copy(); sg = fin[fin.bh == 1].copy()
    for part in (ns, sg):
        part["_k"] = np.abs(np.log(part.value.clip(lower=1e-9)))
    ns = ns.sort_values("_k"); sg = sg.sort_values("_k")
    dr = vals[(vals.quantity == "dropped_mouth") & np.isfinite(vals.lon)]
    allm = [x for x in (q, dr) if len(x)]
    import pandas as pd
    mv = pd.concat(allm) if allm else q.iloc[0:0]
    mv = mv[(np.abs(mv.lon_drawn - mv.lon) > 1e-9) | (np.abs(mv.lat_drawn - mv.lat) > 1e-9)]
    for _, r in mv.iterrows():
        ax.plot([r.lon, r.lon_drawn], [r.lat, r.lat_drawn], color="#000000", linewidth=LW_LEADER, solid_capstyle="butt", zorder=MH.Z_DATA - 0.2)
    if len(mv):
        ax.scatter(mv.lon, mv.lat, s=S_TRUE_DOT, c="#000000", linewidths=0, zorder=MH.Z_DATA - 0.15)
    if len(ns):
        ax.scatter(ns.lon_drawn, ns.lat_drawn, s=S_NS, c=cmap(norm(ns.value.to_numpy(float))), edgecolors=EDGE_NS, linewidths=LW_NS, zorder=MH.Z_DATA)
    if len(sg):
        ax.scatter(sg.lon_drawn, sg.lat_drawn, s=S_SIG, c=cmap(norm(sg.value.to_numpy(float))), edgecolors=EDGE_SIG, linewidths=LW_SIG, zorder=MH.Z_DATA + 0.1)
    if len(noval):
        ax.scatter(noval.lon_drawn, noval.lat_drawn, s=S_NOVAL, facecolors="white", edgecolors=FI.NEUTRALS["flagged"], linewidths=0.8, zorder=MH.Z_DATA)
    if len(dr):
        ax.scatter(dr.lon_drawn, dr.lat_drawn, s=S_DROP, c=FI.NEUTRALS["reference"], marker="x", linewidths=0.8, zorder=MH.Z_DATA)
    counts = dict(n_mouths=int(len(q)), n_bh=int(len(sg)), n_not_bh=int(len(ns)), n_no_value=int(len(noval)), n_dropped=int(len(dr)),
                  n_moved=int(len(mv)), n_below_1=int((fin.value < 1).sum()), n_above_1=int((fin.value > 1).sum()),
                  clipped_low=int((fin.value < norm.vmin).sum()), clipped_high=int((fin.value > norm.vmax).sum()))
    log("map %s: %s" % (quantity, counts))
    return counts


def marker_overlaps(fig, ax, vals, quantity):
    """Pairs of mouth markers of a map whose discs overlap on the page at the drawn positions (centre distance below the sum of the
    drawn radii), and the largest share of a marker's diameter under its neighbour (information; the hard rule is SEPARABLE_FRAC)."""
    fig.canvas.draw()
    q = vals[(vals.quantity == quantity) & np.isfinite(vals.value)]
    xy = ax.transData.transform(q[["lon_drawn", "lat_drawn"]].to_numpy(float))
    rad = np.where(q.bh.to_numpy() == 1, math.sqrt(S_SIG) / 2 + LW_SIG / 2, math.sqrt(S_NS) / 2 + LW_NS / 2) * fig.dpi / 72.0
    n, dmin, share = 0, np.inf, 0.0
    for i in range(len(xy)):
        d = np.hypot(*(xy[i + 1:] - xy[i]).T)
        if d.size:
            dmin = min(dmin, float(d.min()))
            ov = rad[i] + rad[i + 1:] - d
            n += int((ov > 0).sum())
            if (ov > 0).any():
                share = max(share, float(np.max(ov / (2.0 * np.minimum(rad[i], rad[i + 1:])))))
    return dict(overlapping_pairs=n, min_centre_distance_mm=round(dmin / fig.dpi * 25.4, 2) if np.isfinite(dmin) else None,
                largest_covered_share_of_diameter=round(share, 3))


def sea_label_artist(ax, text):
    for t in ax.texts:
        if t.get_gid() == MH.GID_BASEMAP and t.get_text().replace("\n", " ") == text:
            return t
    raise KeyError(text)


LABEL_SEARCH = {                                            # this crop: text forms, preferred centre, search region (lon0, lat0, lon1, lat1),
                                                            # and the (buffer mm, sea share of the grown box) steps tried in order
    "Black Sea": dict(texts=("Black Sea",), prefer=(38.6, 41.85), region=(33.0, 41.15, 41.3, 42.42), steps=((0.8, 1.0 - 1e-9), (0.5, 1.0 - 1e-9))),
    "Aegean": dict(texts=("Aegean Sea", "Aegean\nSea"), prefer=(25.80, 38.85), region=(25.45, 35.62, 27.10, 39.95), steps=((0.0, 0.995),)),
    "Mediterranean": dict(texts=("Mediterranean Sea", "Mediterranean\nSea"), prefer=(31.2, 35.95), region=(28.6, 35.55, 36.4, 36.45),
                          steps=((0.8, 1.0 - 1e-9), (0.5, 1.0 - 1e-9), (0.3, 1.0 - 1e-9), (0.0, 0.995))),
}


def place_label_strict(fig, ax, coast, key, mouths, inset, log, step=0.05):
    """Sea label of this crop whose text box, grown by buffer_mm on every side, holds sea pixels at a share of at least need (review
    item 12: the Black Sea label touched the Sinop cape in v1), 0.15 degrees from every mouth, inside the inset box; one-line form
    first, candidates ordered by distance from the preferred centre."""
    spec = LABEL_SEARCH[key]
    W, E, S, N = inset
    px, py = spec["prefer"]
    for buffer_mm, need in spec["steps"]:
        bx = buffer_mm / 10.0 * (MAP_BOX[1] - MAP_BOX[0]) / MAP_W
        by = buffer_mm / 10.0 * (MAP_BOX[3] - MAP_BOX[2]) / MAP_H
        for text in spec["texts"]:
            t = ax.text(px, py, text, ha="center", va="center", fontsize=FI.FS_LEGEND, color=FI.NEUTRALS["sea_text"], zorder=MH.Z_SEALABEL,
                        gid=MH.GID_BASEMAP, linespacing=1.0)
            x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t)
            hw, hh = 0.5 * (x1 - x0) + 0.04, 0.5 * (y1 - y0) + 0.03
            rx0, ry0, rx1, ry1 = spec["region"]
            cands = [(float(a), float(b)) for a in np.arange(rx0 + hw, rx1 - hw + 1e-9, step) for b in np.arange(ry0 + hh, ry1 - hh + 1e-9, step)]
            cands = [(a, b) for a, b in cands if a - hw >= W and a + hw <= E and b - hh >= S and b + hh <= N]
            cands.sort(key=lambda c: (c[0] - px) ** 2 + ((c[1] - py) * MH.ASPECT) ** 2)
            for a, b in cands:
                if MH.mask_fraction(coast, a - hw - bx, b - hh - by, a + hw + bx, b + hh + by, "sea") < need:
                    continue
                dx = np.clip(np.abs(mouths[:, 0] - a) - hw, 0, None); dy = np.clip(np.abs(mouths[:, 1] - b) - hh, 0, None)
                if np.hypot(dx, dy).min() < 0.15:
                    continue
                t.set_position((a, b))
                rec = dict(placed=True, text=text.replace("\n", " "), lon=a, lat=b, on_land=False,
                           sea_fraction=MH.mask_fraction(coast, a - hw, b - hh, a + hw, b + hh, "sea"),
                           sea_fraction_buffered=MH.mask_fraction(coast, a - hw - bx, b - hh - by, a + hw + bx, b + hh + by, "sea"),
                           buffer_mm=buffer_mm, need=need, box=(a - hw, b - hh, a + hw, b + hh), moved=True)
                log("sea label %s (search of this script over %s, buffer %.1f mm, share %.3f): %s at %.2f E %.2f N, sea share %.3f, buffered %.3f" % (
                    key, spec["region"], buffer_mm, need, rec["text"], a, b, rec["sea_fraction"], rec["sea_fraction_buffered"]))
                return rec
            t.remove()
    log("sea label %s: not placed by the search of this script" % key)
    return dict(placed=False, text=None, on_land=False)


def sea_labels(fig, ax, coast, mouths, log):
    """Sea names in map (a): the Sea of Marmara by p2_map_helpers.place_sea_labels (Thracian land with a thin leader into the sea when
    no sea position exists), the other three by place_label_strict; every label at least LABEL_GAP_MM from the map spines."""
    dlon = (LABEL_GAP_MM + 0.15) / 10.0 * (MAP_BOX[1] - MAP_BOX[0]) / MAP_W       # search box inset by the spine gap (degrees)
    dlat = (LABEL_GAP_MM + 0.15) / 10.0 * (MAP_BOX[3] - MAP_BOX[2]) / MAP_H
    inset = (MAP_BOX[0] + dlon, MAP_BOX[1] - dlon, MAP_BOX[2] + dlat, MAP_BOX[3] - dlat)
    labels = FI.place_sea_labels(fig, ax, coast, which=["Marmara"], avoid=mouths, box=inset, log=log)
    for key in ("Black Sea", "Aegean", "Mediterranean"):
        labels[key] = place_label_strict(fig, ax, coast, key, mouths, inset, log)
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    axb = ax.get_window_extent(ren)
    gaps = {}
    for key, rec in labels.items():
        if not rec.get("placed"):
            continue
        t = sea_label_artist(ax, rec["text"])
        bb = t.get_window_extent(ren)
        g = min((bb.x0 - axb.x0) / mm, (axb.x1 - bb.x1) / mm, (bb.y0 - axb.y0) / mm, (axb.y1 - bb.y1) / mm)
        gaps[key] = round(float(g), 2)
        assert g >= LABEL_GAP_MM - 0.05, "sea label %s only %.2f mm from a map spine" % (key, g)
    leader = None
    mar = labels.get("Marmara", {})
    if mar.get("placed") and mar.get("on_land"):
        from matplotlib.lines import Line2D
        t = sea_label_artist(ax, mar["text"])
        x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t)
        ex, ey = MARMARA_LEADER_END
        sx, sy = 0.5 * (x0 + x1) + 0.12, y0 - 0.02
        assert MH.mask_fraction(coast, ex - 0.03, ey - 0.03, ex + 0.03, ey + 0.03, "sea") >= 1.0 - 1e-9, "leader end is not sea"
        A = np.array([sx, sy]); B = np.array([ex, ey]); d = B - A
        tt = np.clip(((mouths - A) @ d) / float(d @ d), 0.0, 1.0)
        dist = float(np.min(np.hypot(*(mouths - (A + tt[:, None] * d)).T)))
        assert dist >= 0.15, "Marmara leader passes %.3f degrees from a mouth" % dist
        ax.add_line(Line2D([sx, ex], [sy, ey], color=FI.NEUTRALS["sea_text"], linewidth=0.5, zorder=MH.Z_SEALABEL, gid=MH.GID_BASEMAP,
                           solid_capstyle="round"))
        leader = dict(start=(round(sx, 3), round(sy, 3)), end=(ex, ey), mouth_distance_deg=round(dist, 3))
    log("sea labels of (a): %s; spine gaps (mm) %s; Marmara leader %s" % (
        {k: (v.get("text"), v.get("on_land")) for k, v in labels.items()}, gaps, leader))
    return labels, gaps, leader


def draw_colourbar(fig, cmap, norm, L, clipped, lo_clip, hi_clip):
    import matplotlib as mpl
    cax = FI.add_axes_cm(fig, *CBAR)
    extend = "neither"
    if clipped:
        extend = "both" if (lo_clip and hi_clip) else ("min" if lo_clip else ("max" if hi_clip else "neither"))
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal", extend=extend)
    ticks = L_TICKS[L]
    cb.set_ticks(list(ticks)); cb.set_ticklabels([tick_label(t, L) for t in ticks])
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=FI.FS_LEGEND, length=2.2, pad=1.2, width=0.5)
    cb.outline.set_linewidth(0.5)
    cb.solids.set_rasterized(True)
    rich_text(fig, CBAR[0] + 0.5 * CBAR[2], CBAR[1] + CBAR[3] + 0.12, PIECES_E + [(" and ", "rm")] + PIECES_ES + [(", log scale", "rm")],
              FS_RICH, ha="center")
    return cb, cax, extend


def draw_bh_key(fig, n_dropped, n_noval, n_moved):
    """Key of the map marks under map (b): column 1 the BH ring (N1 in (a), N3 in (b); review item 16) and the thin edge; column 2
    the moved marker (only when markers were moved), no value and dropped mouth (only when present)."""
    ax = key_axes(fig, BH_KEY)
    h = BH_KEY[3]
    y1, y2, y3 = h - 0.22, h - 0.52, h - 0.86
    ax.scatter([0.18], [y1], s=S_SIG, facecolors="white", edgecolors=EDGE_SIG, linewidths=LW_SIG, zorder=3)
    ax.text(0.45, y1, "BH significant, FDR 0.10:", fontsize=FI.FS_LEGEND, va="center", ha="left")
    ax.text(0.45, y2, "N1 in (a), N3 in (b)", fontsize=FI.FS_LEGEND, va="center", ha="left")
    ax.scatter([0.18], [y3], s=S_NS, facecolors="white", edgecolors=EDGE_NS, linewidths=LW_NS, zorder=3)
    ax.text(0.45, y3, "Not significant", fontsize=FI.FS_LEGEND, va="center", ha="left")
    rows = ["BH significant, FDR 0.10: N1 in (a), N3 in (b)", "Not significant"]
    x2 = 3.50
    col2 = []
    if n_moved:
        col2.append(("Moved; dot at the mouth", "moved"))
    if n_noval:
        col2.append(("No value", "noval"))
    if n_dropped:
        col2.append(("Dropped mouth", "drop"))
    for (lab, kind), y in zip(col2, (y1, y2, y3)):
        if kind == "moved":
            ax.plot([x2 + 0.02, x2 + 0.36], [y - 0.05, y], color="#000000", linewidth=LW_LEADER, zorder=2)
            ax.scatter([x2 + 0.02], [y - 0.05], s=S_TRUE_DOT, c="#000000", linewidths=0, zorder=2.5)
            ax.scatter([x2 + 0.36], [y], s=S_NS, facecolors="white", edgecolors=EDGE_NS, linewidths=LW_NS, zorder=3)
            ax.text(x2 + 0.58, y, lab, fontsize=FI.FS_LEGEND, va="center", ha="left")
        elif kind == "noval":
            ax.scatter([x2 + 0.20], [y], s=S_NOVAL, facecolors="white", edgecolors=FI.NEUTRALS["flagged"], linewidths=0.8, zorder=3)
            ax.text(x2 + 0.58, y, lab, fontsize=FI.FS_LEGEND, va="center", ha="left")
        else:
            ax.scatter([x2 + 0.20], [y], s=S_DROP, c=FI.NEUTRALS["reference"], marker="x", linewidths=0.8, zorder=3)
            ax.text(x2 + 0.58, y, lab, fontsize=FI.FS_LEGEND, va="center", ha="left")
        rows.append(lab)
    return ax, rows


# ------------------------------------------------------------------------------------------------ panel (c)
def draw_tau(fig, ax, vals, log, extra_hi=0.0):
    x = vals[vals.quantity == "tau_raw_lc"].set_index("hyriv")
    y = vals[vals.quantity == "tau_adj_lc"].set_index("hyriv")
    j = x[["value", "sea", "flag"]].join(y[["value"]], rsuffix="_adj", how="inner").dropna(subset=["value", "value_adj"])
    j["flag"] = j["flag"].fillna("").astype(str)
    allv = np.r_[j.value.to_numpy(float), j.value_adj.to_numpy(float)]
    lo = math.floor((min(allv.min(), 0.0) - 0.02) / 0.05) * 0.05
    hi = math.ceil((max(allv.max(), 0.05) + 0.02) / 0.05) * 0.05 + extra_hi
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.plot([lo, hi], [lo, hi], color=FI.NEUTRALS["reference"], linewidth=0.6, linestyle=(0, (4, 2)), zorder=1.2)
    ax.axhline(0.0, color=FI.NEUTRALS["grid"], linewidth=0.5, zorder=1.0, gid=MH.GID_BASEMAP)      # reference lines, not data
    ax.axvline(0.0, color=FI.NEUTRALS["grid"], linewidth=0.5, zorder=1.0, gid=MH.GID_BASEMAP)
    n_by, n_flag = {}, {}
    for sea in DRAW_ORDER:
        s = j[j.sea == sea]
        n_by[sea] = int(len(s))
        s0, s1 = s[s.flag == ""], s[s.flag != ""]
        n_flag[sea] = int(len(s1))
        if len(s0):
            ax.scatter(s0.value, s0.value_adj, s=S_TAU, c=FI.sea_colour(sea), edgecolors="#222222", linewidths=LW_TAU, zorder=3)
        if len(s1):
            ax.scatter(s1.value, s1.value_adj, s=S_TAU * 1.25, marker="v", c=FI.sea_colour(sea), edgecolors="#222222", linewidths=LW_TAU, zorder=3.1)
    step = 0.1 if (hi - lo) > 0.25 else 0.05
    ticks = np.arange(math.ceil(lo / step) * step, hi + 1e-9, step)
    ax.set_xticks(ticks); ax.set_yticks(ticks)
    ax.set_xticklabels([("%.1f" % t if step >= 0.1 else "%.2f" % t).replace("-", "\u2212") for t in ticks])
    ax.set_yticklabels([("%.1f" % t if step >= 0.1 else "%.2f" % t).replace("-", "\u2212") for t in ticks])
    ax.set_aspect("equal", adjustable="box")
    FI.box_panel(ax)
    n_below = int((j.value_adj < j.value).sum())
    return dict(n=int(len(j)), by_sea=n_by, flagged_by_sea=n_flag, n_flagged=int(sum(n_flag.values())), lim=(lo, hi), n_adj_below_raw=n_below,
                extra_hi=extra_hi)


def art_bbox(fig, a, ren):
    """Display box of a text or of a one-point marker collection (offset plus half the marker size and edge; the window extent of a
    PathCollection with an axes-fraction offset transform is not reliable)."""
    from matplotlib.collections import PathCollection
    from matplotlib.transforms import Bbox
    if isinstance(a, PathCollection):
        off = a.get_offset_transform().transform(np.asarray(a.get_offsets(), float))
        r = (0.5 * math.sqrt(float(np.max(a.get_sizes()))) + 0.5 * float(np.max(a.get_linewidths()))) * fig.dpi / 72.0
        return Bbox([[off[:, 0].min() - r, off[:, 1].min() - r], [off[:, 0].max() + r, off[:, 1].max() + r]])
    if hasattr(a, "get_bbox_patch") and a.get_bbox_patch() is not None:
        return a.get_bbox_patch().get_window_extent(ren)
    return a.get_window_extent(ren)


def c_key(fig, ax, rows, where, log):
    """Sea key of (c) (review item 8): rows [(kind, colour, text)] with kind 'sea' (square chip) or 'flag' (triangle), placed as one
    block at where = 'upper_left' (below the letter, left-aligned) or 'lower_right' (right-aligned). Returns the artists when every
    chip and text meets no data artist (points and the 1:1 line; p2_map_helpers.data_hits) and stays inside the axes, else None
    (the artists are removed)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    axb = ax.get_window_extent(ren)
    cm = fig.dpi / 2.54
    pitch, pad = 0.30 * cm, 0.10 * cm
    lt = [t for t in ax.texts if t.get_gid() == MH.GID_LETTER]
    arts = []
    n = len(rows)
    for k, (kind, col, text) in enumerate(rows):
        if where == "upper_left":
            top = (lt[0].get_bbox_patch().get_window_extent(ren).y0 - 0.12 * cm) if lt else axb.y1 - pad
            yc = top - 0.5 * pitch - k * pitch
            xc = axb.x0 + pad + 0.07 * cm
            xt, ha = xc + 0.16 * cm, "left"
        else:
            yc = axb.y0 + pad + 0.5 * pitch + (n - 1 - k) * pitch
            xt, ha = axb.x1 - pad, "right"
            xc = None
        fx, fy = ax.transAxes.inverted().transform((xt, yc))
        t = ax.text(fx, fy, text, transform=ax.transAxes, ha=ha, va="center", fontsize=FI.FS_LEGEND, gid=MH.GID_LEGEND, zorder=6)
        if xc is None:
            fig.canvas.draw()
            e = t.get_window_extent(ren)
            xc = e.x0 - 0.16 * cm
        cx, cy = ax.transAxes.inverted().transform((xc, yc))
        ch = ax.scatter([cx], [cy], transform=ax.transAxes, marker="s" if kind == "sea" else "v", s=14.0 if kind == "sea" else S_TAU * 1.25,
                        c=col, edgecolors="#222222", linewidths=0.35, gid=MH.GID_LEGEND, zorder=6, clip_on=False)
        arts += [t, ch]
    fig.canvas.draw()
    why = None
    for a in arts:
        e = art_bbox(fig, a, ren)
        nh = MH.data_hits(ax, e, pad=1.5)
        if nh > 0:
            why = "data under %r (%d hits)" % (a.get_text() if hasattr(a, "get_text") else "chip", nh); break
        if e.x0 < axb.x0 + 1 or e.x1 > axb.x1 - 1 or e.y0 < axb.y0 + 1 or e.y1 > axb.y1 - 1:
            why = "%r outside the axes" % (a.get_text() if hasattr(a, "get_text") else "chip"); break
    if lt and why is None:
        lb = lt[0].get_bbox_patch().get_window_extent(ren)
        if any(art_bbox(fig, a, ren).overlaps(lb) for a in arts):
            why = "overlaps the letter"
    if why is not None:
        log("(c) key at %s with %d rows rejected: %s" % (where, len(rows), why))
        for a in arts:
            a.remove()
        return None
    return arts


def one_to_one_label(fig, ax, lim, avoid_artists):
    """1:1 label above the line: the first of four positions along the line whose text box meets no data artist and no key artist."""
    lo, hi = lim
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    boxes = [art_bbox(fig, a, ren) for a in avoid_artists]
    for f_ in (0.83, 0.68, 0.53, 0.38):
        t = ax.text(lo + f_ * (hi - lo), lo + (f_ + 0.14) * (hi - lo), "1:1", fontsize=FI.FS_LEGEND, ha="right", va="top",
                    color=FI.NEUTRALS["reference"], gid=MH.GID_LEGEND)
        e = t.get_window_extent(ren)
        if MH.data_hits(ax, e, pad=1.0) == 0 and not any(e.overlaps(b) for b in boxes):
            return t, f_
        t.remove()
    return None, None


PIECES_TAU_LC = [("Kendall ", "rm"), ("τ", "it"), (" at ", "rm"), ("l", "it"), ("c", "sub")]


def c_axis_labels(fig, ax):
    """Axis labels of (c), 'Raw Kendall tau at l_c' and 'Adjusted Kendall tau at l_c', set from rich pieces so that the subscript c is
    7 pt beside the 8.5 pt label (a mathtext subscript would be 5.95 pt; checker FSZ), 0.10 cm outside the tick labels."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    cm = fig.dpi / 2.54
    xb = [t.get_window_extent(ren) for t in ax.get_xticklabels() if t.get_visible() and t.get_text()]
    yb = [t.get_window_extent(ren) for t in ax.get_yticklabels() if t.get_visible() and t.get_text()]
    axb = ax.get_window_extent(ren)
    fs = FI.FS_LABEL
    y_base = min(e.y0 for e in xb) / cm - 0.10 - 0.716 * fs / 72.0 * 2.54
    rich_text(fig, 0.5 * (axb.x0 + axb.x1) / cm, y_base, [("Raw ", "rm")] + PIECES_TAU_LC, fs, ha="center")
    x_base = min(e.x0 for e in yb) / cm - 0.10 - 0.22 * fs / 72.0 * 2.54 - 0.05
    rich_text(fig, x_base, 0.5 * (axb.y0 + axb.y1) / cm, [("Adjusted ", "rm")] + PIECES_TAU_LC, fs, ha="center", rotation=90)


def build_c(fig, vals, log):
    """Panel (c) with its letter, sea key and 1:1 label: the upper limits widen (0.05 steps) until the letter and the key meet no
    data. Key candidates in order: upper left in the house sea order, upper left with the longest names on top (the empty triangle
    above the 1:1 line narrows downwards), lower right in the house sea order."""
    sea_rows = [("sea", FI.sea_colour(s), FI.sea_display(s)) for s in SEA_ORDER]
    by_len = sorted(sea_rows, key=lambda r: -len(r[2]))
    for extra_hi in (0.0, 0.05, 0.10, 0.15, 0.20):
        ax = FI.add_axes_cm(fig, C_X0, C_Y0, C_W, C_W)
        rc = draw_tau(fig, ax, vals, log, extra_hi=extra_hi)
        lt = letter(fig, ax, "(c)")
        fig.canvas.draw()
        if MH.data_hits(ax, lt.get_bbox_patch().get_window_extent(fig.canvas.get_renderer()), pad=1.0) > 0:
            ax.remove(); continue
        flag_row = [("flag", "#9a9a9a", "No adjusted \u03c4 > 0: lag 0")] if rc["n_flagged"] else []
        tries = [("upper_left", "house order", sea_rows + flag_row), ("upper_left", "longest names on top", by_len + flag_row),
                 ("lower_right", "house order", sea_rows + flag_row)]
        if flag_row:
            tries += [("upper_left", "longest names on top, flag entry lower right", by_len), ("upper_left", "house order, flag entry lower right", sea_rows)]
        key_arts, key_where = None, None
        for where, how, rows in tries:
            key_arts = c_key(fig, ax, rows, where, log)
            if key_arts is None:
                continue
            key_where = "%s, %s" % (where.replace("_", " "), how)
            if flag_row and len(rows) == len(sea_rows):
                fa = c_key(fig, ax, flag_row, "lower_right", log)
                if fa is None:
                    for a in key_arts:
                        a.remove()
                    key_arts = None
                    continue
                key_arts += fa
            break
        if key_arts is None:
            ax.remove(); continue
        t11, at11 = one_to_one_label(fig, ax, rc["lim"], key_arts + [lt])
        c_axis_labels(fig, ax)
        rc.update(ax=ax, letter=lt, key_arts=key_arts, key_where=key_where, one_to_one_text=t11, one_to_one_at=at11)
        log("(c): %d mouths %s, flagged (no positive adjusted tau) %s, limits %.2f to %.2f (headroom %.2f), adjusted below raw at %d, key %s, "
            "1:1 label at %s of the line" % (rc["n"], rc["by_sea"], rc["flagged_by_sea"], rc["lim"][0], rc["lim"][1], extra_hi,
                                             rc["n_adj_below_raw"], key_where, at11))
        return rc
    raise AssertionError("panel (c): no headroom up to 0.20 gives a letter and a sea key clear of the data")


# ------------------------------------------------------------------------------------------------ panel (d)
def swarm_greedy(x, r, gap, step=None):
    """Two-sided swarm in mm: points left to right, each at the offset of smallest magnitude that keeps it at least 2 r + gap from
    every dot placed before (exact: the forbidden offsets of a neighbour at horizontal distance dx form the interval y_k +- sqrt(need^2
    - dx^2), and the candidates are 0 and the interval ends); ties go to the positive side. step is not used (kept for the call)."""
    n = len(x); y = np.zeros(n)
    placed = []
    need = 2.0 * r + gap
    for i in np.argsort(x, kind="stable"):
        iv = []
        for k in placed:
            dx = abs(x[i] - x[k])
            if dx < need:
                h = math.sqrt(need * need - dx * dx)
                iv.append((y[k] - h, y[k] + h))
        cands = sorted({0.0} | {e + s * 1e-6 for a, b in iv for e, s in ((a, -1.0), (b, 1.0))}, key=lambda c: (abs(c), -c))
        for c in cands:
            if not any(a < c < b for a, b in iv):
                y[i] = c
                break
        placed.append(i)
    return y


def draw_by_sea(fig, ax, vals, L, band_mode, log):
    """Panel (d) (review items 2, 6, 8, 10, 13, 14): header with the letter and the key, then per scope a margin strip (square chip,
    name) and two sub-rows (E, E_storm; labels outside the left spine at FS_RICH): swarm of the mouths, below it the pooled value
    (open circle) with the bands chosen by band_mode. y in mm from the bottom of the axes."""
    from matplotlib.transforms import blended_transform_factory
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import NullLocator
    ax.set_xscale("log")
    ax.set_xlim(1.0 / L, L)
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    axb = ax.get_window_extent(ren)
    w_mm, H_mm = axb.width / fig.dpi * 25.4, axb.height / fig.dpi * 25.4
    ax.set_ylim(0.0, H_mm)
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    lnL = math.log(L)
    lo_lim, hi_lim = (1.0 / L) * 1.0001, L / 1.0001

    def xmm(v):
        return (np.log(v) + lnL) / (2.0 * lnL) * w_mm
    r_dot = pt2mm(0.5 * math.sqrt(S_DOT) + 0.5 * LW_DOT)
    # swarms
    sw, beyond = {}, []
    for scope in SEA_ORDER:
        for qm in ("E", "E_storm"):
            d = vals[(vals.quantity == qm) & (vals.sea == scope) & np.isfinite(vals.value)].copy()
            v = d.value.to_numpy(float)
            vd = np.clip(v, lo_lim, hi_lim)
            off = swarm_greedy(xmm(vd), r_dot, SWARM_GAP_MM, (2.0 * r_dot + SWARM_GAP_MM) / 3.0) if len(v) else np.zeros(0)
            sw[(scope, qm)] = dict(idx=list(d.index), v=v, vd=vd, off=off, m=float(np.max(np.abs(off))) if len(off) else 0.0, n=len(v))
            for k_, vv in zip(d.index, v):
                if vv < lo_lim or vv > hi_lim:
                    beyond.append((k_, "beyond_axis_low" if vv < lo_lim else "beyond_axis_high"))
    # key rows of the header
    key_rows = [("mouth_pooled", None)]
    if band_mode == "both":
        key_rows += [("inner_bar", "Inner-null 90 % band"), ("fixed", "Fixed-null 90 % band")]
    elif band_mode == "fixed":
        key_rows += [("fixed", "Fixed-null 90 % band")]
    else:
        key_rows += [("fixed", "Inner-null 90 % band")]
    pooled = vals[vals.quantity.isin(["E_pooled", "E_storm_pooled"])]
    inner = vals[vals.quantity.isin(["E_pooled_inner_band", "E_storm_pooled_inner_band"])]
    pv = np.r_[pooled.value.to_numpy(float), pooled.lo.to_numpy(float), pooled.hi.to_numpy(float), inner.lo.to_numpy(float), inner.hi.to_numpy(float)]
    pv = pv[np.isfinite(pv)]
    any_beyond = bool(beyond) or bool(((pv < lo_lim) | (pv > hi_lim)).any())
    if any_beyond:
        key_rows.append(("beyond", "Beyond the axis end"))
    header = D_HEADER_TOP_MM + len(key_rows) * D_KEY_PITCH_MM + D_HEADER_BOTTOM_MM
    # heights
    fixed_h = header
    for scope in SCOPES:
        fixed_h += D_STRIP_MM + D_G_STRIP_MM + D_G_SUB_MM + D_G_SCOPE_MM
        for qm in ("E", "E_storm"):
            fixed_h += 2.0 * D_PL_MM + (D_G_SW_MM if scope != "national" and sw[(scope, qm)]["n"] else 0.0)
    ms = [sw[(s, q)]["m"] for s in SEA_ORDER for q in ("E", "E_storm") if sw[(s, q)]["n"]]
    rs = [r_dot for s in SEA_ORDER for q in ("E", "E_storm") if sw[(s, q)]["n"]]
    avail = H_mm - fixed_h
    need = sum(2.0 * (m + r) for m, r in zip(ms, rs))
    k_sc = 1.0
    if need > avail:
        k_sc = (avail - 2.0 * sum(rs)) / (2.0 * sum(ms)) if sum(ms) > 0 else 1.0
        assert k_sc > 0.25, "panel (d): the swarms do not fit (compression %.2f)" % k_sc
    env = {key: (k_sc * val["m"] + r_dot if val["n"] else 0.0) for key, val in sw.items()}
    slack = max(0.0, avail - sum(2.0 * e for e in env.values()))
    extra_gap = slack / len(SCOPES)
    # vertical positions, top down
    y = H_mm - header
    lay = {}
    strips = []
    for scope in SCOPES:
        strips.append((scope, y - D_STRIP_MM, y))
        y -= D_STRIP_MM + D_G_STRIP_MM
        blocks = []
        for qm in ("E", "E_storm"):
            top = y
            e = env.get((scope, qm), 0.0) if scope != "national" else 0.0
            if e > 0:
                yc_sw = y - e
                y_line = yc_sw - e - D_G_SW_MM - D_PL_MM
            else:
                yc_sw = None
                y_line = y - D_PL_MM
            bottom = y_line - D_PL_MM
            blocks.append(dict(q=qm, top=top, bottom=bottom, y_line=y_line, yc_sw=yc_sw))
            y = bottom
            if qm == "E":
                blocks[-1]["sep"] = y - 0.5 * D_G_SUB_MM
                y -= D_G_SUB_MM
        y -= D_G_SCOPE_MM + extra_gap
        lay[scope] = blocks
    assert y >= -0.5, "panel (d): layout overruns the axes by %.2f mm" % -y
    # strips (margin strips, not data)
    heads = []
    x_chip = 1.4 / w_mm
    for scope, y0_, y1_ in strips:
        ax.add_patch(Rectangle((0.0, y0_), 1.0, y1_ - y0_, transform=tr, facecolor="#ececec", edgecolor="none", zorder=0.6, gid=MH.GID_LEGEND))
        col = FI.sea_colour(scope) if scope != "national" else NATIONAL_COLOUR
        ax.scatter([x_chip], [0.5 * (y0_ + y1_)], transform=tr, marker="s", s=12.0, c=col, edgecolors="#222222", linewidths=0.35,
                   gid=MH.GID_LEGEND, zorder=5, clip_on=False)
        heads.append(ax.text(2.6 / w_mm, 0.5 * (y0_ + y1_), "National" if scope == "national" else FI.sea_display(scope), transform=tr,
                             ha="left", va="center", fontsize=FI.FS_BASE, gid=MH.GID_LEGEND, zorder=5))
    # separators and the reference line at 1
    for scope in SCOPES:
        b = lay[scope]
        ax.plot([0.0, 1.0], [b[0]["sep"], b[0]["sep"]], transform=tr, color="#e2e2e2", linewidth=0.35, zorder=0.7, gid=MH.GID_BASEMAP)
        ax.plot([1.0, 1.0], [b[1]["bottom"] - 0.2, b[0]["top"] + 0.2], color=FI.NEUTRALS["reference"], linewidth=0.6, linestyle=(0, (1.5, 1.5)),
                zorder=1.0, gid=MH.GID_BASEMAP)
    # swarms
    flags = {}
    n_overlap_dots = 0
    for scope in SEA_ORDER:
        col = FI.sea_colour(scope)
        for blk in lay[scope]:
            s = sw[(scope, blk["q"])]
            if not s["n"]:
                continue
            yy = blk["yc_sw"] + k_sc * s["off"]
            inside = (s["v"] >= lo_lim) & (s["v"] <= hi_lim)
            if inside.any():
                ax.scatter(s["vd"][inside], yy[inside], s=S_DOT, c=col, edgecolors=EDGE_DOT, linewidths=LW_DOT, zorder=2.0)
            for mk, sel in ((">", s["v"] > hi_lim), ("<", s["v"] < lo_lim)):
                if sel.any():
                    ax.scatter(s["vd"][sel], yy[sel], s=S_DOT * 1.6, marker=mk, c=col, edgecolors=EDGE_DOT, linewidths=LW_DOT, zorder=2.0, clip_on=False)
            if k_sc < 1.0:
                xs = xmm(s["vd"]); dd = np.hypot(xs[:, None] - xs[None, :], (yy[:, None] - yy[None, :]))
                iu = np.triu_indices(len(xs), 1)
                n_overlap_dots += int((dd[iu] < 2.0 * r_dot).sum())
    for k_, fl in beyond:
        flags[k_] = fl
    # pooled values and bands
    cap = CAP_FIXED_MM
    n_narrow, n_missing, pooled_beyond, band_cut = [], [], [], []
    marker_d_mm = pt2mm(math.sqrt(S_POOL) + LW_POOL)

    def capped(lo_, hi_, yl, colr, lw):
        a, b = max(lo_, lo_lim), min(hi_, hi_lim)
        ax.plot([a, b], [yl, yl], color=colr, linewidth=lw, solid_capstyle="butt", zorder=4.2)
        for xv, cut in ((a, lo_ < lo_lim), (b, hi_ > hi_lim)):
            if cut:
                ax.scatter([xv], [yl], marker="<" if xv == a else ">", s=10.0, c=colr, linewidths=0, zorder=4.3, clip_on=False)
            else:
                ax.plot([xv, xv], [yl - 0.5 * cap, yl + 0.5 * cap], color=colr, linewidth=lw, solid_capstyle="butt", zorder=4.2)
        return (lo_ < lo_lim) or (hi_ > hi_lim)
    for scope in SCOPES:
        for blk in lay[scope]:
            qp = "E_pooled" if blk["q"] == "E" else "E_storm_pooled"
            p = vals[(vals.quantity == qp) & (vals.scope == scope)]
            pi = vals[(vals.quantity == qp + "_inner_band") & (vals.scope == scope)]
            if p.empty or not np.isfinite(p.value.iloc[0]):
                n_missing.append("%s %s value" % (scope, qp))
                continue
            v = float(p.value.iloc[0]); yl = blk["y_line"]
            lo_, hi_ = float(p.lo.iloc[0]), float(p.hi.iloc[0])
            ilo, ihi = (float(pi.lo.iloc[0]), float(pi.hi.iloc[0])) if len(pi) else (np.nan, np.nan)
            bands = []
            if band_mode == "both":
                bands = [("inner", ilo, ihi, "bar"), ("fixed", lo_, hi_, "capped")]
            elif band_mode == "fixed":
                bands = [("fixed", lo_, hi_, "capped")]
            else:
                bands = [("inner", ilo, ihi, "capped")]
            for nm, a, b, style in bands:
                if not (np.isfinite(a) and np.isfinite(b)):
                    n_missing.append("%s %s %s band" % (scope, qp, nm)); continue
                if abs(xmm(max(min(b, hi_lim), lo_lim)) - xmm(max(min(a, hi_lim), lo_lim))) < marker_d_mm:
                    n_narrow.append("%s %s %s" % (scope, qp, nm))
                if style == "bar":
                    ax.plot([max(a, lo_lim), min(b, hi_lim)], [yl, yl], color=COL_INNER, linewidth=LW_INNER, solid_capstyle="butt", zorder=3.0)
                    if a < lo_lim or b > hi_lim:
                        band_cut.append("%s %s %s" % (scope, qp, nm))
                else:
                    if capped(a, b, yl, "#111111", LW_FIXED):
                        band_cut.append("%s %s %s" % (scope, qp, nm))
            vd = min(max(v, lo_lim), hi_lim)
            mk = "o" if lo_lim <= v <= hi_lim else (">" if v > hi_lim else "<")
            if mk != "o":
                pooled_beyond.append("%s %s" % (scope, qp))
            ax.scatter([vd], [yl], s=S_POOL, marker=mk, facecolors="none", edgecolors="#111111", linewidths=LW_POOL, zorder=4.0, clip_on=False)
    # header key (inside (d), beside the letter; Figure 1 practice)
    lt = letter(fig, ax, "(d)")
    fig.canvas.draw()
    lb = lt.get_bbox_patch().get_window_extent(ren)
    kx = (lb.x1 - axb.x0) / axb.width + 1.4 / w_mm
    key_texts = []
    for k, (kind, text) in enumerate(key_rows):
        yk = H_mm - D_HEADER_TOP_MM - (k + 0.5) * D_KEY_PITCH_MM
        g0, g1 = kx, kx + 4.6 / w_mm
        if kind == "mouth_pooled":
            ax.scatter([kx + 0.8 / w_mm], [yk], transform=tr, s=S_DOT, c="#9a9a9a", edgecolors=EDGE_DOT, linewidths=LW_DOT, gid=MH.GID_LEGEND, zorder=5)
            key_texts.append(ax.text(kx + 2.0 / w_mm, yk, "Mouth", transform=tr, ha="left", va="center", fontsize=FI.FS_LEGEND, gid=MH.GID_LEGEND))
            x2 = kx + 11.5 / w_mm
            ax.scatter([x2 + 0.8 / w_mm], [yk], transform=tr, s=S_POOL, facecolors="none", edgecolors="#111111", linewidths=LW_POOL, gid=MH.GID_LEGEND, zorder=5)
            key_texts.append(ax.text(x2 + 2.2 / w_mm, yk, "Pooled", transform=tr, ha="left", va="center", fontsize=FI.FS_LEGEND, gid=MH.GID_LEGEND))
            continue
        if kind == "inner_bar":
            ax.plot([g0, g1], [yk, yk], transform=tr, color=COL_INNER, linewidth=LW_INNER, solid_capstyle="butt", gid=MH.GID_LEGEND, zorder=5)
        elif kind == "fixed":
            ax.plot([g0, g1], [yk, yk], transform=tr, color="#111111", linewidth=LW_FIXED, solid_capstyle="butt", gid=MH.GID_LEGEND, zorder=5)
            for gx in (g0, g1):
                ax.plot([gx, gx], [yk - 0.5 * cap, yk + 0.5 * cap], transform=tr, color="#111111", linewidth=LW_FIXED, solid_capstyle="butt",
                        gid=MH.GID_LEGEND, zorder=5)
        else:
            ax.scatter([kx + 2.3 / w_mm], [yk], transform=tr, marker=">", s=S_DOT * 1.6, c="#9a9a9a", edgecolors=EDGE_DOT, linewidths=LW_DOT,
                       gid=MH.GID_LEGEND, zorder=5)
        key_texts.append(ax.text(g1 + 1.4 / w_mm, yk, text, transform=tr, ha="left", va="center", fontsize=FI.FS_LEGEND, gid=MH.GID_LEGEND))
    # axis, sub-row labels, x label
    ticks = L_TICKS[L]
    ax.set_xticks(list(ticks)); ax.set_xticklabels([tick_label(t, L) for t in ticks])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.tick_params(axis="y", left=False, labelleft=False)
    sub_labels = []
    for scope in SCOPES:
        for blk in lay[scope]:
            yc = 0.5 * (blk["top"] + blk["bottom"])
            sub_labels.append(rich_text(fig, D_X0 - 0.10, baseline_for_centre(D_Y0 + yc / 10.0, FS_RICH), PIECES_E if blk["q"] == "E" else PIECES_ES,
                                        FS_RICH, ha="right"))
    rich_text(fig, D_X0 + 0.5 * (RIGHT - D_X0), D_Y0 - 0.66, PIECES_E + [(" and ", "rm")] + PIECES_ES + [(", log scale", "rm")], FS_RICH, ha="center")
    FI.box_panel(ax)
    rec = dict(heads=heads, key_texts=key_texts, letter=lt, key_rows=[r[1] or "Mouth, Pooled" for r in key_rows], swarm_compression=round(k_sc, 3),
               dots_overlapping_after_compression=n_overlap_dots, swarm_half_mm={"%s %s" % k: round(v, 2) for k, v in env.items()},
               slack_mm=round(slack, 2), header_mm=round(header, 2), bands_narrower_than_marker=n_narrow, missing=n_missing,
               pooled_beyond_axis=pooled_beyond, bands_cut_at_axis=band_cut, flags=flags, n_dots={"%s %s" % k: v["n"] for k, v in sw.items()},
               marker_diameter_mm=round(marker_d_mm, 2), H_mm=round(H_mm, 2), w_mm=round(w_mm, 2))
    log("(d): %s" % {k: v for k, v in rec.items() if k not in ("heads", "key_texts", "letter", "flags")})
    return rec


# ------------------------------------------------------------------------------------------------ checks
def no_text_overlap(fig, log, pad_px=1.0):
    """No two drawn texts of the figure overlap (the watermark excepted); returns counts for the notes."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    items = []
    for t in MH.live_texts(fig):
        if t.get_gid() == GID_WATERMARK:
            continue
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue
        dy = 0.12 * e.height
        g = t.get_gid() if (t.get_gid() or "").startswith(GID_RICH) else None
        items.append((t.get_text().replace("\n", " "), (e.x0 + 0.5, e.y0 + dy, e.x1 - 0.5, e.y1 - dy), g))
    bad = []
    for i in range(len(items)):
        for k in range(i + 1, len(items)):
            a, b = items[i][1], items[k][1]
            if items[i][2] is not None and items[i][2] == items[k][2]:
                continue
            if a[0] < b[2] + pad_px and b[0] < a[2] + pad_px and a[1] < b[3] + pad_px and b[1] < a[3] + pad_px:
                bad.append((items[i][0], items[k][0]))
    log("text overlap test: %d texts, %d overlapping pairs%s" % (len(items), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("overlapping texts: %s" % bad[:8])
    return dict(n_texts=len(items), n_overlaps=0)


def tick_label_gaps(fig, axes, log, min_mm=0.6):
    """Horizontal gap between neighbouring x tick labels of the colour bar and of (d) (the overlap test tolerates touching texts)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    out = {}
    for nm, ax in axes.items():
        e = sorted([t.get_window_extent(ren) for t in ax.get_xticklabels() if t.get_visible() and t.get_text()], key=lambda b: b.x0)
        g = min((b.x0 - a.x1) / mm for a, b in zip(e[:-1], e[1:])) if len(e) > 1 else None
        out[nm] = round(float(g), 2) if g is not None else None
        assert g is None or g >= min_mm, "x tick labels of %s only %.2f mm apart" % (nm, g)
    log("x tick label gaps (mm): %s" % out)
    return out


def texts_clear_of_data(fig, ax, texts, name, log):
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    out = {}
    for t in texts:
        out[t.get_text()] = MH.data_hits(ax, t.get_window_extent(ren), pad=1.0)
    for t in [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LETTER]:
        out["letter " + t.get_text()] = MH.data_hits(ax, t.get_bbox_patch().get_window_extent(ren), pad=1.0)
    log("panel %s texts against data: %s" % (name, out))
    bad = {k: v for k, v in out.items() if v}
    if bad:
        raise AssertionError("panel %s: text over data %s" % (name, bad))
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
            assert gl >= 0.5 and gt >= 0.5, "letter %s too close to the spines" % t.get_text()
    log("letter boxes inside the spines: %s" % out)
    return out


def letters_above_clear(fig, letters_titles, all_axes, log):
    """Letters above the maps and their titles: clear of every axes (the map below them included) by at least 0.3 mm."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    out = {}
    for lt, arts in letters_titles:
        boxes = [lt.get_bbox_patch().get_window_extent(ren)] + [a.get_window_extent(ren) for a in arts]
        gaps = []
        for ax in all_axes:
            e = ax.get_window_extent(ren)
            for b in boxes:
                ov_x = b.x1 > e.x0 and b.x0 < e.x1
                if ov_x:
                    gaps.append(min(abs(b.y0 - e.y1), abs(e.y0 - b.y1)) / mm if not (b.y1 > e.y0 and b.y0 < e.y1) else -1.0)
        g = min(gaps) if gaps else None
        out[lt.get_text()] = round(float(g), 2) if g is not None else None
        assert g is None or g >= 0.3, "letter %s or its title lies on a panel (gap %.2f mm)" % (lt.get_text(), g)
    log("letters above the maps, vertical gap to the nearest panel (mm): %s" % out)
    return out


def png_ink_margins(png, log):
    """Gap between the inner edge of the outer frame stroke and the nearest ink (any channel below 245) on each side of the PNG,
    in mm (review item 11; the text-extent check of p2_map_helpers measures from the figure edge)."""
    from PIL import Image
    with Image.open(png) as im:
        a = np.asarray(im.convert("RGB"), dtype=np.int16)
    H, W, _ = a.shape
    dark = a.sum(axis=2) < 3 * 110
    ink = (a < 245).any(axis=2)

    def stroke(line_dark, line_ink):
        """end of the first dark run from the edge, then past its antialiased fringe (at most 3 px of light ink)."""
        k = 0
        while k < len(line_dark) and not line_dark[k]:
            k += 1
        s0 = k
        while k < len(line_dark) and line_dark[k]:
            k += 1
        f = 0
        while k < len(line_ink) and line_ink[k] and f < 3:
            k += 1; f += 1
        return s0, k
    mid_r, mid_c = H // 2, W // 2
    _, left = stroke(dark[mid_r, :], ink[mid_r, :])
    _, top = stroke(dark[:, mid_c], ink[:, mid_c])
    _, right_ = stroke(dark[mid_r, ::-1], ink[mid_r, ::-1])
    _, bottom_ = stroke(dark[::-1, mid_c], ink[::-1, mid_c])
    inner = ink[top:H - bottom_, left:W - right_]
    rows = np.flatnonzero(inner.any(axis=1)); cols = np.flatnonzero(inner.any(axis=0))
    px_mm = 25.4 / FS.DPI
    out = dict(left=round(cols[0] * px_mm, 2), right=round((inner.shape[1] - 1 - cols[-1]) * px_mm, 2),
               top=round(rows[0] * px_mm, 2), bottom=round((inner.shape[0] - 1 - rows[-1]) * px_mm, 2),
               frame_stroke_px=dict(left=left, right=right_, top=top, bottom=bottom_))
    log("PNG ink gaps inside the outer frame (mm): %s" % out)
    small = {k: v for k, v in out.items() if k != "frame_stroke_px" and v < MIN_INK_GAP_MM}
    assert not small, "ink closer than %.1f mm to the outer frame: %s" % (MIN_INK_GAP_MM, small)
    return out


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study IJC figure 4: dependence beyond the seasonal cycle per mouth (17.0 cm)")
    ap.add_argument("--root", default=None, help="folder of the real P2 tables (default tables); real mode only")
    ap.add_argument("--synthetic", action="store_true", help="read the synthetic bench tables and write a watermarked layout preview into figures/IJC/_synthetic_previews only")
    ap.add_argument("--synthetic-layout", choices=("set_a_positions", "bench_positions"), default="set_a_positions",
                    help="synthetic mode: draw the bench rows on the 59 set A positions (default) or at the bench coordinates")
    ap.add_argument("--pooled-band", choices=BAND_MODES, default="both",
                    help="90 %% bands of the pooled E drawn in (d): both (inner-null grey bar and fixed-null capped line; default), fixed or inner")
    args = ap.parse_args(argv)
    ok, msg, info = preflight(args)
    if not ok:
        print("%s: %s" % (SCRIPT, msg), flush=True)
        return 2
    synthetic = info["synthetic"]
    band_mode = args.pooled_band
    name = NAME_SYN if synthetic else NAME_REAL
    out_syn = PREVIEW_DIR
    if synthetic:
        os.makedirs(out_syn, exist_ok=True)
        figures_dir = values_dir = checks_dir = out_syn
    else:
        FI.ensure_dirs()
        figures_dir, values_dir, checks_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC, C.REVIEW
    k = FI.next_version(name, figures_dir=figures_dir)
    log = C.logger("%s/%s_v%d.log" % (out_syn, NAME_SYN, k)) if synthetic else FI.logger(LOG_STEM)
    T0 = time.time()
    log("=== %s %s (%s); mode %s; tables from %s; figure %s v%d in %s; pooled bands %s" % (SCRIPT, SCRIPT_VERSION, " ".join(sys.argv[1:]),
        "SYNTHETIC layout preview" if synthetic else "real", info["root"], name, k, figures_dir, band_mode))
    if synthetic:
        log("SYNTHETIC TEST DATA: every number drawn comes from the synthetic bench %s; nothing here is a result" % BENCH_ID)

    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    D = load_inputs(info, args.synthetic_layout, log)
    df, scale = build_values(D, band_mode, log)
    text0 = df.to_csv(index=False, float_format="%.6f", lineterminator="\n")          # the drawn numbers are the numbers the values table holds
    vals = pd.read_csv(io.StringIO(text0), dtype={"hyriv": str, "synthetic_values_from_hyriv": str, "flag": str}, keep_default_na=True)
    for c in ("hyriv", "sea", "scope", "flag"):
        vals[c] = vals[c].fillna("")
    assert len(vals) == len(df)
    L = float(vals[vals.quantity == "colour_limit_L"].value.iloc[0])
    inputs = {"mouth_table": info["paths"]["mouth"][0], "sea_table": info["paths"]["sea"][0], "field_table": info["paths"]["field"][0],
              "outlets_master_v4": D["master_path"], "coast_cache": MH.COAST_CACHE_DEFAULT}
    if synthetic and args.synthetic_layout == "bench_positions":
        inputs["bench_master"] = BENCH_MASTER
    for t in TABLES:
        inputs["%s_meta" % t] = info["paths"][t][1]

    # figure
    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT)
    ax_a = FI.add_axes_cm(fig, MAP_X0, MAP_A_Y0, MAP_W, MAP_H)
    ax_b = FI.add_axes_cm(fig, MAP_X0, MAP_B_Y0, MAP_W, MAP_H)
    ax_d = FI.add_axes_cm(fig, D_X0, D_Y0, RIGHT - D_X0, D_TOP - D_Y0)
    cmap = FI.cmap(CMAP_NAME)
    norm = LogNorm(vmin=1.0 / L, vmax=L)
    assert os.path.exists(MH.COAST_CACHE_DEFAULT), "coast cache missing (it would be built and written)"
    coast = MH.load_coast(log=log)
    base_a = FI.draw_basemap(ax_a, coast, box=MAP_BOX, xtick_step=2, ytick_step=1, log=log)
    ax_a.tick_params(labelbottom=False)
    base_b = FI.draw_basemap(ax_b, coast, box=MAP_BOX, xtick_step=2, ytick_step=1, log=log)
    # mapped mouths (kept and dropped), sea labels, moved markers
    Mq = D["mouth_all"].reset_index(drop=True)
    mouths_xy = Mq[["lon", "lat"]].to_numpy(float)
    labels, label_gaps, leader = sea_labels(fig, ax_a, coast, mouths_xy, log)
    holes = [v["box"] for v in labels.values() if v.get("placed")]
    segs = [(leader["start"], leader["end"])] if leader else []
    lon_d, lat_d, moved, disp_sum = displace_markers(fig, ax_a, coast, Mq, holes, segs, log)
    pos_d = {str(int(h)): (float(x), float(y)) for h, x, y in zip(Mq.hyriv, lon_d, lat_d)}
    mapped = vals.quantity.isin(["E", "E_storm", "dropped_mouth"])
    vals.loc[mapped, "lon_drawn"] = [pos_d[h][0] for h in vals.loc[mapped, "hyriv"]]
    vals.loc[mapped, "lat_drawn"] = [pos_d[h][1] for h in vals.loc[mapped, "hyriv"]]
    moved_ids = {r["hyriv"] for r in moved}
    vals.loc[mapped & vals.hyriv.isin(moved_ids), "flag"] = "moved_marker"
    cnt_a = draw_map(fig, ax_a, vals, "E", cmap, norm, log)
    cnt_b = draw_map(fig, ax_b, vals, "E_storm", cmap, norm, log)
    lt_a = letter_above(fig, ax_a, "(a)", PIECES_E + [(", seasonal null N1", "rm")], MAP_H)
    lt_b = letter_above(fig, ax_b, "(b)", PIECES_ES + [(", storm-scale null N3", "rm")], MAP_H)
    lo_clip = cnt_a["clipped_low"] + cnt_b["clipped_low"] > 0
    hi_clip = cnt_a["clipped_high"] + cnt_b["clipped_high"] > 0
    cb, cax, extend = draw_colourbar(fig, cmap, norm, L, scale["clipped"], lo_clip, hi_clip)
    ax_key, key_rows = draw_bh_key(fig, cnt_a["n_dropped"], max(cnt_a["n_no_value"], cnt_b["n_no_value"]), len(moved))
    rc = build_c(fig, vals, log)
    ax_c = rc["ax"]
    rd = draw_by_sea(fig, ax_d, vals, L, band_mode, log)
    for k_, fl in rd["flags"].items():
        vals.loc[k_, "flag"] = fl
    rast = [MH.rasterise_dense(ax_a), MH.rasterise_dense(ax_b)]
    wm = watermark(fig, {"a": ax_a, "b": ax_b, "c": ax_c, "d": ax_d}, log) if synthetic else []
    FI.outer_frame(fig)
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = no_text_overlap(fig, log)
    c_texts = [t_ for t_ in [rc["one_to_one_text"]] if t_ is not None] + [a for a in rc["key_arts"] if hasattr(a, "get_text")]
    tx_c = texts_clear_of_data(fig, ax_c, c_texts, "c", log)
    tx_d = texts_clear_of_data(fig, ax_d, rd["heads"] + rd["key_texts"], "d", log)
    margins = letter_margins(fig, [ax_c, ax_d], log)
    tick_gaps = tick_label_gaps(fig, {"colour bar": cax, "d": ax_d}, log)
    above = letters_above_clear(fig, [lt_a, lt_b], [ax_a, ax_b, ax_c, ax_d], log)
    ovl = {"a": marker_overlaps(fig, ax_a, vals, "E"), "b": marker_overlaps(fig, ax_b, vals, "E_storm")}
    log("marker overlaps on the page at the drawn positions: %s" % ovl)
    checks_a = MH.check_layout(fig, ax_a, {}, coast, log=log)
    checks_b = MH.check_layout(fig, ax_b, {}, coast, log=log)
    MH.assert_layout_ok(checks_a); MH.assert_layout_ok(checks_b)
    checks = dict(legends={}, letters=dict(checks_a["letters"], **checks_b["letters"]), sea_labels=labels,
                  legend_artists=dict(n=0, n_outside=0, n_text_overlaps=0, ok=True))
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, expect_width_cm=WIDTH, metadata=dict(Author="Anonymous"))
    assert rec["version"] == k, (rec["version"], k)
    for key_ in ("png", "pdf", "notes"):
        rec[key_] = rec[key_].replace("\\", "/")
    plt.close(fig)
    ink = png_ink_margins(rec["png"], log)

    # values table, written only now (review item 6)
    df_out = vals[COLS].copy()
    gate = ("SYNTHETIC TEST DATA (bench %s, driver 79 v4 synthetic input): layout preview only, no result" % BENCH_ID) if synthetic else \
           "P2 result tables of driver 79 (real run); the framing decision at gate G2 is the author's"
    scope = ("per-mouth E, E_storm (with BH marks, true and drawn map positions), raw and adjusted Kendall tau at l_c, pooled E and E_storm by "
             "sea with their 90 %% bands (%s), companions not drawn, and the field tests of NJ, at configuration S00 (MERRA-2, W1, set A, P1 "
             "station, level S, p 0.95)%s" % (band_mode, "; SYNTHETIC TEST DATA, layout fill %s" % args.synthetic_layout if synthetic else ""))
    vals_rec = write_values_p2(df_out, name, k, values_dir, scope, DEFINITIONS, inputs, gate,
                               extra=dict(mode="synthetic" if synthetic else "real", synthetic_layout=args.synthetic_layout if synthetic else None,
                                          layout_fill=D["fill"], pooled_band=band_mode,
                                          colour_scale=dict(cmap=CMAP_NAME, norm="log, symmetric about 1", L=scale["L"],
                                                            ticks=list(L_TICKS[scale["L"]]), clipped=scale["clipped"]),
                                          moved_markers=moved, moved_marker_rule=disp_sum,
                                          primary=PRIMARY, n_rows_mouth_s00=D["n_rows_mouth"], n_dropped=D["n_dropped"],
                                          spec="design_spec_paper2_2026-09-11_r10.md: retarget and page decision sections, 2.3, 2.4, 4.1 to 4.3, 6, 8"))
    log("wrote %s (%s rows, SHA-256 %s) and %s" % (vals_rec["csv"], FS.fmt_thousands(vals_rec["n_rows"]), vals_rec["sha256"][:16], vals_rec["meta"]))

    # notes (facts only; no caption, no interpretation)
    f = D["field"]

    def fld(scope_, null_):
        r = f[(f.scope == scope_) & (f["null"] == null_)]
        if r.empty:
            return "no row"
        r = r.iloc[0]
        bh_scope = "BH over all mouths of S00, the same national BH as the map rings" if scope_ == "national" else \
                   "BH within the mouths of this sea only, not the national BH of the map rings"
        return ("BH global decision %s (%s: at least one mouth significant at alpha_FDR 0.10: %s); count test K_obs %s, median K of the null %s, "
                "p_field_count %s (inclusive ensemble form); Walker minimum-p test: smallest local p %s, p_walker_ensemble %s; analytic Walker "
                "level %s (a level, not a p value; applicable %s); number of mouths m %s, B %s" % (
                    int(r.bh_global), bh_scope, "yes" if int(r.bh_global) == 1 else "no", int(r.K_obs), fmt3(r.K_null_median), fmt3(r.p_field_count),
                    fmt3(r.p_min_obs), fmt3(r.p_walker_ensemble), "%.6f" % r.p_walker_analytic, bool(int(r.walker_analytic_applicable)),
                    int(r.m), FS.fmt_thousands(r.B)))
    pooled = vals[vals.quantity.isin(["E_pooled", "E_storm_pooled"])]
    inner = vals[vals.quantity.isin(["E_pooled_inner_band", "E_storm_pooled_inner_band"])].set_index(["scope", "quantity"])
    pooled_txt = "; ".join("%s %s %s (fixed-null 90 %% band %s to %s; inner-null 90 %% band %s to %s)" % (
        ("national" if r.scope == "national" else FI.sea_display(r.scope)), r.quantity, fmt3(r.value), fmt3(r.lo), fmt3(r.hi),
        fmt3(inner.loc[(r.scope, r.quantity + "_inner_band"), "lo"]), fmt3(inner.loc[(r.scope, r.quantity + "_inner_band"), "hi"]))
        for _, r in pooled.iterrows())
    n_map = cnt_a["n_mouths"]
    band_txt = {"both": "the inner-null 90 % band (E_pooled_inner_lo to E_pooled_inner_hi; the headline interval of the code, item F8, and of "
                        "spec 4.3 'for headline numbers') as a grey bar under the marker and the fixed-null 90 % band (E_pooled_lo to "
                        "E_pooled_hi; the band spec 4.3 states for pooled E) as a black line with end caps above the marker",
                "fixed": "the fixed-null 90 % band (E_pooled_lo to E_pooled_hi) as a black line with end caps above the marker; the inner-null "
                         "band is not drawn (values table)",
                "inner": "the inner-null 90 % band (E_pooled_inner_lo to E_pooled_inner_hi) as a black line with end caps above the marker; the "
                         "fixed-null band is not drawn (values table)"}[band_mode]
    moved_txt = "; ".join("%s (hyriv %s, %s) beside %s (hyriv %s), %.2f mm apart at the true positions, shifted %.2f mm towards %d degrees, "
                          "%.2f mm from the nearest other marker" % (r["name"], r["hyriv"], r["sea"], r["beside_name"], r["beside"],
                                                                     r["centre_distance_true_mm"], r["shift_mm"], r["direction_deg"], r["clearance_mm"])
                          for r in moved) or "none"
    syn_line = ("SYNTHETIC TEST DATA: layout preview only. Every drawn number comes from the synthetic bench %s (driver 79 v4, synthetic "
                "input); %s. The watermark 'SYNTHETIC TEST DATA: LAYOUT PREVIEW' covers every panel. No number here is a result. Because the "
                "positions repeat 15 bench rows, identical values stack in the swarms of (d) and coincide in (c); the pooled values of (d) come "
                "from the bench sea table over its 15 mouths, not from the dots." % (
                    BENCH_ID, ("the 15 bench rows of S00 are repeated over the %d set A positions of the outlets master, sea by sea in coastline "
                               "order (values table column synthetic_values_from_hyriv)" % n_map) if args.synthetic_layout == "set_a_positions"
                    else "the 15 bench mouths are drawn at the synthetic coordinates of the bench master table")) if synthetic else None
    drawn = ([syn_line] if syn_line else []) + [
        "Layout: 17.0 x %.2f cm; maps (a) and (b) on the left (%.2f x %.2f cm each, box %.2f to %.2f° E, %.2f to %.2f° N, aspect at 39° N), "
        "each with its boxed letter and a short title above the top left corner (Figure 3 practice); (c) top right (%.2f cm square); (d) "
        "bottom right (%.2f x %.2f cm) with its key inside, beside its letter; colour bar and map key under map (b), outside the map frames; "
        "outer frame; boxed panels; letters of (c) and (d) 1 mm inside the spines, opaque boxes." % (
            HEIGHT, MAP_W, MAP_H, MAP_BOX[0], MAP_BOX[1], MAP_BOX[2], MAP_BOX[3], C_W, RIGHT - D_X0, D_TOP - D_Y0),
        "(a) map of E (column E of %s, configuration S00: MERRA-2, W1, set A, P1 station, level S, p 0.95), the excess ratio of the joint "
        "count T = N_J(0.95) against the seasonal null N1, E = (N_obs + 0.5) / (mean N1 + 0.5), at %d mouths; title 'E, seasonal null N1'; "
        "colour: Scientific colour map vik on a log scale from 1/L to L with L = %g (centred on 1, where N_obs + 0.5 equals the null mean "
        "+ 0.5); thick black ring (%.1f pt edge, marker %.0f pt squared): BH significant under N1 (column N1_bh: Benjamini-Hochberg at "
        "alpha_FDR 0.10 on the local mid-p N1_p over all mouths of S00, national), %d mouths; thin grey edge (%.2f pt, %.0f pt squared): "
        "not significant, %d mouths; bands E_lo and E_hi not drawn (values table)." % (
            os.path.basename(info["paths"]["mouth"][0]), n_map, L, LW_SIG, S_SIG, cnt_a["n_bh"], LW_NS, S_NS, cnt_a["n_not_bh"]),
        "(b) the same map for E_storm (column E_storm), the excess ratio against the storm-scale null N3 (circular shift of H within each "
        "water year by 15 to 45 d either way, one draw per replicate), title 'E_storm, storm-scale null N3', same colour scale; BH marks "
        "from N3_bh (national BH): %d significant, %d not." % (cnt_b["n_bh"], cnt_b["n_not_bh"]),
        "Moved map markers (review round 1, blocking item): %s. %d pairs at the true positions, %d markers moved, %d such pairs after the "
        "moves; both maps use the same drawn positions (the mouth with the larger upland area keeps its position); a moved marker is joined "
        "to its true mouth position by a black leader of %.1f pt ending in a black dot (%.1f pt squared), both below the markers; key entry "
        "'Moved; dot at the mouth'. Moved: %s. Remaining partial overlaps at the drawn positions (information): %s." % (
            disp_sum["rule"], disp_sum["pairs_true"], disp_sum["moved"], disp_sum["pairs_after"], LW_LEADER, S_TRUE_DOT, moved_txt, ovl),
        "Mouths without a value: %d in (a), %d in (b) (grey open circle, key entry only when present); dropped mouths (non-empty "
        "dropped_reason): %d (grey cross, key entry only when present); colour values beyond 1/L or L: %d (colour bar ends %s)." % (
            cnt_a["n_no_value"], cnt_b["n_no_value"], cnt_a["n_dropped"], cnt_a["clipped_low"] + cnt_a["clipped_high"] + cnt_b["clipped_low"] + cnt_b["clipped_high"], extend),
        "Maps: EMODnet and GEBCO land mask (cache p2_coast_box_v1.npz) as a land raster at 300 dpi, vector coastline, no border line, ticks "
        "every 2° E and 1° N (longitude labels on (b) only); sea names in (a) only: %s%s. Open sea around the labels searched by this "
        "script (text box grown by the buffer, share of sea pixels in the grown box): %s." % (
            "; ".join("%s %s" % (v.get("text"), "on land beside the sea" if v.get("on_land") else "in the sea") for v in labels.values() if v.get("placed")),
            ("; Sea of Marmara leader to %.2f° E %.2f° N" % leader["end"]) if leader else "",
            "; ".join("%s buffer %.1f mm, share %.3f (required %.3f)" % (v["text"], v["buffer_mm"], v["sea_fraction_buffered"], v["need"])
                      for v in labels.values() if v.get("placed") and "buffer_mm" in v)),
        "(c) Kendall tau of the 3-day block maxima of Q and H at the centroid lag l_c: raw (x, tau_raw_lc) against seasonally adjusted "
        "(y, tau_adj_lc, on the day-of-year PIT), %d mouths in the sea colours (circles, %.0f pt squared, dark edge), drawn dark to light "
        "(Black Sea, Mediterranean Sea, Aegean Sea, Sea of Marmara); %d mouths have no positive adjusted tau at any lag (lc_unrounded NaN; "
        "the code sets l_c = 0 and both taus are read at lag 0, p2lib.events.centroid_lag) and are drawn as triangles (by sea %s), keyed "
        "'No adjusted tau > 0: lag 0' when present; dashed 1:1 line with the text 1:1 (%s); grey zero lines; equal axes %.2f to %.2f "
        "(headroom %.2f added above the data so that the letter and the key meet no marker); adjusted below raw at %d mouths; the band "
        "tau_adj_lc_lo to tau_adj_lc_hi and the N1 p are not drawn; sea key inside (c) (square chips, %s), placed where no data artist "
        "and not the 1:1 line lies." % (
            rc["n"], S_TAU, rc["n_flagged"], rc["flagged_by_sea"], ("at %.2f of the line" % rc["one_to_one_at"]) if rc["one_to_one_at"] else
            "not drawn: every position met data or the key", rc["lim"][0], rc["lim"][1], rc["extra_hi"], rc["n_adj_below_raw"], rc["key_where"]),
        "(d) E and E_storm by sea and nationally: per scope a light margin strip with a square chip in the sea colour and the name "
        "(national chip grey %s), then two sub-rows labelled E and E_storm outside the left spine (%.0f pt); in each sub-row of a sea the "
        "mouths as a swarm of small dots in the sea colour with a dark edge (%.0f pt squared, the values of (a) and (b); no dot row for "
        "the national scope; swarm compression %s, overlapping dots %d) and below the swarm the pooled E_sea of the sea table (E_pooled, "
        "E_storm_pooled; block-weighted, spec form without offset) as an open black circle (%.0f pt squared, %.2f mm across) with %s; "
        "bands narrower than the marker: %s; missing values or bands: %s; dotted line at 1 per scope; x axis log from 1/L to L with the "
        "ticks of the colour bar; key inside (d) beside the letter: %s. Values beyond the axis: %d mouth dots (flag column of the values "
        "table), pooled markers %s, bands cut at the axis %s (triangles at the axis end, key entry only when present). Pooled values: %s." % (
            NATIONAL_COLOUR, FS_RICH, S_DOT, rd["swarm_compression"], rd["dots_overlapping_after_compression"], S_POOL, rd["marker_diameter_mm"],
            band_txt, ", ".join(rd["bands_narrower_than_marker"]) or "none", ", ".join(rd["missing"]) or "none", "; ".join(rd["key_rows"]),
            len(rd["flags"]), ", ".join(rd["pooled_beyond_axis"]) or "none", ", ".join(rd["bands_cut_at_axis"]) or "none", pooled_txt),
        "Sea colours (Paul Tol muted): Black Sea #332288, Sea of Marmara #DDCC77, Aegean Sea #88CCEE, Mediterranean Sea #117733; the "
        "sea of a mouth is the column sea of the mouth table (short labels mapped to the house names).",
        "BH scopes: the rings of (a) and (b) use N1_bh and N3_bh, Benjamini-Hochberg over all mouths of S00 (driver 79 mouth_stats, "
        "bh_local over the national set); the per-sea field tests below run BH within the mouths of each sea (driver 79 field_rows), so a "
        "per-sea decision 'yes' does not imply a ringed mouth in that sea, nor the reverse.",
        "Field test of the same configuration (field table, statistic NJ, not drawn), national: under N1, %s; under N3, %s." % (fld("national", "N1"), fld("national", "N3")),
        "Field test per sea under N1: %s." % "; ".join("%s: %s" % (FI.sea_display(s_), fld(s_, "N1")) for s_ in SEA_ORDER),
        "Field test per sea under N3: %s." % "; ".join("%s: %s" % (FI.sea_display(s_), fld(s_, "N3")) for s_ in SEA_ORDER),
    ]
    spec_code = [
        "Pooled E: the sea table point E_pooled is the spec form (no offset, p2lib.inference.pooled_excess) while its fixed-null band "
        "E_pooled_lo to E_pooled_hi adds 0.5 to both weighted sums (pooled_excess_band); the drawn point can lie outside its band.",
        "Pooled E bands: spec 4.3 states the fixed-null band for pooled E and an inner null 'for headline numbers'; the code designates "
        "the inner-null band as the headline interval (p2lib.inference item F8); G2 criterion (b) names no band. Panel (d) draws %s." % band_mode,
        "Count test p_field_count: inclusive ensemble form of the code (every member scored against the other B), not the literal "
        "formula of spec 4.3 (b); awaiting the author (schema map review/p2_p3_table_schema_map_v1.md).",
        "Kendall tau at l_c: the code takes tau at the centroid lag rounded half away from zero (p2lib.events.centroid_lag); spec 4.2 names "
        "l_c without the rounding rule and defines it only over positive adjusted tau; where none is positive the code sets l_c = 0 and "
        "reads both taus at lag 0 (triangles in (c)).",
        "Colour map: the style layer default for excess ratios is roma (p2_figstyle.CMAP_USES); this figure uses vik as the task asked.",
    ]
    counts = dict(mouths_drawn_a=cnt_a["n_mouths"], mouths_drawn_b=cnt_b["n_mouths"], bh_significant_N1=cnt_a["n_bh"], bh_significant_N3=cnt_b["n_bh"],
                  E_above_1=cnt_a["n_above_1"], E_below_1=cnt_a["n_below_1"], E_storm_above_1=cnt_b["n_above_1"], E_storm_below_1=cnt_b["n_below_1"],
                  mouths_in_c=rc["n"], mouths_in_c_by_sea=rc["by_sea"], lc_undefined_in_c=rc["n_flagged"], dropped=cnt_a["n_dropped"],
                  rows_mouth_table_S00=D["n_rows_mouth"], colour_limit_L=L, moved_markers=len(moved), marker_overlaps_on_page=ovl,
                  d_dots=rd["n_dots"], d_values_beyond_axis=len(rd["flags"]))
    extra = dict(mode=("SYNTHETIC layout preview (--synthetic, layout %s)" % args.synthetic_layout) if synthetic else "real",
                 pooled_band=band_mode, tables_root=info["root"], primary_configuration="S00 (%s)" % ", ".join("%s %s" % kv for kv in PRIMARY.items()),
                 spec="design_spec_paper2_2026-09-11_r10.md: retarget and page decision sections; 2.3; 2.4; 4.1; 4.2 item 1; 4.3; 6; 8",
                 plan="figures/IJC/README_IJC_figures_v4.md section 3, Figure 4 (dependence maps)",
                 spec_code_differences=" | ".join(spec_code),
                 layout_checks_extra="frame clearance of texts %s; PNG ink gaps inside the outer frame (mm) %s; text overlaps %s; (c) texts against "
                                     "data %s; (d) texts against data %s; letter margins %s; letters above the maps %s; sea label gaps to the spines "
                                     "(mm) %s; x tick label gaps (mm) %s; (d) layout %s" % (frame, ink, overlap, tx_c, tx_d, margins, above, label_gaps, tick_gaps,
                                                                 {k_: v for k_, v in rd.items() if k_ in ("swarm_half_mm", "slack_mm", "header_mm", "H_mm", "w_mm")}),
                 rasterised="land rasters of (a) and (b) at 300 dpi (%s); colour bar solids rasterised" % [len(r) for r in rast],
                 watermark=("%s over every panel (figure-level text, grey #8c8c8c, alpha 0.30, bold): %s" % (WATERMARK_ONE_LINE, wm)) if synthetic else "none (real mode)",
                 runtime_s=round(time.time() - T0, 1))
    notes = write_notes_p2(rec, drawn, data_files=[p for p in inputs.values()], counts=counts, colours=dict(FI.SEA_COLOURS),
                           colormaps=[CMAP_NAME], layout_checks=checks, extra=extra, values=vals_rec)
    log("wrote %s" % notes)
    stem_checks = "p2_ijc_fig_checks_%s_v%d.csv" % (name, k)
    R, report, summ = FI.check_files([rec["png"], rec["pdf"], notes], out=os.path.join(checks_dir, stem_checks), write=True)
    log("IJC checker on the three files: %d fail, %d warn, %d pass, %d info; report %s" % (summ["fail"], summ["warn"], summ["pass"], summ["info"], report))
    for r in summ["fail_rows"] + summ["warn_rows"]:
        log("  %s" % r)
    log("=== done in %.1f s: %s, %s, %s, %s" % (time.time() - T0, rec["png"], rec["pdf"], notes, vals_rec["csv"]))
    return 1 if summ["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
