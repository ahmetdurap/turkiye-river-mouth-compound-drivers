"""116_p2_ijc_figS04_catchment_soil_v4.py  Supplementary Figure S4 of this study (compound flood drivers at the river mouths of Türkiye)
for the paper, version 4: catchment soil as a covariate of dependence and lag (RQ6,
H6a) and of the amplification factors of the joint return periods (H6b).

Version
  v4 figure (26 September 2026, review of v3). Copied from code/115_p2_ijc_figS04_catchment_soil_v3.py (kept unchanged, as are scripts
  114 and 111 for v2 and v1). Changes against v3:
  - (c), blocking item: the Family 3 heading no longer says 'P3' (readers know P3 as the station pairing, daily maximum within 25 km,
    Figures S1 and S2 and spec 2.4; Family 3 uses configuration S00, surge at the P1 station); parallel headings 'Family 1 (confirmatory,
    dependence and lag, 39 blocks)' and 'Family 3 (confirmatory, amplification factors, 33 blocks)' with the block counts read from the
    tables; headings left-aligned with the letter (c);
  - (c): Family 3 directly after Family 1; each family carries its own positive control (theta_Q, diamond, 'Control: extremal index'):
    the P2 control on the 39 blocks and, new, the control on the 33 Family 3 blocks (rho_p, Fisher interval, P2 bootstrap band, rotation p
    of the p3_control row of tables/p2_soil_analysis_v2.csv); shading and dotted lines per family cover its control;
  - (c): responses whose review status is 'uninformative' (log E: attenuated MDE of 1 or more; log A_null: reliability ratio 0 or less)
    are drawn with an open grey dot and grey label and values, keyed, so that they no longer read like the clean nulls;
  - (c): the column headers sit on the Family 1 heading row (one row less); the checks heading says 'post hoc except the slope control'
    (the key line on open circles is replaced by the key line on uninformative rows);
  - layout: the map back to 14.95 cm at 1.45 cm (as v2 and Figure 10), so letter (a) aligns with (d) and the Aegean Sea label fits on one
    line; sea names moved at least 1.0 mm off the spines (keep_labels_off_spines of script 105, Figures 2 and 10); colour bar back at 38.2
    to 44.2 degrees E; the height comes from the (d) to (g) row (2.65 cm tall, v3 3.10 cm);
  - notes: the 'changes the reading' flags of Family 3 (design note 12.5) listed (R1 log A_null flag only, R3 log A_season substantive);
    Burgas pair written 'HYRIV 20559303 and HYRIV 20559574'; thousands separators in the pixel size line; forward slashes in paths;
    review statuses read from tables/p2_soil_analysis_v2_meta_r2.json (U+2212 for negatives); the checker tally written into the notes is
    the tally of the review csv of the three delivered files (script 94 practice: a draft of the notes that differs only in the tally is
    checked first, then the delivered files, and the two tallies must agree).
  v3 figure (26 September 2026). Copied from code/114_p2_ijc_figS04_catchment_soil_v2.py (kept unchanged, as is script 111 for v1). The
  design note (review/soil_covariate_design_2026-09-25.md, 12.7 and 12.8 product 5, panel c) adds the P3 rows to panel (c) after P3; the
  version number v2 of the note was taken by the review redraw, so the P3 rows go into v3. Changes against v2:
  - (c): a fourth group 'Family 3 (confirmatory, P3)' with f_D against ln A_null and ln A_season at the 1-year pair (Q, TWLd), combined
    sample (33 blocks after the extrapolation-flagged mouths were dropped), read from tables/p2_soil_analysis_v2.csv (script 112): rho_p,
    the Fisher-z interval, the P3 water-year bootstrap band, BH q, rotation p and rotation q (BH over the two Family 3 rotation p);
    shading and dotted lines per group at the critical value and the MDE of that group's design (39 blocks for Family 1 and the control,
    33 for Family 3); Family 4 (f_dry) not drawn (testability gate not met on the P3 blocks, values in the notes);
  - layout: panel (c) and (b) 0.95 cm taller; the map 13.3 cm wide (v2 14.95 cm) and centred, so that the page stays within 22 cm;
  - everything else as v2 (panels a, b, d to g unchanged in content).
  Changes of v2 against v1 (review items, kept):
  - notation as in Figures 4, 6 and 7: E, tau, l, theta, rho, q, p and f in italic; subscripts drawn as separate 7 pt texts beside
    8.5 pt labels (the rich-text practice of script 97), so l_c no longer reads 'Ic'; 'Adjusted Kendall tau at l_c';
  - boxed house panel letters (p2_figstyle_ijc.panel_letter); inset in (d) to (g), above the panel in (a) to (c);
  - (c): no f_dry rows (Family 2 is empty; values in the notes only); the positive control under its own heading; per row the 90 %
    sampling interval of rho_p (Fisher z, thin line) and the pre-registered 90 % water-year bootstrap band (thick grey bar), both keyed;
    BH q, rotation p and rotation q after BH; a third group of l_c checks (Black Sea only, Aegean and Mediterranean, without the
    Black Sea blocks east of 38 E, slope control R7, coastline position control);
  - (d) to (g): markers with dark edges; the pooled least-squares line (grey) and one line per sea (sea colour) over the x range of
    the sea, slopes read from the review table, so the Black Sea origin of the l_c association is visible; the tie of the 11 Black
    Sea blocks at f_D = 0 is stated in the key;
  - (a): colour map lajolla reversed (the house map for shares, p2_figstyle CMAP_USES['share']), uncut, so that the drawn map is the
    map the checker measures and its dark end no longer matches the Black Sea indigo; smaller open circles for the other mouths; the
    Sea of Marmara label on land with a leader into the sea (Figure 4 practice); the colour bar label names the denominator;
  - (b): sea colour squares beside the sea names; block counts under the names; the axis label says block means;
  - label of f_D: 'shallow or swelling-clay soil share' (group D analogue) instead of 'high-runoff soil share'.

Panels (17.0 cm wide, Arial, at least 7 pt, no caption in the file)
  (a) map of the set A catchments filled by f_D (share of the catchment soil area), set B-only and set C-only catchments outlined.
  (b) block means of the class shares of the catchment area (all classes, lake and non-soil included) by sea and for all 43 blocks.
  (c) forest plot of rho_p: Family 1 (f_D against log E, log E_storm, adjusted Kendall tau at l_c, l_c) with its positive control
      (theta_Q), Family 3 (f_D against ln A_null and ln A_season, drawn as log A) with its positive control on the same blocks, and the
      l_c checks.
  (d) to (g) partial residual plots, rank residual of the response against the rank residual of f_D, 39 blocks outside the Marmara.
Outputs (never overwritten; k is the first free version)
  figures/IJC/figS04_catchment_soil_ijc_v<k>.png, .pdf, _notes.md
  tables/IJC/figvalues/p2_figS04_catchment_soil_ijc_values_v<k>.csv with _meta.json
  review/p2_ijc_fig_checks_figS04_catchment_soil_v<k>.csv (checker, script 88, on the PNG, the PDF and the notes)
  logs/116_p2_ijc_figS04_catchment_soil_v4.log
Usage (from <P2_ROOT>)
  python -B code/116_p2_ijc_figS04_catchment_soil_v4.py [--scratch]
Needs Python 3.14, numpy, pandas, matplotlib, cmcrameri; p2_config, p2_figstyle, p2_figstyle_ijc, p2_map_helpers, p2_cvd. No Office.
Created 26 September 2026.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys

sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import re              # noqa: E402
import json            # noqa: E402
import math            # noqa: E402
import time            # noqa: E402
import hashlib         # noqa: E402
import tempfile        # noqa: E402

CODE_DIR = _P2 + "/code"
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import numpy as np                     # noqa: E402
import pandas as pd                    # noqa: E402
import matplotlib                      # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt        # noqa: E402
from matplotlib.colors import Normalize   # noqa: E402
from matplotlib.lines import Line2D    # noqa: E402
from scipy import stats                # noqa: E402
import p2_config as C                  # noqa: E402
import p2_figstyle as FS               # noqa: E402
import p2_figstyle_ijc as FI           # noqa: E402
import p2_map_helpers as MH            # noqa: E402
import p2_cvd                          # noqa: E402

SCRIPT = "code/116_p2_ijc_figS04_catchment_soil_v4.py"
VERSION = "v4 figure (26 September 2026, review of v3)"
NAME = "figS04_catchment_soil_ijc"
SOIL = C.TABLES + "/p2_catchment_soil_v1.csv"
SOIL_SHA256 = "a21b683dda36ece1fea8184318979628c6605062da742e0e2126212123ca90d1"
MASKS = C.CACHE + "/p2_catchment_masks_v1.npz"
ANALYSIS = C.TABLES + "/p2_soil_analysis_v1.csv"
ANALYSIS_SHA256 = "b031e5fce98ffa636a6fed135bb8ff3b2a11e3ae0c47fbf51abd4febb63e686b"
REVIEW = C.TABLES + "/p2_soil_analysis_review_v1.csv"
ANALYSIS_V2 = C.TABLES + "/p2_soil_analysis_v2.csv"
ANALYSIS_V2_SHA256 = "d3846de6ba4f7b4b85aa540b26e7a7f72a77a77fe8db9dcda354d7556feeb63f"   # script 112, 26 September 2026
ANALYSIS_V2_META_R2 = C.TABLES + "/p2_soil_analysis_v2_meta_r2.json"                    # script 112 v1.1 (--meta-r2), text corrections
MASTER = C.TABLES + "/p2_outlets_master_v4.csv"
LOGSTEM = "116_p2_ijc_figS04_catchment_soil_v4"

WIDTH = FI.WIDTH_FULL_CM
W_, E_, S_, N_ = MH.BOX_DEFAULT
MAP_X0, MAP_W = 1.45, 14.95                         # v4: as v2 and Figure 10 (v3 13.3 cm, centred)
MAP_H = MAP_W * (N_ - S_) * MH.ASPECT / (E_ - W_)
KEY_Y = 0.08
ROW3_Y0, ROW3_H, ROW3_W = 1.95, 2.65, 3.2           # v4: 2.65 cm tall (v2, v3 3.10) to give the height to the full-width map
ROW3_X0 = (1.45, 5.45, 9.45, 13.45)
N_LINES_C = 16                                      # (c): 3 headings + 5 Family 1 rows (with control) + 3 Family 3 rows (with control) + 5 checks
PITCH_C = 0.341                                     # cm per row of (c), as v3 (5.85 cm over 17.15 rows)
ROW2_H = round(PITCH_C * (N_LINES_C + 1 - 0.40 - 0.45), 3)   # y from 0.45 (above the first heading at 1) to N_LINES_C + 0.6
ROW2_Y0 = ROW3_Y0 + ROW3_H + 2.8
B_X0, B_W = 2.75, 2.35
C_X0, C_W = 9.85, 3.55
COL_X = (13.62, 14.42, 15.52)                       # BH q, rotation p, rotation q (figure cm, left edges)
HEAD_X = 5.55                                       # left edge of the group headings of (c) (figure cm; the letter (c) edge)
MAP_Y0 = ROW2_Y0 + ROW2_H + 1.1
TOP = 0.80
HEIGHT = math.ceil((MAP_Y0 + MAP_H + TOP) / 2.54 * FI.DPI - 1e-6) * 2.54 / FI.DPI
LETTER_INSET_CM = 0.10
CMAP_NAME = "lajolla_r"
CBAR_LON, CBAR_LAT = (38.2, 44.2), (35.80, 35.98)   # v2 position (v3 moved it 0.2 degrees west for the narrower map)
GREY_UNINF = "#6f6f6f"                              # open dot, label and values of an uninformative response (contrast 5.0 on white)
LABEL_GAP_MM = 1.0                                  # sea names at least this far from a map spine (as Figure 10, script 105)
TALLY_MARK = "IJCTALLYPLACEHOLDER"
CBAR_TICKS = (0.0, 0.25, 0.5, 0.75, 1.0)
CBAR_LABEL = "Shallow or swelling-clay share of the soil area"
MARMARA_LEADER_END = (27.62, 40.84)                  # sea point of the Sea of Marmara (Figure 4 constant)
OUT_SETA, OUT_OTHER = "#2b2b2b", "#8a8a8a"
LW_SETA, LW_OTHER = 0.30, 0.40
EDGE_PT = "#222222"
S_PT, LW_PT = 13.0, 0.35
CLASS_COLS = [("c_d_shallow", "Shallow (D)", FS.TOL_MUTED["wine"]), ("c_d_impeded", "Swelling or impeded (D)", FS.TOL_MUTED["rose"]),
              ("c_dry", "Dry", FS.TOL_MUTED["olive"]), ("c_other_soil", "Other soil", FS.TOL_MUTED["grey"]),
              ("c_lake_nonsoil", "Lake, non-soil", FS.TOL_MUTED["teal"])]
SEA_ROWS = [("Black Sea", "Black Sea"), ("Marmara", "Sea of Marmara"), ("Aegean", "Aegean Sea"), ("Mediterranean", "Mediterranean Sea"),
            ("all", "All seas")]
SEAS3 = ("Black Sea", "Aegean", "Mediterranean")
P_E = [("log ", "rm"), ("E", "it")]
P_ES = [("log ", "rm"), ("E", "it"), ("storm", "sub")]
P_TAU = [("Adjusted Kendall ", "rm"), ("\u03c4", "it"), (" at ", "rm"), ("l", "it"), ("c", "sub")]
P_LC = [("Centroid lag ", "rm"), ("l", "it"), ("c", "sub")]
P_TH = [("Control: extremal index ", "rm"), ("\u03b8", "it"), ("Q", "subit")]
P_AN = [("log ", "rm"), ("A", "it"), ("null", "sub")]         # natural logarithm, written 'log' as for log E ('ln' reads 'In' in Arial)
P_AS = [("log ", "rm"), ("A", "it"), ("season", "sub")]
RESP = [("logE", P_E, "log E"), ("logE_storm", P_ES, "log E_storm"), ("tau_adj_lc", P_TAU, "adjusted Kendall tau at l_c"), ("lc", P_LC, "l_c")]
RESP_P3 = [("logA_null", P_AN, "log A_null"), ("logA_season", P_AS, "log A_season")]
CHECKS_LC = [("within_sea", "within_Black Sea", "Black Sea only"), ("subset", "subset_AE_ME", "Aegean and Mediterranean"),
             ("subset", "subset_no_east_BS", "East Black Sea removed"), ("sensitivity", "R7", "Slope control added"),
             ("subset", "subset_coast_control", "Coast position added")]
FOREST_X = (-1.0, 1.0)
MATH = lambda s: r"$\mathit{%s}$" % s                # noqa: E731  italic symbol in mathtext (no subscript)
MINUS = "\u2212"


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def cm2fig(fig, x, y):
    W, H = fig.get_size_inches() * 2.54
    return x / W, y / H


def fmt(v, nd=2):
    if v is None or not np.isfinite(v):
        return ""
    s = "%.*f" % (nd, v)
    if float(s) == 0:
        s = s.lstrip("-")
    return s.replace("-", MINUS)


def fmt_p(v):
    if v is None or not np.isfinite(v):
        return ""
    return "< 0.001" if v < 0.0005 else fmt(v, 3)


def fisher(rho, n, k, z=float(stats.norm.ppf(0.95))):
    d = n - 3 - k
    zz = np.arctanh(rho)
    return float(np.tanh(zz - z / np.sqrt(d))), float(np.tanh(zz + z / np.sqrt(d)))


# ------------------------------------------------------------------------------------------------ rich text (script 97 practice)
GID_RICH = "p2_rich_"
_RICH_N = [0]


def rich_text(fig, x_cm, y_cm, pieces, fs, ha="left", colour="#000000", zorder=3.0, rotation=0):
    """Label from pieces (text, style): 'rm' roman, 'it' Arial italic, 'sub' roman subscript, 'subit' italic subscript. A subscript is
    drawn at max(7.0, 0.8 x fs) pt, lowered by 0.22 fs, as its own Text artist (a mathtext subscript would be 0.7 x fs, below the IJC
    minimum at 8.5 pt). y_cm is the baseline. The pieces share one gid so that the overlap test does not compare them with each other.
    Copied from code/97_p2_ijc_fig04_dependence_maps.py (rich_text) with the 'subit' style added."""
    ren = fig.canvas.get_renderer()
    W, H = (float(v) * 2.54 for v in fig.get_size_inches())
    _RICH_N[0] += 1
    gid = "%s%d" % (GID_RICH, _RICH_N[0])
    fs_sub = max(FI.MIN_FONT_PT, round(0.8 * fs * 2.0) / 2.0)
    arts = []
    for txt, st in pieces:
        sub = st in ("sub", "subit")
        t = fig.text(0.0, 0.0, txt, ha="left", va="baseline", color=colour, zorder=zorder, gid=gid, rotation=rotation, rotation_mode="anchor",
                     fontsize=fs_sub if sub else fs, fontstyle="italic" if st in ("it", "subit") else "normal")
        arts.append((t, st))
    ext = [t.get_window_extent(ren) for t, _ in arts]
    widths = [(e.height if rotation == 90 else e.width) / fig.dpi * 2.54 for e in ext]
    total = float(sum(widths))
    start = y_cm if rotation == 90 else x_cm
    cur = start - (total if ha == "right" else (0.5 * total if ha == "center" else 0.0))
    for (t, st), w in zip(arts, widths):
        d = 0.22 * fs / 72.0 * 2.54 if st in ("sub", "subit") else 0.0
        if rotation == 90:
            t.set_position(((x_cm + d) / W, cur / H))
        else:
            t.set_position((cur / W, (y_cm - d) / H))
        cur += w
    return [t for t, _ in arts]


def baseline_for_centre(y_cm, fs):
    return y_cm - 0.358 * fs / 72.0 * 2.54


def plain(pieces):
    return "".join(("_" + t) if st in ("sub", "subit") else t for t, st in pieces)


def letter_inset(fig, ax, txt):
    fig.canvas.draw()
    pos = ax.get_position()
    w_cm, h_cm = pos.width * fig.get_figwidth() * 2.54, pos.height * fig.get_figheight() * 2.54
    pad_cm = 0.25 * FI.FS_TITLE / 72.0 * 2.54
    t = FI.panel_letter(ax, txt, x=(LETTER_INSET_CM + pad_cm) / w_cm, y=1.0 - (LETTER_INSET_CM + pad_cm) / h_cm)
    t.get_bbox_patch().set_alpha(1.0)
    return t


def letter_above(fig, ax, txt, x_fig_cm, h_cm):
    """Boxed letter above the top edge of ax with its left edge at x_fig_cm (figure centimetres)."""
    pos = ax.get_position()
    x0_cm = pos.x0 * fig.get_figwidth() * 2.54
    w_cm = pos.width * fig.get_figwidth() * 2.54
    pad_cm = 0.25 * FI.FS_TITLE / 72.0 * 2.54
    t = FI.panel_letter(ax, txt, x=(x_fig_cm + pad_cm - x0_cm) / w_cm, y=1.0 + (0.14 + pad_cm) / h_cm)
    t.set_va("bottom")
    t.get_bbox_patch().set_alpha(1.0)
    return t


def text_overlaps(fig, log):
    """Pairs of visible, non-empty texts of the figure whose rendered boxes intersect (pieces of one rich label excluded)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    arts = []
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        try:
            bb = t.get_window_extent(ren)
        except Exception:
            continue
        if bb.width <= 0 or bb.height <= 0:
            continue
        arts.append((t, bb.expanded(1.0, 1.0)))
    bad = []
    for i in range(len(arts)):
        for j in range(i + 1, len(arts)):
            a, ba = arts[i]
            b, bb = arts[j]
            ga, gb = a.get_gid() or "", b.get_gid() or ""
            if ga and ga == gb and ga.startswith(GID_RICH):
                continue
            ov_w = min(ba.x1, bb.x1) - max(ba.x0, bb.x0)
            ov_h = min(ba.y1, bb.y1) - max(ba.y0, bb.y0)
            if ov_w > 0.5 and ov_h > 0.5:
                bad.append((a.get_text()[:30], b.get_text()[:30], round(ov_w, 1), round(ov_h, 1)))
    log("text overlap test: %d texts, %d overlapping pairs %s" % (len(arts), len(bad), bad[:8]))
    return bad


def sea_label_artist(ax, text):
    for t in ax.texts:
        if t.get_gid() == MH.GID_BASEMAP and t.get_text().replace("\n", " ") == text:
            return t
    raise KeyError(text)


def keep_labels_off_spines(fig, ax, labels, coast, pts, log):
    """Move a sea label inward when its text lies less than LABEL_GAP_MM from a map spine; the moved box keeps its sea (or land)
    fraction and 0.15 degrees from every mouth. Copied from code/105_p2_ijc_fig10_amplification_map.py (keep_labels_off_spines, itself an
    adapted copy of the Figure 2 helper of script 90)."""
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


def fmt_small(v):
    """rho_p with enough decimals to show a sign change of a near-zero value (U+2212 for negatives)."""
    s = ("%.6f" % v).rstrip("0") if abs(v) < 0.001 else "%.3f" % v
    return s.replace("-", MINUS)


# ------------------------------------------------------------------------------------------------ notes (script 94 practice)
def fix_notes_text(txt):
    """Forward slashes in paths and thousands separators in the pixel size line and the Counts list (the json block is left as data).
    Copied from code/94_p2_ijc_figS02_pairing_and_screen.py (fix_notes_text)."""
    head, sep_, tail = txt.partition("```json p2_fig_notes")
    head = head.replace("\\", "/")
    head = re.sub(r"(\d{4,}) x (\d{4,}) px", lambda m: "%s x %s px" % (FI.fmt_thousands(int(m.group(1))), FI.fmt_thousands(int(m.group(2)))), head)
    head = re.sub(r"(?m)^(- [a-z0-9_]+: )(\d{4,})$", lambda m: m.group(1) + FI.fmt_thousands(int(m.group(2))), head)
    return head + sep_ + tail


def bare_numbers(txt):
    """Numbers of four or more digits without separators in the notes text outside the json block, paths, hashes, dates and identifiers
    labelled 'HYRIV <digits>' (must be none)."""
    head = txt.partition("```json p2_fig_notes")[0]
    head = "\n".join(ln for ln in head.split("\n") if not ln.startswith(("- colour map source:", "- categorical (")))   # fixed citations
    head = FI.strip_paths(head)
    head = re.sub(r"\bHYRIV[  ]\d+", "HYRIV", head)
    head = re.sub(r"\b\d{4}-\d{2}-\d{2}\b", "DATE", head)
    head = re.sub(r"\b\d{1,2} (January|February|March|April|May|June|July|August|September|October|November|December) \d{4}\b", "DATE", head)
    found = re.findall(r"(?<![\w.,#/-])(\d{4,})(?![\w.,/])", head)
    return sorted(set(f for f in found if len(f) >= 5 or not 1800 <= int(f) <= 2100))       # four-digit years are not numbers to separate


def write_notes_checked(rec, notes_kw, rep_path, log):
    """Write the notes with the house writer (p2_figstyle_ijc.write_notes) to a scratch file holding a placeholder for the checker tally,
    apply fix_notes_text, run the IJC file checks on the PNG, the PDF and this draft (same file name, own folder), put that tally into the
    text, write the final notes (never overwrites) and run the checks again on the three delivered files with the csv report, asserting
    the same counts. Copied from code/94_p2_ijc_figS02_pairing_and_screen.py (write_notes_checked) with the bare-number test added.
    Returns (notes path, summary of the final run, report path)."""
    final = rec["notes"].replace("\\", "/")
    assert not os.path.exists(final), "never overwrite %s" % final
    with tempfile.TemporaryDirectory(prefix="p2_figS04_notes_") as tmp:
        d1 = os.path.join(tmp, "a"); d2 = os.path.join(tmp, "b"); os.makedirs(d1); os.makedirs(d2)
        base = os.path.basename(final)
        r1 = dict(rec, png=rec["png"].replace("\\", "/"), pdf=rec["pdf"].replace("\\", "/"), notes=os.path.join(d1, base))
        FI.write_notes(r1, **notes_kw)
        txt = fix_notes_text(open(r1["notes"], encoding="utf-8").read())
        assert txt.count(TALLY_MARK) == 1, "tally placeholder missing"
        bad = bare_numbers(txt)
        assert not bad, "numbers without thousands separators in the notes: %s" % bad
        draft = os.path.join(d2, base)
        with open(draft, "x", encoding="utf-8") as f:
            f.write(txt)
        R0, _, s0 = FI.check_files([rec["png"], rec["pdf"], draft], write=False)
    n0 = len(R0.rows) if hasattr(R0, "rows") else None
    tally = "%s rows: %d fail, %d warn, %d pass, %d info" % (n0 if n0 is not None else "n/a", s0["fail"], s0["warn"], s0["pass"], s0["info"])
    txt = txt.replace(TALLY_MARK, tally)
    with open(final, "x", encoding="utf-8") as f:
        f.write(txt)
    R, path, s1 = FI.check_files([rec["png"], rec["pdf"], final], out=rep_path, write=True, log=log)
    got = tuple(s1[k] for k in ("fail", "warn", "pass", "info")); want = tuple(s0[k] for k in ("fail", "warn", "pass", "info"))
    assert got == want, "IJC checker tally of the delivered files %s differs from the tally written in the notes %s" % (got, want)
    n_csv = sum(1 for _ in open(path, encoding="utf-8")) - 1
    assert n0 is None or n_csv == n0, "checker csv holds %d rows, the notes say %s" % (n_csv, n0)
    log("notes %s: checker tally '%s' recorded and confirmed on the three files; report %s (%d rows)" % (final, tally, path, n_csv))
    return final, s1, path.replace("\\", "/")


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="this study IJC Figure S4 v3 (catchment soil, with the P3 rows)")
    ap.add_argument("--scratch", action="store_true", help="write figure, notes and values to <scratch>/soil_p3/figs/ (test render)")
    args = ap.parse_args(argv)
    fig_dir = C.SCRATCH + "/soil_p3/figs" if args.scratch else FI.FIGURES_IJC
    val_dir = fig_dir if args.scratch else FI.FIGVALUES_IJC
    os.makedirs(fig_dir, exist_ok=True)
    log = FI.logger(LOGSTEM + ("_scratch" if args.scratch else ""))
    t0 = time.time()
    log("=== %s %s" % (SCRIPT, VERSION))
    FI.ensure_dirs()
    if sha256_file(SOIL) != SOIL_SHA256 or sha256_file(ANALYSIS) != ANALYSIS_SHA256:
        raise AssertionError("covariate or analysis table is not the frozen v1")
    rmeta = json.load(open(REVIEW.replace(".csv", "_meta.json"), encoding="utf-8"))
    assert sha256_file(REVIEW) == rmeta["sha256"], "review table differs from its meta"
    assert rmeta["inputs"]["analysis_v1"]["sha256"] == ANALYSIS_SHA256 and rmeta["inputs"]["covariates"]["sha256"] == SOIL_SHA256
    mmeta = json.load(open(MASKS.replace(".npz", "_meta.json"), encoding="utf-8"))
    assert sha256_file(MASKS) == mmeta["sha256"], "masks cache differs from its meta"
    if sha256_file(ANALYSIS_V2) != ANALYSIS_V2_SHA256:
        raise AssertionError("analysis table v2 is not the one written by script 112")
    v2meta = json.load(open(ANALYSIS_V2_META_R2, encoding="utf-8"))          # v4: the meta r2 (text corrections; numbers equal to the v2 meta)
    assert v2meta["sha256"] == ANALYSIS_V2_SHA256 and v2meta["v1_rows"]["sha256"] == ANALYSIS_SHA256
    assert v2meta["review_r2"]["table"]["unchanged"] and v2meta["review_r2"]["table"]["sha256"] == ANALYSIS_V2_SHA256, "meta r2 does not describe table v2"
    assert sha256_file(v2meta["review_r2"]["meta_v2"]["path"]) == v2meta["review_r2"]["meta_v2"]["sha256"], "v2 meta changed after the meta r2"
    soil = pd.read_csv(SOIL)
    an = pd.read_csv(ANALYSIS, low_memory=False)
    rv = pd.read_csv(REVIEW, low_memory=False)
    a2 = pd.read_csv(ANALYSIS_V2, low_memory=False)
    p3t = a2[(a2.row_type == "p3_test") & (a2.covariate == "f_D")].set_index("response")
    p3c = a2[a2.row_type == "p3_control"].iloc[0]
    p3f4 = a2[(a2.row_type == "p3_test") & (a2.covariate == "f_dry")].set_index("response")
    p3s = a2[a2.row_type == "p3_sensitivity"]
    p3pow = a2[(a2.row_type == "p3_power")].set_index("response")
    assert set(p3t.index) == {"logA_null", "logA_season"} and int(p3t.tested.min()) == 1
    master = pd.read_csv(MASTER)
    z = np.load(MASKS)
    blk = an[an.row_type == "block"].copy()
    tests = an[an.row_type.isin(["test", "control"]) & (an.analysis == "primary")].copy()
    assert len(blk) == 43 and int(blk.analysed.sum()) == 39
    iv = rv[rv.row_type == "interval"].set_index("response")
    qrot = rv[rv.row_type == "rotation_bh"].set_index("response")
    dec = rv[rv.row_type == "decomposition"]
    k = FI.next_version(NAME, figures_dir=fig_dir)
    log("figure version v%d; %.2f x %.2f cm; map %.2f x %.2f cm" % (k, WIDTH, HEIGHT, MAP_W, MAP_H))

    # ---------------------------------------------------------------------------------------------- forest rows
    # v4: Family 1 with its control, Family 3 with its control on the same 33 blocks, then the checks; review status 'uninformative'
    # (Family 1: review meta of script 113; Family 3: p3_power row 'informative' of the analysis table v2 and the meta r2 status)
    rs_all = rmeta["review_status"]
    p3rs = v2meta["review_status"]
    forest = []
    for resp, pcs, plain_ in RESP:
        r = tests[(tests.row_type == "test") & (tests.covariate == "f_D") & (tests.response == resp)].iloc[0]
        un = str(rs_all[resp]["review_status"]).startswith("uninformative")
        forest.append(dict(group="Family 1", key=resp, pieces=pcs, rho=float(r.rho_p), flo=float(iv.loc[resp, "fisher_lo"]), fhi=float(iv.loc[resp, "fisher_hi"]),
                           blo=float(r.band_lo), bhi=float(r.band_hi), q=float(r.q_BH), p_rot=float(r.p_rot), q_rot=float(qrot.loc[resp, "q_rot"]),
                           n=int(r.n_blocks), k=int(r.k_controls), marker="o_grey" if un else "o", uninf=un,
                           status=str(rs_all[resp]["review_status"]), src="analysis v1 test row; review interval and rotation_bh rows; review status of script 113"))
    rc_ = tests[tests.row_type == "control"].iloc[0]
    forest.append(dict(group="Family 1", key="theta_Q", pieces=P_TH, rho=float(rc_.rho_p), flo=float(iv.loc["theta_Q", "fisher_lo"]),
                       fhi=float(iv.loc["theta_Q", "fisher_hi"]), blo=float(rc_.band_lo), bhi=float(rc_.band_hi), q=np.nan, p_rot=float(rc_.p_rot),
                       q_rot=np.nan, n=int(rc_.n_blocks), k=int(rc_.k_controls), marker="D", uninf=False, status=str(rs_all["theta_Q"]["review_status"]),
                       src="analysis v1 control row; review interval row (positive control of Family 1, 39 blocks)"))
    for resp, pcs, plain_ in RESP_P3:
        r = p3t.loc[resp]
        un = int(p3pow.loc[resp, "informative"]) == 0
        assert un == str(p3rs[resp]).startswith("uninformative"), (resp, p3rs[resp])
        forest.append(dict(group="Family 3", key=resp, pieces=pcs, rho=float(r.rho_p), flo=float(r.fisher_lo), fhi=float(r.fisher_hi),
                           blo=float(r.band_lo), bhi=float(r.band_hi), q=float(r.q_BH), p_rot=float(r.p_rot), q_rot=float(r.q_rot),
                           n=int(r.n_blocks), k=int(r.k_controls), marker="o_grey" if un else "o", uninf=un, status=str(p3rs[resp]),
                           src="analysis v2 p3_test row (script 112; water-year bootstrap band of driver 80, Fisher z interval, q_rot over Family 3); "
                               "p3_power row informative"))
    forest.append(dict(group="Family 3", key="theta_Q", pieces=P_TH, rho=float(p3c.rho_p), flo=float(p3c.fisher_lo), fhi=float(p3c.fisher_hi),
                       blo=float(p3c.band_lo), bhi=float(p3c.band_hi), q=np.nan, p_rot=float(p3c.p_rot), q_rot=np.nan, n=int(p3c.n_blocks),
                       k=int(p3c.k_controls), marker="D", uninf=False, status=str(p3rs["theta_Q"]),
                       src="analysis v2 p3_control row (script 112; positive control on the 33 Family 3 blocks, P2 S00 bootstrap band)"))
    for rtype, ana, lab in CHECKS_LC:
        if rtype == "sensitivity":
            r = an[(an.row_type == "sensitivity") & (an.analysis == ana) & (an.response == "lc")].iloc[0]
            flo, fhi = fisher(float(r.rho_p), int(r.n_blocks), int(r.k_controls))
            src = "analysis v1 sensitivity row %s (Fisher z interval computed here from rho_p, n and k)" % ana
        else:
            r = rv[(rv.row_type == rtype) & (rv.analysis == ana) & (rv.response == "lc")].iloc[0]
            flo, fhi = float(r.fisher_lo), float(r.fisher_hi)
            src = "review %s row %s" % (rtype, ana)
        forest.append(dict(group="checks", key=ana, pieces=[(lab, "rm")], rho=float(r.rho_p), flo=flo, fhi=fhi, blo=np.nan, bhi=np.nan, q=np.nan,
                           p_rot=float(r.p_rot), q_rot=np.nan, n=int(r.n_blocks), k=int(r.k_controls), marker="o_open", uninf=False, status="check",
                           src=src))
    r0 = tests[(tests.row_type == "test") & (tests.covariate == "f_D")].iloc[0]
    rc, md_ = float(r0.r_crit_a05), float(r0.mde_a05)
    r3_ = p3t.iloc[0]
    rc3, md3 = float(r3_.r_crit_a05), float(r3_.mde_a05)
    assert int(p3c.n_blocks) == int(r3_.n_blocks) and int(p3c.k_controls) == int(r3_.k_controls), "Family 3 control not on the Family 3 design"
    assert int(rc_.n_blocks) == int(r0.n_blocks) and int(rc_.k_controls) == int(r0.k_controls), "Family 1 control not on the Family 1 design"
    ref_lines = {"Family 1": (rc, md_), "Family 3": (rc3, md3)}
    n_f1, n_f3 = int(r0.n_blocks), int(r3_.n_blocks)

    # ---------------------------------------------------------------------------------------------- values table
    vrows = []
    sA = soil[soil.set_a == 1]
    for r in soil.itertuples():
        vrows.append(dict(panel="a", quantity="f_D (fill)" if r.set_a == 1 else "catchment outline", key=str(r.hyriv), sea_r2=r.sea_r2,
                          value=r.f_D if r.set_a == 1 else np.nan, n=1, unit="share of the catchment soil area", set_a=int(r.set_a), set_b=int(r.set_b),
                          lon=r.lon_mouth, lat=r.lat_mouth, source="tables/p2_catchment_soil_v1.csv f_D; cache/p2_catchment_masks_v1.npz mask"))
    for t in CBAR_TICKS:
        vrows.append(dict(panel="a", quantity="colour bar tick", key="%.2f" % t, value=t, unit="share", source="fixed range 0 to 1"))
    blk["c_lake_nonsoil"] = blk.c_lake + blk.c_non_soil
    comp = {}
    for sea, disp in SEA_ROWS:
        d = blk if sea == "all" else blk[blk.sea == sea]
        comp[sea] = {c: float(d[c].mean()) for c, _, _ in CLASS_COLS}
        for c, lab, _ in CLASS_COLS:
            vrows.append(dict(panel="b", quantity="block mean class share: %s" % lab, key=disp, sea_r2=sea, value=comp[sea][c], n=int(len(d)),
                              unit="share of catchment area", source="tables/p2_soil_analysis_v1.csv block rows, %s" % c.replace("c_lake_nonsoil", "c_lake + c_non_soil")))
    for f_ in forest:
        for q, v in (("rho_p", f_["rho"]), ("fisher_lo", f_["flo"]), ("fisher_hi", f_["fhi"]), ("band_lo", f_["blo"]), ("band_hi", f_["bhi"]),
                     ("q_BH", f_["q"]), ("p_rot", f_["p_rot"]), ("q_rot", f_["q_rot"]), ("uninformative", float(f_["uninf"]))):
            vrows.append(dict(panel="c", quantity=q, key="%s %s" % (f_["group"], f_["key"]), value=v, n=f_["n"], k_controls=f_["k"], unit="",
                              label=f_["status"] if q == "uninformative" else "", source=f_["src"]))
    for q, v in (("r_crit_a05", rc), ("mde_a05", md_)):
        vrows.append(dict(panel="c", quantity=q, key="reference, Family 1 rows and their control", value=v, n=int(r0.n_blocks), unit="",
                          source="tables/p2_soil_analysis_v1.csv Family 1 rows"))
    for q, v in (("r_crit_a05", rc3), ("mde_a05", md3)):
        vrows.append(dict(panel="c", quantity=q, key="reference, Family 3 rows and their control", value=v, n=int(r3_.n_blocks), unit="",
                          source="tables/p2_soil_analysis_v2.csv p3_test rows"))
    ana_ = blk[blk.analysed == 1]
    for i, (resp, pcs, plain_) in enumerate(RESP):
        pl = "defg"[i]
        tr = tests[(tests.row_type == "test") & (tests.covariate == "f_D") & (tests.response == resp)].iloc[0]
        for b in ana_.itertuples():
            vrows.append(dict(panel=pl, quantity="partial residual point", key=str(int(b.block)), sea_r2=b.sea, x_value=float(b.res_f_D),
                              value=float(getattr(b, "res_" + resp)), n=1, unit="rank residual",
                              source="tables/p2_soil_analysis_v1.csv block rows res_f_D, res_%s" % resp))
        for rr in dec[dec.response == resp].itertuples():
            vrows.append(dict(panel=pl, quantity="least-squares slope through the origin (%s)" % ("all blocks" if rr.sea == "all" else rr.sea), key=plain_,
                              sea_r2=rr.sea, value=float(rr.slope), x_value=float(rr.x_min), x_value_2=float(rr.x_max), n=int(rr.n_blocks), unit="",
                              source="tables/p2_soil_analysis_review_v1.csv decomposition row (x_value, x_value_2: x range drawn)"))
        for q in ("rho_p", "q_BH"):
            vrows.append(dict(panel=pl, quantity="annotation " + q, key=plain_, value=float(tr[q]), n=int(tr.n_blocks), unit="",
                              source="tables/p2_soil_analysis_v1.csv Family 1 row"))
    vdf = pd.DataFrame(vrows)
    definitions = {
        "panel a": "f_D, share of the soil area (lake and non-soil excluded) of the upstream catchment in class D, the group D analogue: shallow "
                   "(Lithosols, Rendzinas, Rankers, rock debris) or swelling and impeded (Vertisols, Planosols, Solonetz, Gleysols, Histosols), "
                   "after speckle cleaning; set A catchments filled, set B-only and set C-only catchments outlined",
        "panel b": "block means over the blocks of each sea (all seas: 43 blocks) of the class shares of the whole catchment area (lake and "
                   "non-soil together as one class); Table 3 v3 gives block medians of f_D",
        "panel c": "partial Spearman rho_p of the block covariate with the block response given sea and rank upland area; fisher: 90 % sampling "
                   "interval (Fisher z, n - 3 - k degrees of freedom); band: pre-registered 90 % water-year bootstrap band (estimation noise of the "
                   "block responses, blocks fixed); q_BH: Benjamini-Hochberg within Family 1 (Family 3 for its rows); p_rot: exact coastline "
                   "rotation; q_rot: BH over the four Family 1 (two Family 3) rotation p values; uninformative: 1 when the review status is "
                   "'uninformative' (attenuated MDE 1 or more, or reliability ratio 0 or less; label holds the status), drawn as an open grey "
                   "dot with grey label and values; r_crit_a05 and mde_a05 refer to the 39-block design with 3 controls (Family 1 and its "
                   "control) and to the 33-block design with 3 controls (Family 3 and its control); checks rows: Black Sea only (18 blocks, 1 "
                   "control), Aegean and Mediterranean (21 blocks), without the Black Sea blocks east of 38 degrees E (35 blocks), R7 slope "
                   "control (pre-registered sensitivity), coastline position within each sea added (post hoc); Family 3 rows: f_D against ln "
                   "A_null and ln A_season at the 1-year pair (Q, TWLd), combined sample, configuration S00 of the joint-return-period stage "
                   "(driver 80), 47 of the 59 set A mouths after the 12 extrapolation-flagged mouths were dropped, 33 blocks outside the "
                   "Marmara; band over the 1,000 water-year bootstrap replicates of driver 80; Family 3 control: theta_Q on the same 33 blocks, "
                   "band over the P2 S00 bootstrap",
        "panels d to g": "x_value: rank residual of f_D on the controls; value: rank residual of the response on the controls; slopes: least "
                         "squares through the origin over all blocks and within each sea",
    }
    vals = FI.write_values(vdf, NAME, k, SCRIPT, scope="Figure S4 v4: catchment soil (DSMW) against dependence and lag (P2 S00 set A, with the post hoc "
                                                       "checks) and against the amplification factors of the joint return periods (H6b)",
                           definitions=definitions, inputs={"soil": SOIL, "analysis": ANALYSIS, "review": REVIEW, "analysis_v2": ANALYSIS_V2,
                                                            "analysis_v2_meta_r2": ANALYSIS_V2_META_R2, "masks": MASKS, "master": MASTER},
                           tables_dir=val_dir,
                           extra=dict(gate="P2 results of the real run (driver 79) through the pre-registered soil analysis table (script 110, run "
                                           "before spec r12) and the post hoc review table (script 113); P3 results of the real run (driver 80 v7, "
                                           "26 September 2026) through the analysis table v2 (script 112, run before spec r12) and its meta r2 "
                                           "(script 112 v1.1, text corrections, numbers unchanged)"))
    log("values table %s (%d rows)" % (vals["csv"], vals["n_rows"]))

    # ---------------------------------------------------------------------------------------------- figure
    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT)
    ax = FI.add_axes_cm(fig, MAP_X0, MAP_Y0, MAP_W, MAP_H)
    coast = MH.load_coast(log=log)
    FI.draw_basemap(ax, coast, log=log)
    cmap = FS.cmap(CMAP_NAME)
    norm = Normalize(0.0, 1.0)
    j0, j1 = int(round((W_ + 180) * 240)), int(round((E_ + 180) * 240))
    i0, i1 = int(round((90 - N_) * 240)), int(round((90 - S_) * 240))
    F = np.full((i1 - i0, j1 - j0), np.nan)
    off = z["offsets"]
    hy = z["hyriv"]
    pos = {int(h): m for m, h in enumerate(hy)}
    fD = soil.set_index("hyriv").f_D
    for h in sA.hyriv:
        m = pos[int(h)]
        r_ = z["row"][off[m]:off[m + 1]].astype(np.int64) - i0
        c_ = z["col"][off[m]:off[m + 1]].astype(np.int64) - j0
        ok = (r_ >= 0) & (r_ < F.shape[0]) & (c_ >= 0) & (c_ < F.shape[1])
        F[r_[ok], c_[ok]] = float(fD[h])
    rgba = cmap(norm(np.where(np.isfinite(F), F, 0.0)))
    rgba[~np.isfinite(F), 3] = 0.0
    ax.imshow(rgba, extent=(W_, E_, S_, N_), origin="upper", interpolation="nearest", aspect="auto", zorder=MH.Z_DENSE)
    n_out = {"set A": 0, "other": 0}
    for m, h in enumerate(hy):
        row = soil[soil.hyriv == h].iloc[0]
        r_ = z["row"][off[m]:off[m + 1]].astype(np.int64)
        c_ = z["col"][off[m]:off[m + 1]].astype(np.int64)
        rmin, rmax, cmin, cmax = r_.min(), r_.max(), c_.min(), c_.max()
        g = np.zeros((rmax - rmin + 3, cmax - cmin + 3))
        g[r_ - rmin + 1, c_ - cmin + 1] = 1.0
        lat = 90 - (np.arange(rmin - 1, rmax + 2) + 0.5) / 240.0
        lon = -180 + (np.arange(cmin - 1, cmax + 2) + 0.5) / 240.0
        if lon.max() < W_ or lon.min() > E_ or lat.max() < S_ or lat.min() > N_:
            continue
        seta = int(row.set_a) == 1
        ax.contour(lon, lat, g, levels=[0.5], colors=OUT_SETA if seta else OUT_OTHER, linewidths=LW_SETA if seta else LW_OTHER,
                   zorder=MH.Z_DENSE + (0.3 if seta else 0.2))
        n_out["set A" if seta else "other"] += 1
    ax.set_xlim(W_, E_)
    ax.set_ylim(S_, N_)
    mA = master[master.set_a_pre_g1 == 1]
    mO = master[master.set_a_pre_g1 != 1]
    ax.scatter(mO.lon_mouth, mO.lat_mouth, s=4.5, facecolor="white", edgecolor="#555555", linewidths=0.45, zorder=MH.Z_DATA)
    ax.scatter(mA.lon_mouth, mA.lat_mouth, s=5, facecolor="black", edgecolor="white", linewidths=0.25, zorder=MH.Z_DATA + 0.1)
    bx = MH.deg_colorbar(ax, cmap, 0.0, 1.0, CBAR_LON[0], CBAR_LAT[0], CBAR_LON[1], CBAR_LAT[1], CBAR_TICKS, label=CBAR_LABEL, fmt="%.2f",
                         fs=FI.FS_LEGEND)
    cbar_box = (bx[0] - 0.08, bx[1] - 0.04, bx[2] + 0.08, bx[3] + 0.04)
    MH.deg_box(ax, *cbar_box)
    pts = np.column_stack([master.lon_mouth.to_numpy(float), master.lat_mouth.to_numpy(float)])
    labels = FI.place_sea_labels(fig, ax, coast, avoid=pts, log=log)
    # v4: a sea name closer than LABEL_GAP_MM to a spine is moved inward (house helper of Figures 2 and 10); v3 set 'Aegean' 0.5 mm from
    # the left spine beside the 36° N tick label
    spine_lab = keep_labels_off_spines(fig, ax, labels, coast, pts, log)
    leader = None
    mar = labels.get("Marmara", {})
    if mar.get("placed") and mar.get("on_land"):
        t_ = [t for t in ax.texts if t.get_gid() == MH.GID_BASEMAP and t.get_text().replace("\n", " ") == mar["text"]][0]
        x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t_)
        ex, ey = MARMARA_LEADER_END
        sx, sy = 0.5 * (x0 + x1) + 0.12, y0 - 0.02
        assert MH.mask_fraction(coast, ex - 0.03, ey - 0.03, ex + 0.03, ey + 0.03, "sea") >= 1.0 - 1e-9, "leader end is not sea"
        A_ = np.array([sx, sy]); B_ = np.array([ex, ey]); dd = B_ - A_
        tt = np.clip(((pts - A_) @ dd) / float(dd @ dd), 0.0, 1.0)
        dist = float(np.min(np.hypot(*(pts - (A_ + tt[:, None] * dd)).T)))
        if dist >= 0.15:
            ax.add_line(Line2D([sx, ex], [sy, ey], color=FI.NEUTRALS["sea_text"], linewidth=0.5, zorder=MH.Z_SEALABEL, gid=MH.GID_BASEMAP,
                               solid_capstyle="round"))
            leader = dict(start=(round(sx, 3), round(sy, 3)), end=(ex, ey), mouth_distance_deg=round(dist, 3))
        else:
            leader = dict(drawn=False, reason="leader passes %.3f degrees from a mouth" % dist)
    log("sea labels %s; Marmara leader %s" % ({k_: (v.get("text"), v.get("on_land")) for k_, v in labels.items()}, leader))
    la = letter_above(fig, ax, "(a)", MAP_X0, MAP_H)
    # key above the frame
    kx0 = MAP_X0 + 1.4
    kax = FI.add_axes_cm(fig, kx0, MAP_Y0 + MAP_H + 0.06, MAP_W - 1.4, 0.46)
    kax.set_xlim(0, MAP_W - 1.4)
    kax.set_ylim(0, 1)
    kax.axis("off")
    x = 0.0
    kitems = [("patch", cmap(norm(0.6)), OUT_SETA, "Set A catchment (filled)"), ("patch", "none", OUT_OTHER, "Set B or C catchment (outline)"),
              ("dot", "black", "white", "Set A mouth"), ("dot", "white", "#555555", "Other mouth")]
    for kind, fc, ec, lab in kitems:
        if kind == "patch":
            kax.add_patch(plt.Rectangle((x, 0.22), 0.42, 0.56, facecolor=fc, edgecolor=ec, linewidth=0.6))
            x += 0.52
        else:
            kax.scatter([x + 0.12], [0.5], s=5 if fc == "black" else 4.5, facecolor=fc, edgecolor=ec, linewidths=0.45 if fc == "white" else 0.25)
            x += 0.30
        t = kax.text(x, 0.5, lab, fontsize=FI.FS_LEGEND, va="center", ha="left")
        fig.canvas.draw()
        e = t.get_window_extent(fig.canvas.get_renderer())
        x += e.width / fig.dpi * 2.54 + 0.35
    assert x <= MAP_W - 1.4 + 0.35, "key wider than its strip (%.2f cm)" % x

    # (b) class composition
    axb = FI.add_axes_cm(fig, B_X0, ROW2_Y0, B_W, ROW2_H)
    ys = np.arange(len(SEA_ROWS))
    left = np.zeros(len(SEA_ROWS))
    for c, lab, col in CLASS_COLS:
        v = np.array([comp[s][c] for s, _ in SEA_ROWS])
        axb.barh(ys, v, left=left, height=0.62, color=col, edgecolor="white", linewidth=0.3, label=lab)
        left += v
    assert np.allclose(left, 1.0, atol=1e-9), left
    nb = {s: int(len(blk if s == "all" else blk[blk.sea == s])) for s, _ in SEA_ROWS}
    axb.set_yticks(ys)
    axb.set_yticklabels(["%s\n%d blocks" % (d, nb[s]) for s, d in SEA_ROWS], fontsize=FI.FS_LEGEND, linespacing=1.15)
    axb.invert_yaxis()
    axb.set_xlim(0, 1)
    axb.set_xticks([0, 0.5, 1.0])
    axb.set_xticklabels(["0", "0.5", "1"])
    axb.set_xlabel("Block mean share of catchment area", fontsize=FI.FS_LABEL)
    for s_ in ("top", "right"):
        axb.spines[s_].set_visible(False)
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    for (s, _), tl in zip(SEA_ROWS, axb.get_yticklabels()):
        if s == "all":
            continue
        e = tl.get_window_extent(ren)
        cx = e.x0 / fig.dpi * 2.54 - 0.20
        cy = (e.y0 + 0.72 * e.height) / fig.dpi * 2.54
        fig.patches.append(plt.Rectangle(cm2fig(fig, cx - 0.10, cy - 0.10), 0.20 / (WIDTH), 0.20 / HEIGHT, transform=fig.transFigure,
                                         facecolor=FS.sea_colour(s), edgecolor=EDGE_PT, linewidth=0.35, figure=fig))
    axb.legend(loc="upper left", bbox_to_anchor=cm2fig(fig, 0.25, ROW2_Y0 - 1.0), bbox_transform=fig.transFigure, ncol=2,
               fontsize=FI.FS_LEGEND, frameon=False, handlelength=1.1, handleheight=0.9, columnspacing=0.8, handletextpad=0.4, borderaxespad=0.0)
    lb = letter_above(fig, axb, "(b)", 0.25, ROW2_H)

    # (c) forest plot
    axc = FI.add_axes_cm(fig, C_X0, ROW2_Y0, C_W, ROW2_H)
    heads = []
    rowy = []
    yy = 1
    # v4: no 'P3' in the headings (the paper's P3 is the station pairing); parallel wording with the block counts of the tables
    head_txt = {"Family 1": "Family 1 (confirmatory, dependence and lag, %d blocks)" % n_f1,
                "Family 3": "Family 3 (confirmatory, amplification factors, %d blocks)" % n_f3,
                "checks": "Centroid lag checks (post hoc except the slope control)"}
    last = None
    spans = {}
    for f_ in forest:
        g = f_["group"]
        if g != last:
            heads.append((yy, head_txt[g]))
            yy += 1
            spans[g] = [yy, yy]
        last = g
        rowy.append(yy)
        spans[g][1] = yy
        yy += 1
    n_rows = yy
    assert n_rows - 1 == N_LINES_C, "panel (c) has %d lines, the layout expects %d" % (n_rows - 1, N_LINES_C)
    assert [g for g in dict.fromkeys(f_["group"] for f_ in forest)] == ["Family 1", "Family 3", "checks"]
    for g in ("Family 1", "Family 3"):
        a_, b_ = spans[g]
        rc_g, md_g = ref_lines[g]
        axc.fill_betweenx([a_ - 0.5, b_ + 0.5], -rc_g, rc_g, color="#ececec", lw=0, zorder=0.5)
        axc.vlines([-md_g, md_g], a_ - 0.5, b_ + 0.5, color="#555555", lw=0.6, linestyles=[(0, (1, 1.5))], zorder=0.6)
    for g, (a_, b_) in spans.items():
        axc.vlines([0.0], a_ - 0.5, b_ + 0.5, color="black", lw=0.5, zorder=0.7)
    for f_, y_ in zip(forest, rowy):
        if np.isfinite(f_["blo"]):
            axc.plot([f_["blo"], f_["bhi"]], [y_, y_], color="#a8a8a8", lw=3.6, solid_capstyle="butt", zorder=1.5)
        axc.plot([f_["flo"], f_["fhi"]], [y_, y_], color="black", lw=0.8, solid_capstyle="butt", zorder=2)
        for xe in (f_["flo"], f_["fhi"]):
            axc.plot([xe, xe], [y_ - 0.16, y_ + 0.16], color="black", lw=0.8, zorder=2)
        if f_["marker"] == "D":
            axc.scatter([f_["rho"]], [y_], s=15, marker="D", facecolor="black", edgecolor="black", linewidths=0.6, zorder=3)
        elif f_["marker"] == "o_open":
            axc.scatter([f_["rho"]], [y_], s=17, marker="o", facecolor="white", edgecolor="black", linewidths=0.8, zorder=3)
        elif f_["marker"] == "o_grey":
            axc.scatter([f_["rho"]], [y_], s=17, marker="o", facecolor="white", edgecolor=GREY_UNINF, linewidths=0.9, zorder=3)
        else:
            axc.scatter([f_["rho"]], [y_], s=17, marker="o", facecolor="black", edgecolor="black", linewidths=0.6, zorder=3)
    axc.set_ylim(n_rows - 0.4, 0.45)
    axc.set_xlim(*FOREST_X)
    axc.set_xticks([-1, -0.5, 0, 0.5, 1])
    axc.set_xticklabels([MINUS + "1", MINUS + "0.5", "0", "0.5", "1"])
    axc.set_yticks([])
    axc.set_xlabel("Partial Spearman " + MATH(r"\rho"), fontsize=FI.FS_LABEL)
    for s_ in ("top", "right", "left"):
        axc.spines[s_].set_visible(False)
    fig.canvas.draw()
    W_cm, H_cm = fig.get_figwidth() * 2.54, fig.get_figheight() * 2.54

    def ycm(yd):
        return axc.transData.transform((0, yd))[1] / fig.dpi * 2.54

    head_arts = []
    for y_, txt in heads:        # v4: headings left-aligned with the letter (c), in figure centimetres
        head_arts.append(fig.text(*cm2fig(fig, HEAD_X, ycm(y_)), txt, fontsize=FI.FS_LEGEND, style="italic", ha="left", va="center", zorder=4))
    fig.canvas.draw()
    head_right = max(t.get_window_extent(fig.canvas.get_renderer()).x1 for t in head_arts) / fig.dpi * 2.54
    assert head_right < COL_X[0] - 0.15, "a heading of (c) reaches the value columns (%.2f cm)" % head_right
    for f_, y_ in zip(forest, rowy):
        rich_text(fig, C_X0 - 0.12, baseline_for_centre(ycm(y_), FI.FS_LABEL), f_["pieces"], FI.FS_LABEL, ha="right",
                  colour=GREY_UNINF if f_["uninf"] else "#000000")
    # columns: headers straddling the heading row of Family 1 (line 2 on that row, line 1 above it) and values per row
    yh = ycm(float(heads[0][0])) + 0.12
    hdr = [("BH", MATH("q")), ("Rotation", MATH("p")), ("Rotation", MATH("q"))]
    for xc, (l1, l2) in zip(COL_X, hdr):
        fig.text(*cm2fig(fig, xc, yh + 0.02), l1, fontsize=FI.FS_LEGEND, ha="left", va="bottom")
        fig.text(*cm2fig(fig, xc, yh - 0.02), l2, fontsize=FI.FS_LEGEND, ha="left", va="top")
    for f_, y_ in zip(forest, rowy):
        yc = ycm(y_)
        for xc, v in zip(COL_X, (f_["q"], f_["p_rot"], f_["q_rot"])):
            if np.isfinite(v):
                fig.text(*cm2fig(fig, xc, yc), fmt_p(v), fontsize=FI.FS_LEGEND, ha="left", va="center",
                         color=GREY_UNINF if f_["uninf"] else "#000000")
    lc_ = letter_above(fig, axc, "(c)", HEAD_X, ROW2_H)
    key_c = ["Thin line: 90 % sampling interval of " + MATH(r"\rho") + " (Fisher " + MATH("z") + ")",
             "Grey bar: 90 % water-year bootstrap band (response noise, blocks fixed)",
             "Shading: critical |" + MATH(r"\rho") + "| at 0.05; dotted: minimum detectable effect at 80 % power (per family)",
             "Open grey dot: uninformative (response noise near or above the between-block variance)"]
    kt = fig.text(*cm2fig(fig, 6.35, ROW2_Y0 - 1.0), "\n".join(key_c), fontsize=FI.FS_LEGEND, ha="left", va="top", linespacing=1.3)
    fig.canvas.draw()
    kt_right = kt.get_window_extent(fig.canvas.get_renderer()).x1 / fig.dpi * 2.54
    assert kt_right <= WIDTH - 0.35, "key of (c) too wide (right edge %.2f cm)" % kt_right
    log("panel (c): %d lines, %.3f cm per line, headings to %.2f cm, key to %.2f cm, uninformative rows %s" % (
        n_rows - 1, ROW2_H / (n_rows - 0.4 - 0.45), head_right, kt_right, [f_["group"] + " " + f_["key"] for f_ in forest if f_["uninf"]]))

    # (d) to (g) partial residual plots
    sea_col = {s: FS.sea_colour(s) for s in SEAS3}
    lim0 = max(np.abs(ana_.res_f_D).max(), max(np.abs(ana_["res_" + r_[0]]).max() for r_ in RESP)) * 1.12
    ann_where = {}
    lims = {}
    for i, (resp, pcs, plain_) in enumerate(RESP):
        lim = lim0
        for attempt in range(6):
            axp = FI.add_axes_cm(fig, ROW3_X0[i], ROW3_Y0, ROW3_W, ROW3_H)
            xv = ana_.res_f_D.to_numpy(float)
            yv = ana_["res_" + resp].to_numpy(float)
            dr = dec[dec.response == resp].set_index("sea")
            xx = np.array([-lim, lim])
            axp.plot(xx, float(dr.loc["all", "slope"]) * xx, color="#555555", lw=0.7, zorder=2)
            for sea, col in sea_col.items():
                x_lo, x_hi, sl = float(dr.loc[sea, "x_min"]), float(dr.loc[sea, "x_max"]), float(dr.loc[sea, "slope"])
                axp.plot([x_lo, x_hi], [sl * x_lo, sl * x_hi], color=col, lw=1.0, zorder=2.2, solid_capstyle="butt")
            for sea, col in sea_col.items():
                mk = ana_.sea.to_numpy() == sea
                axp.scatter(xv[mk], yv[mk], s=S_PT, facecolor=col, edgecolor=EDGE_PT, linewidths=LW_PT, zorder=3)
            axp.axhline(0, color=FS.NEUTRALS["grid"], lw=0.4, zorder=1)
            axp.axvline(0, color=FS.NEUTRALS["grid"], lw=0.4, zorder=1)
            axp.set_xlim(-lim, lim)
            axp.set_ylim(-lim, lim)
            tk = [-20, -10, 0, 10, 20]
            axp.set_xticks([t for t in tk if abs(t) < lim])
            axp.set_yticks([t for t in tk if abs(t) < lim])
            axp.set_xticklabels([fmt(t, 0) for t in tk if abs(t) < lim])
            axp.set_yticklabels([fmt(t, 0) for t in tk if abs(t) < lim] if i == 0 else [])
            if i == 0:
                axp.set_ylabel("Response, rank residual", fontsize=FI.FS_LABEL)
            axp.set_xlabel("Soil share, rank residual", fontsize=FI.FS_LABEL)
            lt = letter_inset(fig, axp, "(%s)" % "defg"[i])
            fig.canvas.draw()
            ren = fig.canvas.get_renderer()
            if MH.data_hits(axp, lt.get_bbox_patch().get_window_extent(ren), pad=1.0) > 0:
                axp.remove(); lim *= 1.1; continue
            tr = tests[(tests.row_type == "test") & (tests.covariate == "f_D") & (tests.response == resp)].iloc[0]
            txt = "%s = %s\n%s = %s" % (MATH(r"\rho"), fmt(float(tr.rho_p)), MATH("q"), fmt_p(float(tr.q_BH)))
            placed = None
            for where, (xa, ya, ha, va) in (("top right", (0.96, 0.96, "right", "top")), ("bottom right", (0.96, 0.04, "right", "bottom")),
                                             ("bottom left", (0.04, 0.04, "left", "bottom"))):
                ta = axp.text(xa, ya, txt, transform=axp.transAxes, fontsize=FI.FS_LEGEND, ha=ha, va=va, zorder=4, linespacing=1.2, gid=MH.GID_LEGEND,
                              bbox=dict(boxstyle="square,pad=0.12", facecolor="white", edgecolor="none", alpha=1.0))
                fig.canvas.draw()
                if MH.data_hits(axp, ta.get_window_extent(fig.canvas.get_renderer()), pad=1.0) == 0:
                    placed = where
                    break
                ta.remove()
            if placed is None:
                axp.remove(); lim *= 1.1; continue
            ann_where[resp] = placed
            lims[resp] = lim
            break
        else:
            raise AssertionError("no free corner for the letter and the annotation of panel %s" % "defg"[i])
        # title above the axes (rich text, 8.5 pt, 7 pt subscripts)
        fig.canvas.draw()
        bb = axp.get_window_extent(fig.canvas.get_renderer())
        rich_text(fig, 0.5 * (bb.x0 + bb.x1) / fig.dpi * 2.54, bb.y1 / fig.dpi * 2.54 + 0.16, pcs, FI.FS_LABEL, ha="center")
    log("partial residual panels: axis limits %s; annotations %s" % ({k_: round(v, 2) for k_, v in lims.items()}, ann_where))
    # keys under row 3
    kx = FI.add_axes_cm(fig, 1.2, KEY_Y + 0.40, 15.6, 0.36)
    kx.set_xlim(0, 15.6)
    kx.set_ylim(0, 1)
    kx.axis("off")
    x = 0.0
    for sea, col in sea_col.items():
        kx.scatter([x + 0.12], [0.5], s=S_PT, facecolor=col, edgecolor=EDGE_PT, linewidths=LW_PT)
        t = kx.text(x + 0.3, 0.5, FS.sea_display(sea), fontsize=FI.FS_LEGEND, va="center", ha="left")
        fig.canvas.draw()
        x += 0.3 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi * 2.54 + 0.45
    kx.plot([x, x + 0.45], [0.5, 0.5], color="#555555", lw=0.7)
    t = kx.text(x + 0.55, 0.5, "all blocks", fontsize=FI.FS_LEGEND, va="center", ha="left")
    fig.canvas.draw()
    x += 0.55 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi * 2.54 + 0.25
    for j, col in enumerate(sea_col.values()):
        kx.plot([x + 0.16 * j, x + 0.16 * j + 0.12], [0.5, 0.5], color=col, lw=1.0, solid_capstyle="butt")
    kx.text(x + 0.55, 0.5, "within each sea (least-squares lines through the origin)", fontsize=FI.FS_LEGEND, va="center", ha="left")
    n_tie = int(((ana_.sea == "Black Sea") & (ana_.f_D == 0)).sum())
    x_tie = 1.2 + 0.0
    pieces_tie = [("The %d Black Sea blocks with " % n_tie, "rm"), ("f", "it"), ("D", "sub"),
                  (" = 0 share one rank residual of the soil share (column of points left of 0)", "rm")]
    rich_text(fig, x_tie, KEY_Y + 0.12, pieces_tie, FI.FS_LEGEND, ha="left")

    # ---------------------------------------------------------------------------------------------- checks and export
    raster = FI.rasterise_dense(ax)
    FI.outer_frame(fig)
    overl = text_overlaps(fig, log)
    assert not overl, "overlapping texts: %s" % overl[:6]
    frame = MH.assert_clear_of_frame(fig, log=log)
    chk = MH.check_layout(fig, ax, {"colour_bar": cbar_box}, coast, log=log)
    MH.assert_layout_ok(chk)
    assert all(v.get("placed") for v in labels.values()), labels
    chk["sea_labels"] = labels
    chk["marmara_leader"] = leader
    chk["text_overlap_pairs"] = len(overl)
    rec = FI.save_figure(fig, NAME, figures_dir=fig_dir, log=log, expect_width_cm="full", metadata=dict(Author="Anonymous"))
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)
    cvd_map = p2_cvd.colormap_report(cmap, n=8)
    f1 = tests[(tests.row_type == "test") & (tests.covariate == "f_D")]
    fdry = tests[(tests.row_type == "test") & (tests.covariate == "f_dry")]
    reading = rv[rv.row_type == "reading"]
    rs = rmeta["review_status"]
    drawn = [
        "(a) map, box %s to %s E and %s to %s N (degree ticks), land mask and coastline of the house basemap: the %d set A catchments filled by "
        "f_D (cleaned DSMW classes, share of the catchment soil area), colour map %s (uncut), range 0 to 1; %d set B-only and set C-only catchments "
        "inside the box outlined in grey (%s, %.2f pt); set A outlines %s, %.2f pt; %d set A mouths as black dots with a white edge, %d other mouths "
        "as small open circles; colour bar with ticks %s on the Syrian and Iraqi strip; sea names placed clear of the mouths, the Sea of Marmara "
        "on Thracian land with a leader into the sea; key and boxed letter above the frame" % (
            W_, E_, S_, N_, int(len(sA)), CMAP_NAME, n_out["other"], OUT_OTHER, LW_OTHER, OUT_SETA, LW_SETA, len(mA), len(mO),
            ", ".join("%.2f" % t for t in CBAR_TICKS)),
        "(b) horizontal stacked bars, block means of the class shares of the whole catchment area (shallow D, swelling or impeded D, dry, other "
        "soil, lake and non-soil) for the Black Sea (%d blocks), Sea of Marmara (%d), Aegean Sea (%d), Mediterranean Sea (%d) and all seas (%d); "
        "sea colour squares beside the names; block counts under the names" % tuple(nb[s] for s, _ in SEA_ROWS),
        "(c) forest plot in three groups under italic headings left-aligned with the letter: '%s' (f_D against log E, log E_storm, adjusted "
        "Kendall tau at l_c and centroid lag l_c) with its positive control (theta_Q on the same %d blocks; diamond; label 'Control: extremal "
        "index'); '%s' (f_D against ln A_null and ln A_season at the 1-year pair (Q, TWLd), combined sample, configuration S00 of the "
        "joint-return-period stage, drawn as log A) with its positive control on the same %d blocks (theta_Q; diamond); '%s' (open black "
        "circles: Black Sea only, Aegean and Mediterranean, without the Black Sea blocks east of 38 degrees E, slope control R7, coastline "
        "position control); filled black dots: tested responses; open grey dots with grey label and grey values: responses whose review "
        "status is uninformative (%s); per row the 90 %% sampling interval of rho_p (Fisher z; thin black line with end ticks) and, for the "
        "families and their controls, the 90 %% water-year bootstrap band (thick grey bar; P2 S00 bootstrap for Family 1 and both controls, the "
        "bootstrap of driver 80 for Family 3); light shading at |rho| <= the critical value at 0.05 and dotted lines at +/- the MDE at 80 %% power "
        "of each family's design, covering its control (Family 1: %.3f and %.3f, %d blocks, 3 controls; Family 3: %.3f and %.3f, %d blocks, 3 "
        "controls), none for the checks; BH q, rotation p and rotation q (BH over the family's rotation p) printed at the right, headers on the "
        "Family 1 heading row; f_dry rows not drawn (Families 2 and 4 empty)" % (
            head_txt["Family 1"], n_f1, head_txt["Family 3"], n_f3, head_txt["checks"],
            "; ".join("%s %s: %s" % (f_["group"], f_["key"], f_["status"]) for f_ in forest if f_["uninf"]), rc, md_, n_f1, rc3, md3, n_f3),
        "(d) to (g) rank residual of the response (log E, log E_storm, adjusted Kendall tau at l_c, l_c) against the rank residual of f_D for the "
        "%d blocks outside the Marmara, sea colours with dark edges; grey line: least squares through the origin over all blocks; coloured "
        "lines: least squares through the origin within each sea over the x range of that sea; boxed letters inset at the upper left; rho_p and "
        "q printed from the analysis table" % len(ana_),
        "numbers printed: (c) BH q, rotation p, rotation q; (d) to (g) rho_p and q_BH; read from tables/p2_soil_analysis_v1.csv (script 110), "
        "tables/p2_soil_analysis_review_v1.csv (script 113) and, for Family 3 and its control, tables/p2_soil_analysis_v2.csv (script 112) "
        "with the review statuses of tables/p2_soil_analysis_v2_meta_r2.json (script 112 v1.1)",
        "layout against v3: map %.2f x %.2f cm at %.2f cm from the left edge, as v2 and Figure 10 (v3 13.30 cm, centred), so the letter (a) "
        "aligns with the axes of (d); colour bar at 38.2 to 44.2 degrees E as in v2; panels (b) and (c) %.2f cm tall (v3 5.85 cm, 17.15 rows; "
        "v4 16.15 rows at %.3f cm, the column headers on the Family 1 heading row); panels (d) to (g) %.2f x %.2f cm (v2 and v3 3.20 x 3.10 cm)" % (
            MAP_W, MAP_H, MAP_X0, ROW2_H, PITCH_C, ROW3_W, ROW3_H),
        "notation: 'log' in (c) is the natural logarithm for both log E and log A (the table responses logE, logA_null and logA_season are "
        "natural logarithms); Family 3 is confirmatory (H6b, BH within the family); the figure does not use the pipeline stage name 'P3', "
        "because in the paper P3 is the station pairing of spec 2.4 (daily maximum within 25 km, Figures S1 and S2); Family 3 uses "
        "configuration S00 (surge at the P1 station)",
    ]
    counts = dict(set_a_catchments_filled=int(len(sA)), other_catchments_outlined=n_out["other"], set_a_mouths=int(len(mA)), other_mouths=int(len(mO)),
                  blocks_all=43, blocks_analysed=int(len(ana_)), forest_rows=len(forest), black_sea_blocks_tied_at_fD_0=n_tie)
    colours = {lab: col for _, lab, col in CLASS_COLS}
    colours.update({FS.sea_display(s): c for s, c in sea_col.items()})
    subst = [("%s %s" % (r.analysis, r.response)) for r in reading.itertuples() if int(r.substantive_change) == 1]
    flag_only = [("%s %s" % (r.analysis, r.response)) for r in reading.itertuples() if int(r.substantive_change) == 0 and int(r.changes_reading_v1) == 1]
    extra = dict(
        results_family1="; ".join("%s rho_p %s, Fisher interval %s to %s, bootstrap band %s to %s, q %s, p_rot %s, q_rot %s, pre-registered outcome %s, "
                                  "review status: %s" % (r.response, fmt(r.rho_p), fmt(iv.loc[r.response, "fisher_lo"]), fmt(iv.loc[r.response, "fisher_hi"]),
                                                         fmt(r.band_lo), fmt(r.band_hi), fmt_p(r.q_BH), fmt_p(r.p_rot), fmt_p(qrot.loc[r.response, "q_rot"]),
                                                         r.outcome, rs[r.response]["review_status"]) for r in f1.itertuples()),
        positive_control="theta_Q: rho_p %s, Fisher interval %s to %s, band %s to %s, p_FL %s, p_rot %s; %s; review status: %s" % (
            fmt(rc_.rho_p), fmt(iv.loc["theta_Q", "fisher_lo"]), fmt(iv.loc["theta_Q", "fisher_hi"]), fmt(rc_.band_lo), fmt(rc_.band_hi),
            fmt_p(rc_.p_FL), fmt_p(rc_.p_rot), rc_.outcome, rs["theta_Q"]["review_status"]),
        centroid_lag_by_sea="share of the residual covariance of f_D and l_c: Black Sea %s, Aegean %s, Mediterranean %s; within-sea residual r "
                            "%s, %s and %s; within-sea partial rho %s, %s and %s; without the Black Sea blocks east of 38 degrees E rho_p %s" % (
                                fmt(rs["lc"]["black_sea_cov_share"], 3), fmt(rs["lc"]["aegean_cov_share"], 3), fmt(rs["lc"]["mediterranean_cov_share"], 3),
                                fmt(rs["lc"]["r_within"]["Black Sea"]), fmt(rs["lc"]["r_within"]["Aegean"]), fmt(rs["lc"]["r_within"]["Mediterranean"]),
                                fmt(rs["lc"]["within_sea_rho"]["Black Sea"]), fmt(rs["lc"]["within_sea_rho"]["Aegean"]),
                                fmt(rs["lc"]["within_sea_rho"]["Mediterranean"]), fmt(rs["lc"]["rho_without_east_BS"])),
        family2="f_dry: testability gate not met (fewer than 8 of 39 blocks with a share of 0.05 or more); Family 2 empty; its rows are not drawn "
                "(descriptive rho_p in the analysis table: %s)" % ", ".join("%s %s" % (r.response, fmt(r.rho_p)) for r in fdry.itertuples()),
        sensitivities_substantive="changes of the q and rotation verdict or sign flips with |rho_p| >= 0.10 in both runs: %s" % ", ".join(subst),
        sensitivities_flag_only="pre-registered 'changes the reading' flag from sign flips of negligible correlations only: %s" % ", ".join(flag_only),
        denominators="(a) f_D is a share of the catchment soil area (lake and non-soil excluded); (b) shares of the whole catchment area with lake "
                     "and non-soil as one class; (b) shows block means, Table 3 v3 block medians",
        band_meaning=rmeta["band_note"],
        label_change="f_D is labelled 'shallow or swelling-clay soil share' (group D analogue); v1 read 'high-runoff soil share'",
        colour_map="%s uncut (house map for shares, p2_figstyle CMAP_USES); adjacent-level CIEDE2000 minimum at 8 levels %.2f; the checker "
                   "measures the same map" % (CMAP_NAME, cvd_map["worst"]),
        overplotting="five other mouths on the Georgian coast near 41.6 degrees E and the Burgas set C pair (HYRIV 20559303 and HYRIV 20559574; "
                     "overlapping catchments, 4,167 shared cells) overlap at print size; markers reduced",
        label_status="Figure S4 label provisional (after S1 workflow, S2 pairing and screen, S3 robustness matrix)",
        design_status="PROPOSED defaults D22 to D26 of the design note; the soil analysis was designed after the P2 results were read; tests run "
                      "before spec r12; the l_c checks other than R7 are post hoc (review of 26 September 2026); the P3 extension (Family 3) was "
                      "fixed in 12.7 before any P3 result existed and run by script 112 after the P3 run of 26 September 2026",
        raster_layers=str(raster), frame_check=str(frame)[:300], previous_version="figS04_catchment_soil_ijc_v1 (script 111), kept")
    p3rs = v2meta["review_status"]
    prim = {r_: float(p3t.loc[r_, "rho_p"]) for r_ in p3t.index}
    s3_sub = [r_ for r_ in p3s.itertuples() if int(r_.substantive_change) == 1]
    s3_flag = [r_ for r_ in p3s.itertuples() if int(r_.substantive_change) == 0 and int(r_.changes_reading) == 1]
    extra.update(
        stage_name="'P3' in these notes and in the analysis table (row types p3_, stage 'P3 H6b') names the joint-return-period stage of the "
                   "pipeline (driver 80); the figure does not use it, because in the paper P3 is the station pairing of spec 2.4 (daily maximum "
                   "within 25 km; Figures S1 and S2); Family 3 uses configuration S00, whose surge comes from the P1 station",
        results_family3="; ".join("%s rho_p %s, Fisher interval %s to %s, water-year bootstrap band (driver 80) %s to %s, q %s, p_rot %s, q_rot %s, "
                                  "Delta R2 %s, reliability ratio %s, pre-registered outcome %s, review status: %s" % (
                                      resp, fmt(p3t.loc[resp, "rho_p"]), fmt(p3t.loc[resp, "fisher_lo"]), fmt(p3t.loc[resp, "fisher_hi"]),
                                      fmt(p3t.loc[resp, "band_lo"]), fmt(p3t.loc[resp, "band_hi"]), fmt_p(p3t.loc[resp, "q_BH"]),
                                      fmt_p(p3t.loc[resp, "p_rot"]), fmt_p(p3t.loc[resp, "q_rot"]), fmt(p3t.loc[resp, "delta_R2"], 3),
                                      fmt(p3t.loc[resp, "lambda_rel"]), p3t.loc[resp, "outcome"], p3rs[resp]) for resp, _, _ in RESP_P3),
        family3_design="configuration S00 of the joint-return-period stage, pair (Q, TWLd), 1-year level, combined sample; %d of the 59 set A "
                       "mouths dropped for extrapolation_flag 1 before the block means; %d blocks outside the Marmara (%s); critical |rho| %.3f "
                       "and MDE %.3f; design note 12.7; drop geography (analysis meta r2): %s" % (
                           v2meta["drop"]["n_dropped"], v2meta["block_rule"]["n_outside_marmara"],
                           ", ".join("%s %d" % (s, n) for s, n in v2meta["block_rule"]["per_sea"].items()), rc3, md3, v2meta["drop"]["geography"]),
        positive_control_p3_blocks="theta_Q on the %d Family 3 blocks, drawn in (c) under Family 3 (diamond): rho_p %s, Fisher interval %s to %s, "
                                   "band %s to %s (P2 S00 bootstrap), p_FL %s, p_rot %s; %s; review status: %s" % (
            int(p3c.n_blocks), fmt(p3c.rho_p), fmt(p3c.fisher_lo), fmt(p3c.fisher_hi), fmt(p3c.band_lo), fmt(p3c.band_hi), fmt_p(p3c.p_FL), fmt_p(p3c.p_rot),
            p3c.outcome, p3rs["theta_Q"]),
        family4="f_dry on the Family 3 blocks: testability gate not met (%d of %d blocks with a share of 0.05 or more); Family 4 empty; rows not drawn "
                "(descriptive rho_p in the analysis table v2: %s)" % (
                    int(a2[(a2.row_type == "p3_collinearity") & (a2.covariate == "f_dry")].n_ge_share.iloc[0]), int(r3_.n_blocks),
                    ", ".join("%s %s" % (r_, fmt(p3f4.loc[r_, "rho_p"])) for r_ in p3f4.index)),
        sensitivities_family3="; ".join("%s %s rho_p %s (p_rot %s)" % (r_.analysis.replace("p3_", ""), r_.response, fmt_small(float(r_.rho_p)),
                                                                        fmt_p(r_.p_rot)) for r_ in p3s.itertuples()),
        sensitivities_family3_substantive="changes of the q and rotation verdict or sign flips with |rho_p| >= 0.10 in both runs: %s" % (
            ", ".join("%s %s (rho_p %s in the primary run, %s)" % (r_.analysis.replace("p3_", ""), r_.response, fmt_small(prim[r_.response]),
                                                                   fmt_small(float(r_.rho_p))) for r_ in s3_sub) or "none"),
        sensitivities_family3_flag_only="pre-registered 'changes the reading' flag (design note 12.5: sign change or a different verdict) from "
                                        "sign flips of negligible correlations only: %s" % (
            ", ".join("%s %s (rho_p %s in the primary run, %s)" % (r_.analysis.replace("p3_", ""), r_.response, fmt_small(prim[r_.response]),
                                                                   fmt_small(float(r_.rho_p))) for r_ in s3_flag) or "none"),
        ijc_file_checks="PNG, PDF and this notes file: %s (code/88_p2_ijc_fig_checks.py; report %s; run by the script on a draft of this file that "
                        "differs only in this count, then repeated on the delivered files with the same counts); PNG and PDF at export, before "
                        "the notes existed: %d fail, %d warn, %d pass, %d info" % (
                            TALLY_MARK, "REPORTPATH", rec["ijc_checks"]["fail"], rec["ijc_checks"]["warn"], rec["ijc_checks"]["pass"],
                            rec["ijc_checks"]["info"]),
        revision="v4 (26 September 2026, review of v3): (c) headings without 'P3' ('Family 1 (confirmatory, dependence and lag, 39 blocks)', "
                 "'Family 3 (confirmatory, amplification factors, 33 blocks)'); Family 3 directly after Family 1, each family with its own "
                 "positive control (new: theta_Q on the 33 Family 3 blocks); uninformative responses (log E, log A_null) as open grey dots with "
                 "grey label and values, keyed; column headers on the Family 1 heading row; map back to 14.95 cm (v2, Figure 10) with the Aegean "
                 "Sea label on one line; (d) to (g) 2.65 cm tall; notes: Family 3 reading flags, HYRIV ids, separators, checker tally of the "
                 "delivered files",
        previous_version="figS04_catchment_soil_ijc_v3 (script 115), v2 (script 114) and v1 (script 111), kept",
        sea_labels_off_spines="sea names at least %.1f mm from every map spine (keep_labels_off_spines, copied from script 105): %s" % (
            LABEL_GAP_MM, "; ".join("%s: smallest gap %.2f mm%s" % (k_, v["min_gap_mm"], (", moved %s degrees" % (v["moved"]["shift_deg"],)) if v["moved"] else "")
                                    for k_, v in spine_lab.items())))
    rep = C.fresh(os.path.join(fig_dir if args.scratch else C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (NAME.replace("_ijc", ""), rec["version"])))
    extra["ijc_file_checks"] = extra["ijc_file_checks"].replace("REPORTPATH", rep.replace("\\", "/"))
    notes_kw = dict(drawn=drawn, data_files=[SOIL, ANALYSIS, REVIEW, ANALYSIS_V2, ANALYSIS_V2_META_R2, MASKS, MASTER], counts=counts, colours=colours,
                    colormaps=[CMAP_NAME], layout_checks=chk, script=SCRIPT, extra=extra, values=vals)
    notes, summ, path = write_notes_checked(rec, notes_kw, rep, log)
    log("IJC checker on the three files: %d fail, %d warn, %d pass, %d info; report %s%s" % (
        summ["fail"], summ["warn"], summ["pass"], summ["info"], path, ("; warnings: %s" % summ["warn_rows"]) if summ["warn_rows"] else ""))
    assert summ["fail"] == 0, summ["fail_rows"]
    log("=== done in %.1f s: %s, %s" % (time.time() - t0, rec["png"], rec["pdf"]))
    print(rec["png"])
    print(rec["pdf"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
