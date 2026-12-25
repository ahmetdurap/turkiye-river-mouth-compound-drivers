"""89_p2_ijc_fig01_study_area.py  Figure 1 of this study for the paper: study area and
station pairing of the 77 sea-like river mouths of Türkiye and its neighbours (compound flood drivers at the river mouths of Türkiye).

Version
  v3 (24 September 2026, review round 2). The v2 script is kept as code/_prev/89_p2_ijc_fig01_study_area_prev_review2.py and its
  outputs (figures/IJC/fig01_study_area_ijc_v2.*, tables/IJC/figvalues/p2_fig01_study_area_ijc_values_v2.*) are kept unchanged.
  Changes from v2, one per review item:
    1. The set A medians are cross-checked against the latest Table 2 values file at run time (highest version of
       tables/IJC/figvalues/p2_table02_mouths_by_sea_values_v<k>.csv, v3 on 24 September 2026); the file used is named in the log,
       the notes and the values meta.
    2, 7. Map markers that cannot be told apart at print (the centre of the smaller marker lies so far inside the larger one that
       more than three quarters of its diameter along the line of centres is covered; area-equivalent radii plus half the edge) are
       displaced: the smaller marker is drawn beside the larger one, joined to its mouth by a thin black leader drawn below the markers;
       the true and the drawn positions are in the values table and the notes. Asserted: no such pair remains, and no dam glyph lies
       on a marker drawn above its own marker.
    3. Swarm of (b) to (d): the clearance of SWARM_GAP_PT is now a hard rule (every pair of a row at least 0.3 pt apart, asserted);
       the offsets come from the greedy swarm followed by a pairwise vertical relaxation inside the half-width, and the half-width of
       each row and panel is the smallest one (0.25 pt steps) at which the rule holds.
    4, 8. Strait channels: the smoothing window is the largest one (7, 5, 3, 1 vertices) whose drawn line keeps every sample on
       water pixels of the mask (asserted); coast-grey edges of 0.3 pt on both sides of the segments that lie between two coasts
       (first land pixel within 0.85 pt on both sides along the segment normal), so that the channel reads as water like the other
       coasts; the Bosphorus line runs on into open Black Sea water (29.15° E 41.30° N); the notes give stroke lengths (not strait
       lengths), the ends of each line and the station dots near the lines. The station dots stay above the channels (not hidden).
    5. The Dardanelles entrance under the Karamenderes marker 20614993 is reported (not changed): moving or covering the marker would
       move or hide data; the decision is the author's.
    6. (c) and (d) share one log axis, 0.2 to 70 km.
    9. Notes: numbers of four or more digits with thousands separators outside the json block (identifiers, years, hashes and
       file names excepted); the notes are assembled in the scratch folder by p2_figstyle_ijc.write_notes and written once.
    10. The 25 km lines of (c) and (d) are labelled "25 km radius"; the map key names the shapes in full (Distant pairing,
       Incomplete basin).
  v2 (24 September 2026, review round 1), kept as code/_prev/89_p2_ijc_fig01_study_area_prev_review2.py.
  The v1 script is kept as code/_prev/89_p2_ijc_fig01_study_area_prev_review1.py and its
  outputs (figures/IJC/fig01_study_area_ijc_v1.*, tables/IJC/figvalues/p2_fig01_study_area_ijc_values_v1.*) are kept unchanged.
  Changes of v2 from v1, one per review item:
    1. Sea medians of (b) to (d) over set A (set_a_pre_g1 = 1, spec 2.3 primary set), the basis of IJC Table 2; the key reads
       "Set A median"; the medians are asserted equal to tables/IJC/figvalues/p2_table02_mouths_by_sea_values_v2.csv.
    2. The notes give the drawn map marker areas (base size of p2_figstyle.marker_size_upland times the shape factor of
       p2_figstyle.mouth_style) and the factors; the base range is given beside it.
    3. The median is drawn as two short ticks above and below the row, outside the swarm envelope, so that no marker is covered;
       asserted by a clearance test in print points.
    4. Rows of the strip panels have their own heights (in points): the swarm half-width of a row is the smallest one (0.25 pt
       steps) at which no two markers of that row overlap in any of (b) to (d), with conservative marker radii (circumradius of
       the shape plus half the edge); asserted: 0 overlapping pairs.
    5. Bosphorus and Dardanelles: a sea-coloured channel stroke along the widest water path of the land mask (Dijkstra on the mask
       pixels, cost rising near land) is drawn over the coastline strokes; the straits are tested open on the rendered image
       (sea-like pixels, 8- and 4-connectivity) with and without the data layers, and on the final PNG.
    6. Map keys: membership glyphs that name no single sea (Set A: a circle in four quarters of the four sea colours; Set B only:
       white circle with a ring in four quarters of the sea colours and the dark outer ring; Set C only: grey circle), all at one
       size; shape keys as black outlines on white; dam glyph on a white circle.
    7. Open (set B only) markers get a black outer ring of 0.35 pt outside the sea-colour edge (contrast against land, sea and
       white), on the map and in the strips, and are drawn above the set A markers.
    8. Sea of Marmara: the label stays on Thracian land (no sea-only position at 7 pt) and a thin leader line points from it to
       open water of the Sea of Marmara, clear of every station dot and mouth marker.
    9. Reference lines explained: "P3 radius" at the top of the 25 km lines of (c) and (d); "Upland threshold" key in (b).
    10. Panel (d) on its own axis, 0.9 to 70 km (the smallest P2 distance is 1.13 km).
    11. Values meta: station numbers defined as indices of the 43,119-station GTSM set (İzmit P1 and P2 are not in the script 67
        cache; column station_in_cache67).
    12. Notes: widths recorded as the spec gives them (8.3 and 17.0 cm, provisional), paths with forward slashes, the file-check
        count stated with its scope (export check on PNG and PDF; the complete report of PNG, PDF and notes in review/).

Purpose
  Figure 1 of design_spec_paper2_2026-09-11_r9.md (section 6, figure 1: mouths by upland area and flags, paired stations, sea labels)
  at the IJC full width of 17.0 cm (provisional width, spec r9, retarget section, consequence 2), with the IJC style layer
  code/p2_figstyle_ijc.py (fonts at least 7 pt, Arial) and the batch 1 map helpers code/p2_map_helpers.py:
    (a) map of the 77 set C mouths of tables/p2_outlets_master_v4.csv, marker area by upland area, fill by membership, shape by the
        reason for leaving set A, dam glyph at the centre (p2_figstyle marker convention), the GTSM stations of the script 67 cache
        inside the map box as small grey dots, HydroRIVERS reaches of at least 1,000 km2 upland area, the four sea names; keys only
        on empty land outside Türkiye (Syrian and Iraqi strip; Georgian zone north of the border).
    (b) upland area (km2, log axis) of every mouth, one row per sea, set A median ticks, dotted line at 500 km2 (spec 2.3).
    (c) distance (km, log axis) from every mouth to its P1 station (p1_km, spec 2.4), set A median ticks, dotted line at 25 km.
    (d) as (c) for the P2 station (p2_km) on the same axis as (c).
  Only inputs are described; no P2 or P3 result (dependence, null, copula, return period) is read or drawn (gate G2).

Checks in the script
  p2_map_helpers.check_layout on the map (key boxes inside strict legend zones, land pixels only, no sea pixel, no data pixel, no
  data artist, key artists inside their boxes, no overlapping key texts, panel letter clear of data) and on the strip letters; render
  tests of the in-panel keys of (b) to (d); no two drawn texts overlap; every text clear of the outer frame; land raster straits open
  (draw_basemap, export_figure); rendered-image straits open with the data hidden; channel lines on water pixels; median ticks clear
  of every marker; swarm pairs at least SWARM_GAP_PT apart; no non-separable map marker pair after the displacements; no dam glyph on
  another marker; displaced markers and leaders clear of other markers, keys, labels and the panel letter; Sea of Marmara leader clear
  of data; every drawn station within 25 km of a mouth; set A medians equal to the latest IJC Table 2 values; figure height at most
  16 cm (brief); IJC live check and file checks through p2_figstyle_ijc.save_figure; notes numbers with thousands separators.

Inputs (read only; paths from code/p2_config.py)
  <P2_ROOT>/tables/p2_outlets_master_v4.csv            (OUTPUTS["OUTLETS_MASTER_V4"])
  <P2_ROOT>/cache/gtsm_mouth_stations_daily_1980_2024.npz (CACHE67; keys lon, lat and
                                                                                                        station_index only)
  <P2_ROOT>/cache/p2_coast_box_v1.npz                  (OUTPUTS["COAST_CACHE_V1"])
  <P2_ROOT>/cache/p2_river_lines_v1.npz                (OUTPUTS["RIVER_LINES_V1"])
  <P2_ROOT>/tables/IJC/figvalues/p2_table02_mouths_by_sea_values_v<k>.csv, latest k
                                                                        (cross-check of the set A medians only; v3 on 24 September 2026)
Outputs (never overwritten; the version rises when a name exists)
  figures/IJC/fig01_study_area_ijc_v<k>.png (300 dpi) and .pdf (vector, land raster at 300 dpi, Arial embedded)
  figures/IJC/fig01_study_area_ijc_v<k>_notes.md (factual content record, no caption)
  tables/IJC/figvalues/p2_fig01_study_area_ijc_values_v<k>.csv and _meta.json (every plotted number with its source)
  logs/89_p2_ijc_fig01_study_area.log (timestamped, appended)
Spec sections
  design_spec_paper2_2026-09-11_r9.md: retarget section (IJC widths and figure budget), 2.3 (outlet scope, sets A, B, C, flags),
  2.4 (station pairing P1, P2, P3, 25 km radius), 6 (figure 1, house figure rules).
Usage
  python -B code/89_p2_ijc_fig01_study_area.py
  options: --figures-dir DIR and --values-dir DIR (scratch trials), --name NAME (default fig01_study_area_ijc)

Created 24 September 2026 (IJC batch, item fig01); v2 and v3 the same day after review rounds 1 and 2. Python 3.14, numpy, pandas, scipy,
matplotlib, Pillow, PyMuPDF; the this study modules p2_config, p2_figstyle, p2_figstyle_ijc, p2_map_helpers (imported, not edited).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import glob
import json
import time
import heapq
import tempfile
import argparse
from itertools import combinations

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
sys.path.insert(0, _P2 + "/code")
import numpy as np
import pandas as pd
from scipy import ndimage
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.markers import MarkerStyle
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, NullLocator, LogLocator
from matplotlib.transforms import Bbox, ScaledTranslation, blended_transform_factory
from matplotlib.colors import to_rgb
import p2_config as C
import p2_figstyle_ijc as FI
import p2_map_helpers as MH

SCRIPT = "89_p2_ijc_fig01_study_area.py"
SCRIPT_VERSION = "v3 (24 September 2026, review round 2)"
MASTER = C.OUTPUTS["OUTLETS_MASTER_V4"]
CANDIDATES = C.CACHE67
TABLE02_GLOB = FI.FIGVALUES_IJC + "/p2_table02_mouths_by_sea_values_v*.csv"


def latest_table02(pattern=TABLE02_GLOB):
    """the Table 2 values file of the highest version (v<k>, then _r<n>) at run time, with every version found."""
    found = []
    for p in glob.glob(pattern):
        m = re.search(r"_values_v(\d+)(?:_r(\d+))?\.csv$", os.path.basename(p))
        if m:
            found.append(((int(m.group(1)), int(m.group(2) or 1)), p.replace("\\", "/")))
    assert found, "no Table 2 values file matches %s" % pattern
    found.sort()
    return found[-1][1], [os.path.basename(p) for _, p in found]


TABLE02_VALUES, TABLE02_FOUND = latest_table02()
RIVER_MIN_UPLAND_KM2 = 1000.0
SIZE_KEY_KM2 = (500.0, 5000.0, 50000.0)
SCOPE_UPLAND_KM2 = 500.0                     # spec 2.3: companion reconstruction export outlets have an upland area of at least 500 km2
N_GTSM_ALL = 43119                           # stations of the GTSM archive (spec 2.4; station numbers are 0-based indices into this set)
POOL_STYLE = dict(marker="o", s=1.8, facecolor=FI.NEUTRALS["reference"], edgecolor="none", linewidth=0.0)
SIZE_KEY_STYLE = dict(marker="o", facecolor="#ffffff", edgecolor="#000000", linewidth=0.45)
SHORT_FLAG = {"Lagoon": "Lagoon", "Distant pairing": "Distant pairing", "Incomplete basin": "Incomplete basin", "Dam-regulated": "Dam"}
POOL_LABEL = "GTSM station"
POOL_DEFINITION = "GTSM stations of the script 67 cache inside the map box, each within %s km of at least one of the 77 mouths" % FI.fmt_thousands(C.PAIR_RADIUS_KM)
RIVER_LW = 0.5                               # river lines on the map and in the key (points)
STRIP_LON = (37.6, 45.3)                     # house rule: Syrian and Iraqi strip south of 36.55° N between 37.6° E and 45.3° E
STRIP_KEY_LON0 = 37.65
KEY_TEXT_MARGIN_DEG = 0.02                   # key texts at least this far inside their key box
MARMARA_LAND_REGION = (26.1, 40.95, 28.4, 41.95)
XTICKS_MAP = np.arange(26.0, 44.0 + 1e-9, 2.0)   # even degrees; no label at the frame longitude 45° E
IZMIT = 20597551                             # the distant-pairing mouth (spec 2.4)

# map keys and open markers
S_KEY = 22.0                                 # one glyph area (pt2) for every membership and shape key (set A size of the convention)
KEY_SHAPE_LW = 0.6                           # shape keys: black outline on white
QUARTERS = {"Black Sea": (90, 180), "Marmara": (0, 90), "Aegean": (180, 270), "Mediterranean": (270, 360)}   # key glyph quarters
RING_EXTRA_PT = 0.35                         # black outer ring of the open (set B only) markers, outside the sea-colour edge
SETB_LW = float(FI.MOUTH_MARKERS["set_b_only"]["lw"])
RING_LW = SETB_LW + 2.0 * RING_EXTRA_PT      # underlay stroke; the marker on top covers all but the outer 0.35 pt
Z_SETB = FI.MOUTH_MARKERS["set_a"]["zorder"] + 0.05   # open markers above the set A markers, below the dam glyph (3.7)

# straits and the Sea of Marmara leader
CHANNEL_LW = 1.1                             # sea-coloured channel stroke (points) along a water path of the mask through each strait
CHANNEL_EDGE_LW = 0.3                        # coast-grey edge on each side of the channel where the mask water is narrower than the channel
CHANNEL_EDGE_COLOUR = FI.NEUTRALS["coast"]
SMOOTH_WINDOWS = (7, 5, 3, 1)                # moving-average windows tried in turn; the largest whose line keeps to water pixels is used
CHANNEL_SAMPLE_PX = 0.25                     # sampling step (mask pixels) of the water test of a drawn channel line
CHANNEL_K = 6.0                              # Dijkstra cost per mask pixel step: 1 + K / (distance to land in mask pixels)
CHANNEL_ENDS = {"Bosphorus": ((29.00, 40.995), (29.15, 41.30)), "Dardanelles": ((26.70, 40.44), (26.08, 40.04))}   # ends in open water
CHANNEL_BOXES = {"Bosphorus": (28.95, 40.98, 29.25, 41.33), "Dardanelles": (26.00, 39.95, 26.80, 40.50)}   # v3: Bosphorus line into open Black Sea water
Z_CHANNEL = MH.Z_COAST + 0.05                # above the coastline strokes, below rivers, stations and mouths
STRAIT_NEAR_DEG = 0.15                       # mouths this close to a channel vertex are hidden in one diagnostic render
RENDER_SEEDS = {"Black Sea": (29.6, 41.5), "Sea of Marmara": (28.0, 40.75), "Aegean Sea": (25.5, 39.5)}   # p2_map_helpers.STRAIT_SEEDS
LUM_LEVELS = (160.0, 180.0, 200.0)
LEADER_LW, LEADER_COLOUR = 0.45, FI.NEUTRALS["sea_text"]
LEADER_SEA_REGION = (27.3, 40.55, 28.9, 40.97)
LEADER_SEA_MARGIN_DEG = 0.10                 # leader end at least this far from any land pixel of the mask (well inside the sea)
LEADER_CLEAR_PT = 0.8                        # gap between the leader and any station dot or mouth marker

# displaced map markers (review round 2, items 2 and 7)
SEPARABLE_FRAC = 0.75                        # a pair is non-separable when more than this share of the smaller marker's diameter along the
                                             # line of centres lies inside the larger marker: centre distance < Q_large - (2 f - 1) Q_small
DISP_LEADER_VIS_PT = 2.0                     # visible leader between the edge of the covering marker and the edge of the displaced marker
DISP_STEP_DEG = 5                            # candidate directions around the covering marker
DISP_EXTRA_PT = (0.0, 1.0, 2.0, 3.0, 4.0)    # extra distance tried when no direction is free
DISP_CLEAR_PT = 0.5                          # displaced marker at least this far from every other marker (conservative outlines)
DISP_LEADER_CLEAR_PT = 0.3                   # displacement leader at least this far from every marker except its own two
DISP_LW, DISP_COLOUR = 0.5, "#000000"
Z_DISP_LEADER = FI.MOUTH_MARKERS["set_c_only"]["zorder"] - 0.05   # below every mouth marker, above the station dots
POOL_R_PT = 0.5 * np.sqrt(1.8)               # radius of a station dot (POOL_STYLE s = 1.8 pt2)

# strip panels (b) to (d); y in print points from the top of the axes (negative downward)
S_STRIP = 12.0                               # marker area (pt2) of the mouths in the strip panels
SWATCH_S = 22.0                              # sea swatch beside the sea names (set A circle size of the convention)
SWARM_GAP_PT = 0.3                           # clearance between the markers of a row (hard rule, asserted)
HALF_STEP_PT, HALF_CAP_PT = 0.25, 40.0       # search of the swarm half-width of a row
SWARM_CAND_FRAC = 0.125                      # greedy candidate offsets in steps of this share of the largest marker radius
RELAX_ITERS, RELAX_RATE = 4000, 0.6          # pairwise vertical relaxation of the greedy offsets inside the half-width
TICK_GAP_PT, TICK_LEN_PT, TICK_LW, TICK_COLOUR = 0.8, 3.2, 1.0, "#000000"
ROW_PAD_PT = 1.0                             # between a median tick end and the row boundary
MIN_ROW_HALF_PT = 12.0                       # room for the two-line sea names
HEAD_PT, FOOT_PT = 25.0, 2.0                 # head room (panel letter, keys, reference labels) and foot room
KEY_ROW_Y = (-7.5, -17.5)                    # key rows of (b) in the head room
REF_LW, REF_COLOUR = 0.6, FI.NEUTRALS["reference"]
REF_DASH = (0, (1.0, 1.4))
BAND_COLOUR = FI.NEUTRALS["grid"]
KEY_GID = "p2_ijc_strip_key"                 # in-panel keys of the strip panels: tested by key_clear, not by check_layout
SEA_TICK_LABEL = {"Black Sea": "Black Sea", "Marmara": "Sea of\nMarmara", "Aegean": "Aegean Sea", "Mediterranean": "Mediterranean\nSea"}
UPLAND_XLIM, UPLAND_TICKS = (400.0, 100000.0), (500.0, 5000.0, 50000.0)
P1_XLIM, P1_TICKS = (0.2, 70.0), (0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0)
P2_XLIM, P2_TICKS = P1_XLIM, P1_TICKS         # (c) and (d) share one axis (review round 2, item 6)
REF_LABEL = "25 km radius"
REF_LABEL_MARGIN_PT = 1.5                    # the label is shifted left when centring it on the line would bring it closer to the right spine
STRIPS = (("b", "upland_km2", "Upland area (%s)" % FI.unit_label("km2"), UPLAND_XLIM, UPLAND_TICKS, SCOPE_UPLAND_KM2, "km2", None),
          ("c", "p1_km", "Distance to P1 station (km)", P1_XLIM, P1_TICKS, float(C.PAIR_RADIUS_KM), "km", REF_LABEL),
          ("d", "p2_km", "Distance to P2 station (km)", P2_XLIM, P2_TICKS, float(C.PAIR_RADIUS_KM), "km", REF_LABEL))

# figure geometry (cm)
W_CM = FI.WIDTH_FULL_CM
MAX_H_CM = 16.0                              # brief: height at most about 16 cm
MAP_L, MAP_R, MAP_T = 1.10, 0.25, 0.15
GAP_MAP_STRIPS = 0.66
STRIP_B = 1.00
STRIP_L, STRIP_R, STRIP_GAP = 2.25, 0.25, 0.38

ap = argparse.ArgumentParser()
ap.add_argument("--figures-dir", default=FI.FIGURES_IJC)
ap.add_argument("--values-dir", default=FI.FIGVALUES_IJC)
ap.add_argument("--name", default="fig01_study_area_ijc")
ap.add_argument("--debug-dir", default=None, help="scratch folder for a render of the map when a strait test fails (trials only)")
args = ap.parse_args()

T0 = time.time()
log = FI.logger("89_p2_ijc_fig01_study_area")
log("=== %s %s %s" % (SCRIPT, SCRIPT_VERSION, " ".join(sys.argv[1:])))
INPUTS = {"outlets_master_v4": MASTER, "gtsm_mouth_stations_cache67": CANDIDATES,
          "coast_cache_v1": C.OUTPUTS["COAST_CACHE_V1"], "river_lines_v1": C.OUTPUTS["RIVER_LINES_V1"],
          "table02_values_latest_crosscheck": TABLE02_VALUES}
FI.assert_allowed_inputs(list(INPUTS.values()))
log("Table 2 values files found: %s; cross-check against the latest, %s" % (", ".join(TABLE02_FOUND), os.path.basename(TABLE02_VALUES)))


# ------------------------------------------------------------------------------------------------ helpers
def fwd(p):
    return str(p).replace("\\", "/")


def load_candidates(path, box):
    """(lon, lat, station_index) of the script 67 stations inside the box, and the number in the file (keys lon, lat, station_index)."""
    z = np.load(path, allow_pickle=False)
    x = z["lon"].astype(np.float64); y = z["lat"].astype(np.float64); idx = z["station_index"].astype(np.int64)
    W, E, S, N = box
    m = (x >= W) & (x <= E) & (y >= S) & (y <= N)
    return x[m], y[m], idx[m], int(x.size)


def strict_zones(box):
    """p2_map_helpers legend zones clipped to the box, the Syrian and Iraqi strip restricted to STRIP_LON (as scripts 84 and 86)."""
    z = dict(MH.legend_zones(box))
    x0, y0, x1, y1 = z["syria_iraq_strip"]
    z["syria_iraq_strip"] = (max(x0, STRIP_LON[0]), y0, min(x1, STRIP_LON[1], box[1]), y1)
    return z


def nearest_mouth_km(lon, lat, mlon, mlat):
    """haversine distance (km, p2_config.EARTH_DIAMETER_KM as scripts 67 and 68) from every point to its nearest mouth."""
    r = C.EARTH_DIAMETER_KM / 2.0
    lo1, la1 = np.radians(np.asarray(lon, float))[:, None], np.radians(np.asarray(lat, float))[:, None]
    lo2, la2 = np.radians(np.asarray(mlon, float))[None, :], np.radians(np.asarray(mlat, float))[None, :]
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    return (2.0 * r * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))).min(axis=1)


def tb(fig, ax, t):
    return MH._text_box_deg(fig, ax, t)


def key_text_margin(fig, ax, box_deg, texts):
    m = []
    for t in texts:
        x0, y0, x1, y1 = tb(fig, ax, t)
        m.append(min(x0 - box_deg[0], y0 - box_deg[1], box_deg[2] - x1, box_deg[3] - y1))
    return min(m)


def reach_pt(style):
    """conservative radius (pt) of a scatter marker: circumradius of the marker path (0.5 x sqrt(s) for a circle, 0.707 x sqrt(s) for
    the square, the diamond and the triangle of matplotlib) plus half the edge width; open markers add their outer ring."""
    k = 0.5 if style["marker"] == "o" else np.sqrt(0.5)
    return k * np.sqrt(float(style["s"])) + 0.5 * float(style["linewidth"])


def mouth_reach_pt(r, s):
    st = FI.mouth_style(r, s=float(s))
    rr = reach_pt(st)
    if FI.mouth_class(r) == "set_b_only":
        rr += RING_EXTRA_PT
    return rr


def swarm_greedy(x, rad, half, gap, step):
    """Greedy swarm in print points (the v2 rule with a finer candidate step): points are placed left to right at the free candidate
    offset nearest to the row line (candidates 0, +step, -step, +2 step ... up to half), or at the candidate with the least shortfall
    when none is free."""
    n = len(x); y = np.zeros(n)
    lev = np.arange(step, half + 1e-9, step)
    cands = np.r_[0.0, np.ravel(np.column_stack([lev, -lev]))]
    placed = []
    for i in np.argsort(x, kind="stable"):
        near = [j for j in placed if abs(x[i] - x[j]) < rad[i] + rad[j] + gap]
        best_c, best_m = 0.0, -np.inf
        for c in cands:
            m = min((np.hypot(x[i] - x[j], c - y[j]) - rad[i] - rad[j] - gap for j in near), default=np.inf)
            if m >= 0:
                best_c, best_m = c, m
                break
            if m > best_m:
                best_c, best_m = c, m
        y[i] = best_c; placed.append(i)
    return y


def pair_clearance(x, y, rad):
    """smallest edge clearance (pt) over all pairs and the number of pairs below SWARM_GAP_PT and below 0."""
    if len(x) < 2:
        return float("nan"), 0, 0
    d = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :]) - rad[:, None] - rad[None, :]
    iu = np.triu_indices(len(x), 1)
    dd = d[iu]
    return float(dd.min()), int((dd < SWARM_GAP_PT - 1e-9).sum()), int((dd < -1e-9).sum())


def swarm(x, rad, half, gap):
    """Deterministic swarm in print points: y offsets for points at x with radii rad so that every pair of markers is at least gap
    apart (edge to edge) while every |offset| stays at most half. The greedy swarm (candidate step SWARM_CAND_FRAC of the largest
    radius) is followed by a pairwise vertical relaxation (Jacobi steps: every pair short of the required centre distance is pushed
    apart vertically by RELAX_RATE of half the shortfall each, offsets clipped to half) until no pair is short or RELAX_ITERS steps.
    Returns (offsets, number of pairs closer than gap, smallest clearance in pt, relaxation steps)."""
    n = len(x)
    y = swarm_greedy(x, rad, half, gap, SWARM_CAND_FRAC * float(np.max(rad)))
    need = rad[:, None] + rad[None, :] + gap + 2e-3
    dx = x[:, None] - x[None, :]
    close = np.abs(dx) < need
    np.fill_diagonal(close, False)
    dyn = np.sqrt(np.clip(need ** 2 - dx ** 2, 0.0, None))                  # target vertical separation (0.002 pt above the rule)
    dyn_rule = np.sqrt(np.clip((rad[:, None] + rad[None, :] + gap) ** 2 - dx ** 2, 0.0, None))
    tie = np.sign(np.subtract.outer(np.arange(n), np.arange(n)) + 0.5)       # deterministic direction for equal offsets
    it = 0
    for it in range(1, RELAX_ITERS + 1):
        dy = y[:, None] - y[None, :]
        if not (close & (np.abs(dy) < dyn_rule - 1e-9)).any():
            it -= 1
            break
        short = close & (np.abs(dy) < dyn)
        sgn = np.where(dy != 0, np.sign(dy), tie)
        y = np.clip(y + RELAX_RATE * np.where(short, 0.5 * (dyn - np.abs(dy)) * sgn, 0.0).sum(axis=1), -half, half)
    clear, n_gap, _ = pair_clearance(x, y, rad)
    return y, n_gap, clear, it


def min_half(x, rad, gap):
    """smallest half-width on the HALF_STEP_PT grid at which swarm() gives no pair closer than gap (bisection on the grid, then the
    result verified). Returns (half, offsets, clearance, steps)."""
    grid = np.arange(0.0, HALF_CAP_PT + 1e-9, HALF_STEP_PT)
    res = {}

    def ok(k):
        if k not in res:
            res[k] = swarm(x, rad, float(grid[k]), gap)
        return res[k][1] == 0
    lo, hi = 0, len(grid) - 1
    assert ok(hi), "no swarm within %.1f pt" % HALF_CAP_PT
    if ok(lo):
        hi = lo
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid):
            hi = mid
        else:
            lo = mid
    y, n_gap, clear, it = res[hi]
    assert n_gap == 0
    return float(grid[hi]), y, clear, it


def seg_dist(p0, p1, pts):
    """distance from every point of pts (n x 2) to the segment p0-p1 (same units)."""
    p0 = np.asarray(p0, float); p1 = np.asarray(p1, float); pts = np.asarray(pts, float).reshape(-1, 2)
    v = p1 - p0; L2 = float(v @ v)
    t = np.clip(((pts - p0) @ v) / L2, 0.0, 1.0) if L2 > 0 else np.zeros(len(pts))
    return np.hypot(*(pts - (p0 + t[:, None] * v)).T)


def widest_path(coast, box, a, b, k=CHANNEL_K):
    """Water path through a strait on the land mask: Dijkstra over the mask pixels of the box (8 neighbours, water only) from the
    water pixel nearest to a to the one nearest to b, with step cost length x (1 + k / distance to land in mask pixels), so that the
    path keeps to the middle of the channel. Returns (lon, lat) vertices and the distance to land (mask pixels) along the path."""
    glat, glon, land = coast["glat"], coast["glon"], coast["land"]
    x0, y0, x1, y1 = box
    ci = np.flatnonzero((glon >= x0) & (glon <= x1)); ri = np.flatnonzero((glat >= y0) & (glat <= y1))
    water = ~land[np.ix_(ri, ci)].astype(bool)
    dist = ndimage.distance_transform_edt(water)

    def near(p):
        r = int(np.argmin(np.abs(glat[ri] - p[1]))); c = int(np.argmin(np.abs(glon[ci] - p[0])))
        rr, cc = np.nonzero(water); j = int(np.argmin((rr - r) ** 2 + (cc - c) ** 2))
        return int(rr[j]), int(cc[j])
    s, t = near(a), near(b)
    H, Wd = water.shape
    D = np.full(water.shape, np.inf); prev = {}
    D[s] = 0.0; pq = [(0.0, s)]
    while pq:
        dcur, u = heapq.heappop(pq)
        if u == t:
            break
        if dcur > D[u]:
            continue
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dr == 0 and dc == 0:
                    continue
                v = (u[0] + dr, u[1] + dc)
                if not (0 <= v[0] < H and 0 <= v[1] < Wd) or not water[v]:
                    continue
                nd = dcur + np.hypot(dr, dc) * (1.0 + k / dist[v])
                if nd < D[v]:
                    D[v] = nd; prev[v] = u; heapq.heappush(pq, (nd, v))
    if not np.isfinite(D[t]):
        raise AssertionError("no water path through the strait box %s" % (box,))
    path = [t]
    while path[-1] != s:
        path.append(prev[path[-1]])
    path = path[::-1]
    xy = np.array([(glon[ci][c], glat[ri][r]) for r, c in path])
    return xy, np.array([dist[p] for p in path])


def smooth_path(xy, win=7, tol=0.0015):
    """moving average of the path vertices (window win, end points kept), then Douglas-Peucker with tolerance tol degree."""
    if len(xy) > win:
        ker = np.ones(win) / win
        sm = np.column_stack([np.convolve(np.pad(xy[:, k], win // 2, mode="edge"), ker, mode="valid") for k in range(2)])
        sm[0], sm[-1] = xy[0], xy[-1]
    else:
        sm = xy.copy()
    return MH.simplify_dp(sm, tol) if tol > 0 else sm


def land_samples(coast, xs, step_px=CHANNEL_SAMPLE_PX):
    """samples along the polyline xs (lon, lat) every step_px mask pixels whose nearest mask pixel is land: (number, total, list of
    (lon, lat) of the land samples)."""
    glat, glon, land = coast["glat"], coast["glon"], coast["land"]
    dlon, dlat = abs(float(glon[1] - glon[0])), abs(float(glat[1] - glat[0]))
    pts = []
    for (x0, y0), (x1, y1) in zip(xs[:-1], xs[1:]):
        n = max(int(np.ceil(max(abs(x1 - x0) / dlon, abs(y1 - y0) / dlat) / step_px)), 1)
        t = np.arange(n) / n
        pts.append(np.column_stack([x0 + t * (x1 - x0), y0 + t * (y1 - y0)]))
    pts.append(xs[-1:])
    pts = np.vstack(pts)
    ci = np.clip(np.round((pts[:, 0] - glon[0]) / (glon[1] - glon[0])).astype(int), 0, glon.size - 1)
    ri = np.clip(np.round((pts[:, 1] - glat[0]) / (glat[1] - glat[0])).astype(int), 0, glat.size - 1)
    on_land = land[ri, ci].astype(bool)
    return int(on_land.sum()), int(len(pts)), pts[on_land]


def channel_line(coast, xy):
    """the drawn channel line: moving average with the largest window of SMOOTH_WINDOWS (Douglas-Peucker 0.0015 degree after it; none
    for the raw path) whose samples all fall on water pixels of the mask. Returns (vertices, window, tolerance, land samples, samples)."""
    last = None
    for win in SMOOTH_WINDOWS:
        tol = 0.0015 if win > 1 else 0.0
        xs = smooth_path(xy, win=win, tol=tol)
        n_land, n_all, _ = land_samples(coast, xs)
        last = (xs, win, tol, n_land, n_all)
        if n_land == 0:
            return last
    return last


def side_land_pt(coast, p, nvec, max_pt, step_pt=0.05):
    """distance (print points) from p (lon, lat) along the unit print direction nvec to the first land pixel of the mask, or inf."""
    glat, glon, land = coast["glat"], coast["glon"], coast["land"]
    t = np.arange(step_pt, max_pt + 1e-9, step_pt)
    q = np.column_stack([p[0] + t * nvec[0] / PT_PER_DEG_X, p[1] + t * nvec[1] / PT_PER_DEG_Y])
    ci = np.clip(np.round((q[:, 0] - glon[0]) / (glon[1] - glon[0])).astype(int), 0, glon.size - 1)
    ri = np.clip(np.round((q[:, 1] - glat[0]) / (glat[1] - glat[0])).astype(int), 0, glat.size - 1)
    hit = np.flatnonzero(land[ri, ci].astype(bool))
    return float(t[hit[0]]) if hit.size else float("inf")


def edge_runs(coast, xs, lim_pt):
    """runs of consecutive drawn segments that lie between two coasts: at the segment midpoint the first land pixel of the mask is
    at most lim_pt (print points) away on both sides, measured along the normal of the segment. Returns a list of (i0, i1) vertex
    index ranges, the flag per segment and the two side distances per segment."""
    mid = 0.5 * (xs[:-1] + xs[1:])
    d = np.diff(xs, axis=0) * np.array([PT_PER_DEG_X, PT_PER_DEG_Y])
    u = d / np.maximum(np.hypot(d[:, 0], d[:, 1]), 1e-12)[:, None]
    nrm = np.column_stack([-u[:, 1], u[:, 0]])
    sides = np.array([[side_land_pt(coast, m_, n_, 3.0 * lim_pt), side_land_pt(coast, m_, -n_, 3.0 * lim_pt)] for m_, n_ in zip(mid, nrm)])
    narrow = np.all(sides <= lim_pt, axis=1)
    runs, i = [], 0
    while i < len(narrow):
        if narrow[i]:
            k = i
            while k + 1 < len(narrow) and narrow[k + 1]:
                k += 1
            runs.append((i, k + 1))
            i = k + 1
        else:
            i += 1
    return runs, narrow, sides


def marker_poly(style, rng=None):
    """outline polygon (pt, centred on the marker) of a scatter style: the matplotlib marker path scaled by sqrt(s)."""
    ms = MarkerStyle(style["marker"])
    p = ms.get_path().transformed(ms.get_transform())
    polys = p.to_polygons(closed_only=True)
    v = max(polys, key=len) * np.sqrt(float(style["s"]))
    return v


def poly_edge_dist(poly, pts):
    """distance (same units) from every point to the polygon outline, negative inside."""
    pts = np.asarray(pts, float).reshape(-1, 2)
    d = np.full(len(pts), np.inf)
    for a, b in zip(poly[:-1], poly[1:]):
        d = np.minimum(d, seg_dist(a, b, pts))
    inside = Path(poly).contains_points(pts)
    return np.where(inside, -d, d)


def render_sea_links(img, fig, ax, seeds, lum_levels=LUM_LEVELS):
    """Strait test on a rendered RGB image of the figure (rows from the top): pixels of the map axes that are nearer the sea colour
    than the land colour and brighter than a luminance level count as sea; the seeds are located through the axes transform (nearest
    sea pixel within 6 px when the seed pixel itself is covered); for 8- and 4-connectivity and every level, whether Black Sea and
    Sea of Marmara (Bosphorus) and Sea of Marmara and Aegean Sea (Dardanelles) are in one component."""
    H = img.shape[0]
    e = ax.get_window_extent()
    r0, r1 = int(np.ceil(H - e.y1)) + 3, int(np.floor(H - e.y0)) - 3
    c0, c1 = int(np.ceil(e.x0)) + 3, int(np.floor(e.x1)) - 3
    sub = img[r0:r1, c0:c1, :3].astype(np.float64)
    sea = np.asarray(to_rgb(FI.NEUTRALS["sea"])) * 255.0; land = np.asarray(to_rgb(FI.NEUTRALS["land"])) * 255.0
    nearer = np.linalg.norm(sub - sea, axis=-1) < np.linalg.norm(sub - land, axis=-1)
    lum = 0.2126 * sub[..., 0] + 0.7152 * sub[..., 1] + 0.0722 * sub[..., 2]
    out = {}
    for conn in (8, 4):
        st = np.ones((3, 3), bool) if conn == 8 else ndimage.generate_binary_structure(2, 1)
        for lv in lum_levels:
            m = nearer & (lum > lv)
            lab, n = ndimage.label(m, structure=st)
            ids = {}
            for k_, (lon, lat) in seeds.items():
                px, py = ax.transData.transform((lon, lat))
                rr, cc = int(round(H - py)) - r0, int(round(px)) - c0
                win = lab[max(rr - 6, 0):rr + 7, max(cc - 6, 0):cc + 7]
                ids[k_] = int(lab[rr, cc]) if lab[rr, cc] > 0 else (int(win[win > 0].min()) if np.any(win > 0) else 0)
            out["conn%d_lum%d" % (conn, lv)] = dict(components=int(n),
                                                     Bosphorus=bool(ids["Black Sea"] > 0 and ids["Black Sea"] == ids["Sea of Marmara"]),
                                                     Dardanelles=bool(ids["Aegean Sea"] > 0 and ids["Aegean Sea"] == ids["Sea of Marmara"]))
    ok = all(v["Bosphorus"] and v["Dardanelles"] for v in out.values())
    return dict(ok=bool(ok), tests=out)


def ink(e):
    """window extent of a text without the line spacing above and below the glyphs (as p2_map_helpers.check_layout)."""
    dy = 0.12 * e.height; dx = 0.5
    return Bbox([[e.x0 + dx, e.y0 + dy], [e.x1 - dx, e.y1 - dy]])


def text_overlaps(fig):
    """pairs of drawn texts of the whole figure whose glyph boxes overlap (tick labels included)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    items = []
    for t in MH.live_texts(fig):
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue
        items.append((t.get_text().replace("\n", " "), ink(e)))
    return [(a, b) for (a, ea), (b, eb) in combinations(items, 2) if ea.overlaps(eb)], len(items)


def key_clear(fig, ax, key_artists, pad_px=1):
    """render test of an in-panel key of a strip panel: pixels under the key's window box that change when the data artists of ax are
    shown (must be 0), and the p2_map_helpers geometric data hit count of the other artists (must be 0)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    ex = [a.get_window_extent(ren) for a in key_artists]
    bb = Bbox([[min(e.x0 for e in ex), min(e.y0 for e in ex)], [max(e.x1 for e in ex), max(e.y1 for e in ex)]])
    _, legend, letter, data = MH._classify(ax)
    data = [a for a in data if all(a is not k_ for k_ in key_artists)]
    vis = {id(a): a.get_visible() for a in data}
    try:
        for a in data:
            a.set_visible(False)
        B = MH._render(fig)
    finally:
        for a in data:
            a.set_visible(vis[id(a)])
    D = MH._render(fig)
    H = fig.canvas.get_width_height()[1]
    rs = slice(max(int(np.floor(H - bb.y1)) - pad_px, 0), int(np.ceil(H - bb.y0)) + pad_px)
    cs = slice(max(int(np.floor(bb.x0)) - pad_px, 0), int(np.ceil(bb.x1)) + pad_px)
    n_px = int(np.any(B[rs, cs] != D[rs, cs], axis=-1).sum())
    gids = [a.get_gid() for a in key_artists]
    try:
        for a in key_artists:
            a.set_gid(MH.GID_LEGEND)                       # the key itself is not data for the hit count
        hits = MH.data_hits(ax, bb, pad=float(pad_px))
    finally:
        for a, g in zip(key_artists, gids):
            a.set_gid(g)
    ab = ax.get_window_extent(ren)
    return dict(n_data_px=n_px, n_data_hits=int(hits), box_px=[round(float(v), 1) for v in (bb.x0, bb.y0, bb.x1, bb.y1)],
                right_margin_px=round(float(ab.x1 - bb.x1), 1), ok=bool(n_px == 0 and hits == 0 and ab.x1 - bb.x1 >= 3.0))


def scatter_one(ax, x, y, st, zorder, **kw):
    return ax.scatter([x], [y], marker=st["marker"], s=st["s"], c=[st["facecolor"]], edgecolors=[st["edgecolor"]], linewidths=st["linewidth"],
                      zorder=zorder, **kw)


def draw_mouth(ax, x, y, r, s, z_extra=0.0):
    """one mouth marker of the p2_figstyle convention; an open (set B only) marker first gets a black underlay stroke of RING_LW, which
    the marker on top covers except for the outer RING_EXTRA_PT, and is drawn above the set A markers. Returns the artists."""
    st = FI.mouth_style(r, s=float(s))
    if FI.mouth_class(r) != "set_b_only":
        return [scatter_one(ax, x, y, st, st["zorder"] + z_extra)]
    under = dict(st, facecolor="#ffffff", edgecolor="#000000", linewidth=RING_LW)
    return [scatter_one(ax, x, y, under, Z_SETB + z_extra), scatter_one(ax, x, y, st, Z_SETB + z_extra + 0.001)]


# ------------------------------------------------------------------------------------------------ 1. inputs
box = MH.BOX_DEFAULT
W, E, S, N = box
df = pd.read_csv(MASTER)
assert len(df) == 77 and int(df["set_c"].sum()) == 77, "master v4 must hold the 77 set C mouths"
assert df["lon_mouth"].between(W, E).all() and df["lat_mouth"].between(S, N).all(), "every mouth inside the map box"
assert df[["p1_km", "p2_km", "upland_km2"]].notna().all().all(), "p1_km, p2_km and upland_km2 complete"
assert (df["p2_km"] >= df["p1_km"]).all(), "P2 never nearer than P1"
df = df.sort_values("upland_km2", ascending=False).reset_index(drop=True)      # large markers first on the map
rows = df.to_dict("records")
cls_of = [FI.mouth_class(r) for r in rows]
shape_of = [FI.mouth_shape_flag(r) for r in rows]
dam_of = ["dam" in FI.mouth_flags(r) for r in rows]
n_cls = {k: sum(c == k for c in cls_of) for k in ("set_a", "set_b_only", "set_c_only")}
n_flag = {k: sum(k in FI.mouth_flags(r) for r in rows) for k in FI.FLAG_COLUMNS}
n_shape = {k: sum(s == k for s in shape_of) for k in FI.FLAG_PRIORITY}
n_sea = {s: int((df["sea_r2"] == s).sum()) for s in FI.SEA_ORDER}
is_a = df["set_a_pre_g1"].astype(int) == 1
n_sea_a = {s: int(((df["sea_r2"] == s) & is_a).sum()) for s in FI.SEA_ORDER}
assert sum(n_sea.values()) == 77 and sum(n_sea_a.values()) == 59, (n_sea, n_sea_a)
log("mouths: %d (%s); flags %s; shapes %s; per sea %s (set A %s); upland %.1f to %.1f km2" % (
    len(rows), n_cls, n_flag, n_shape, n_sea, n_sea_a, df["upland_km2"].min(), df["upland_km2"].max()))
for _, col, _, xlim, _, _, _, _ in STRIPS:
    assert df[col].between(*xlim).all(), "a value of %s outside the axis %s" % (col, xlim)
# set A medians (spec 2.3 primary set) and the cross-check against IJC Table 2
med = {sea: {col: float(df.loc[(df["sea_r2"] == sea) & is_a, col].median()) for _, col, _, _, _, _, _, _ in STRIPS} for sea in FI.SEA_ORDER}
t2 = pd.read_csv(TABLE02_VALUES)
t2key = {"upland_km2": "upland_median", "p1_km": "p1_median", "p2_km": "p2_median"}
t2check = {}
for sea in FI.SEA_ORDER:
    for col, key in t2key.items():
        rr = t2[(t2["key"] == key) & (t2["set"] == "A") & (t2["sea_r2"] == sea)]
        assert len(rr) == 1, (key, sea)
        v2, nb = float(rr["value"].iloc[0]), int(rr["n_basis"].iloc[0])
        assert abs(v2 - med[sea][col]) <= 1e-9 * max(1.0, abs(v2)) and nb == n_sea_a[sea], (sea, col, med[sea][col], v2, nb)
        t2check["%s %s" % (sea, col)] = v2
log("set A medians by sea (equal to the set A medians of %s): %s" % (os.path.basename(TABLE02_VALUES), json.dumps({k: {q: round(v, 4) for q, v in d.items()} for k, d in med.items()})))
coast = MH.load_coast(box, log=log)
rivers = MH.load_rivers(box=box, log=log)
pool_lon, pool_lat, pool_idx, n_pool_all = load_candidates(CANDIDATES, box)
pool_km = nearest_mouth_km(pool_lon, pool_lat, df["lon_mouth"], df["lat_mouth"])
assert pool_km.max() <= C.PAIR_RADIUS_KM, "a drawn station lies %.2f km from its nearest mouth" % pool_km.max()
p1_set = set(int(s) for s in df["p1_station"]); pool_set = set(int(s) for s in pool_idx)
n_p1_in_pool = len(p1_set & pool_set)
cache67_set = set(int(s) for s in np.load(CANDIDATES, allow_pickle=False)["station_index"])
in67 = {"p1": [int(int(s) in cache67_set) for s in df["p1_station"]], "p2": [int(int(s) in cache67_set) for s in df["p2_station"]]}
assert in67["p1"] == [int(v) for v in df["p1_in_cache67"]] and in67["p2"] == [int(v) for v in df["p2_in_cache67"]], "p*_in_cache67 differs from the cache"
log("GTSM stations: %d of %d inside the box, nearest mouth %.2f to %.2f km (median %.2f); %d of %d distinct P1 stations among them; "
    "P1 not in the cache %d, P2 not in the cache %d" % (pool_lon.size, n_pool_all, pool_km.min(), pool_km.max(), np.median(pool_km), n_p1_in_pool,
                                                         len(p1_set), in67["p1"].count(0), in67["p2"].count(0)))
avoid = np.vstack([df[["lon_mouth", "lat_mouth"]].to_numpy(float), np.column_stack([pool_lon, pool_lat])])

# ------------------------------------------------------------------------------------------------ 2. strip geometry (print points)
strip_w = (W_CM - STRIP_L - STRIP_R - 2 * STRIP_GAP) / 3.0
strip_w_pt = strip_w / 2.54 * 72.0
rad_strip = np.array([mouth_reach_pt(r, S_STRIP) for r in rows])
sea_idx = np.array([FI.SEA_ORDER.index(s) for s in df["sea_r2"]])


def x_pt(v, xlim):
    return (np.log10(np.asarray(v, float)) - np.log10(xlim[0])) / (np.log10(xlim[1]) - np.log10(xlim[0])) * strip_w_pt


half_need, swarm_sol = {}, {}
for i_s, sea in enumerate(FI.SEA_ORDER):
    m = np.flatnonzero(sea_idx == i_s)
    for p, col, _, xlim, _, _, _, _ in STRIPS:
        xp = x_pt(df[col].to_numpy(float)[m], xlim)
        h, off, clear, n_it = min_half(xp, rad_strip[m], SWARM_GAP_PT)
        half_need[(p, sea)] = (h, 0)
        swarm_sol[(p, sea)] = (off, clear, n_it)
row = {}
top = -HEAD_PT
for i_s, sea in enumerate(FI.SEA_ORDER):
    m = np.flatnonzero(sea_idx == i_s)
    h = max(half_need[(p, sea)][0] for p, *_ in STRIPS)
    env = h + float(rad_strip[m].max())
    half_row = max(env + TICK_GAP_PT + TICK_LEN_PT + ROW_PAD_PT, MIN_ROW_HALF_PT)
    row[sea] = dict(n=int(m.size), swarm_half_pt=h, envelope_pt=env, half_height_pt=half_row, top_pt=top, centre_pt=top - half_row,
                    bottom_pt=top - 2 * half_row)
    top -= 2 * half_row
TOTAL_PT = -top + FOOT_PT
strip_h = TOTAL_PT / 72.0 * 2.54
ypos = {p: np.zeros(len(rows)) for p, *_ in STRIPS}
env_panel = {}                               # swarm envelope (largest |offset| plus radius, pt) of a row in one panel: the median ticks sit outside it
swarm_rec = {}
for p, col, _, xlim, _, _, _, _ in STRIPS:
    for i_s, sea in enumerate(FI.SEA_ORDER):
        m = np.flatnonzero(sea_idx == i_s)
        xp = x_pt(df[col].to_numpy(float)[m], xlim)
        off, _, n_it = swarm_sol[(p, sea)]           # the swarm at the half-width of this panel and row (at most the row's swarm half)
        assert np.max(np.abs(off)) <= row[sea]["swarm_half_pt"] + 1e-9
        clear, n_gap, n_ov = pair_clearance(xp, off, rad_strip[m])
        ypos[p][m] = row[sea]["centre_pt"] + off
        env_panel[(p, sea)] = float(np.max(np.abs(off) + rad_strip[m]))
        swarm_rec["%s %s" % (p, sea)] = dict(n=int(m.size), overlaps=n_ov, pairs_below_gap=n_gap,
                                             min_clearance_pt=round(clear, 3) if np.isfinite(clear) else None,
                                             max_offset_pt=round(float(np.max(np.abs(off))), 2), half_needed_pt=half_need[(p, sea)][0],
                                             relax_steps=int(n_it), envelope_pt=round(env_panel[(p, sea)], 2))
n_overlap_total = sum(v["overlaps"] for v in swarm_rec.values())
n_below_gap_total = sum(v["pairs_below_gap"] for v in swarm_rec.values())
swarm_min_clear = min(v["min_clearance_pt"] for v in swarm_rec.values() if v["min_clearance_pt"] is not None)
log("strip rows (pt): %s; strip axes %.2f x %.2f cm; swarm %s" % (json.dumps({k: {q: round(v, 2) for q, v in d.items()} for k, d in row.items()}),
                                                                   strip_w, strip_h, json.dumps(swarm_rec)))
assert n_overlap_total == 0 and n_below_gap_total == 0, "swarm: %d overlapping pairs, %d pairs closer than %.1f pt" % (
    n_overlap_total, n_below_gap_total, SWARM_GAP_PT)
assert swarm_min_clear >= SWARM_GAP_PT - 1e-6, swarm_min_clear

# ------------------------------------------------------------------------------------------------ 3. figure
FI.apply_paper_style()
map_w = W_CM - MAP_L - MAP_R
map_h = map_w * ((N - S) / (E - W)) * MH.ASPECT
H_CM = STRIP_B + strip_h + GAP_MAP_STRIPS + map_h + MAP_T
H_CM = np.ceil(H_CM / 2.54 * FI.DPI - 1e-6) * 2.54 / FI.DPI      # whole print pixels, so that the frame never falls on the last PNG row
assert H_CM <= MAX_H_CM, "figure height %.2f cm above %.1f cm" % (H_CM, MAX_H_CM)
fig = FI.new_figure("full", H_CM)
axa = FI.add_axes_cm(fig, MAP_L, STRIP_B + strip_h + GAP_MAP_STRIPS, map_w, map_h)
axs = {p: FI.add_axes_cm(fig, STRIP_L + j * (strip_w + STRIP_GAP), STRIP_B, strip_w, strip_h) for j, p in enumerate(("b", "c", "d"))}
log("figure %.2f x %.2f cm; map axes %.2f x %.2f cm (%.4f cm per degree of longitude); strip axes %.2f x %.2f cm each" % (
    W_CM, H_CM, map_w, map_h, map_w / (E - W), strip_w, strip_h))
PT_PER_DEG_X = map_w / (E - W) / 2.54 * 72.0; PT_PER_DEG_Y = PT_PER_DEG_X * MH.ASPECT
PX = fig.dpi / 72.0
map_s = FI.marker_size_upland(df["upland_km2"].to_numpy(float))
map_area = np.array([FI.mouth_style(r, s=float(s_))["s"] for r, s_ in zip(rows, map_s)])
map_reach = np.array([mouth_reach_pt(r, s_) for r, s_ in zip(rows, map_s)])
shape_factor = {}
for r, s_, a_ in zip(rows, map_s, map_area):
    shape_factor.setdefault(FI.mouth_style(r, s=1.0)["marker"], round(float(a_ / s_), 4))
p1_off_pt = np.hypot((df["p1_lon"] - df["lon_mouth"]).to_numpy(float) * PT_PER_DEG_X, (df["p1_lat"] - df["lat_mouth"]).to_numpy(float) * PT_PER_DEG_Y)
n_p1_outside = int((p1_off_pt > 0.5 * np.sqrt(map_area)).sum())
zones = strict_zones(box)
MH.SEA_LABELS["Aegean"]["region"] = (25.3, 35.35, 26.9, 40.6)      # as v1 and v3: the Aegean label 0.3 degree off the western frame
MH.SEA_LABELS["Marmara"] = {k: v for k, v in MH.SEA_LABELS["Marmara"].items() if k != "short"}
MH.SEA_LABELS["Marmara"].update(land_prefer=(27.2, 41.42), land_region=MARMARA_LAND_REGION)

# ------------------------------------------------------------------------------------------------ 4. panel (a): map
bm = FI.draw_basemap(axa, coast, box=box, log=log)
axa.set_xticks(XTICKS_MAP)
FI.panel_letter(axa, "(a)")
# straits: sea-coloured channel along the widest water path of the mask
channels = {}
MASK_PX_PT = float(np.sqrt(abs(coast["glon"][1] - coast["glon"][0]) * PT_PER_DEG_X * abs(coast["glat"][1] - coast["glat"][0]) * PT_PER_DEG_Y))
EDGE_LIM_PT = 0.5 * CHANNEL_LW + CHANNEL_EDGE_LW          # land on both sides within this distance (pt): the channel gets coast-grey edges
for nm, (a_, b_) in CHANNEL_ENDS.items():
    xy, dl = widest_path(coast, CHANNEL_BOXES[nm], a_, b_)
    xs, win_, tol_, n_land_, n_samp_ = channel_line(coast, xy)
    runs, narrow, sides = edge_runs(coast, xs, EDGE_LIM_PT)
    for i0, i1 in runs:
        axa.plot(xs[i0:i1 + 1, 0], xs[i0:i1 + 1, 1], color=CHANNEL_EDGE_COLOUR, linewidth=CHANNEL_LW + 2.0 * CHANNEL_EDGE_LW, solid_capstyle="butt",
                 solid_joinstyle="round", zorder=Z_CHANNEL, gid=MH.GID_BASEMAP)
    axa.plot(xs[:, 0], xs[:, 1], color=FI.NEUTRALS["sea"], linewidth=CHANNEL_LW, solid_capstyle="round", solid_joinstyle="round", zorder=Z_CHANNEL + 0.01,
             gid=MH.GID_BASEMAP)
    seg_km = np.hypot(np.diff(xs[:, 0]) * np.cos(np.radians(xs[:, 1].mean())), np.diff(xs[:, 1])) * C.EARTH_DIAMETER_KM * np.pi / 360.0
    channels[nm] = dict(vertices=xs, n_mask_px=int(len(xy)), min_clearance_mask_px=float(dl.min()), median_clearance_mask_px=float(np.median(dl)),
                        length_km=float(seg_km.sum()), window=int(win_), tol_deg=float(tol_), land_samples=int(n_land_), samples=int(n_samp_),
                        edge_runs=[(int(a), int(b)) for a, b in runs], edged_km=float(seg_km[narrow].sum()), edged=narrow,
                        start=(float(xs[0, 0]), float(xs[0, 1])), end=(float(xs[-1, 0]), float(xs[-1, 1])))
    log("strait channel %s: %d mask pixels on the path (distance to land %.1f to %.1f px, median %.1f), moving average of %d vertices, "
        "Douglas-Peucker %.4f degree, %d vertices drawn, %d of %d samples on land pixels, stroke length %.1f km from %.3f E %.3f N to %.3f E %.3f N, "
        "%.1f pt wide; coast-grey edges (%.1f pt) on %d runs, %.1f km (land within %.2f pt on both sides of the line; mask pixel %.3f pt)" % (
            nm, len(xy), dl.min(), dl.max(), np.median(dl), win_, tol_, len(xs), n_land_, n_samp_, seg_km.sum(), xs[0, 0], xs[0, 1], xs[-1, 0],
            xs[-1, 1], CHANNEL_LW, CHANNEL_EDGE_LW, len(runs), seg_km[narrow].sum(), EDGE_LIM_PT, MASK_PX_PT))
    assert n_land_ == 0, "the %s channel line crosses %d land samples" % (nm, n_land_)
boxes_a = {}
entries = FI.key_entries(sea="Black Sea", s=S_KEY)
shapes = entries[3:6]
assert [lab for lab, _ in shapes] == ["Lagoon", "Distant pairing", "Incomplete basin"], shapes
ROW_LAT = (36.26, 35.93, 35.60)
DX_TEXT, COL_GAP = 0.20, 0.26
ZK = MH.Z_KEY + 1
keytexts = []
m1 = STRIP_KEY_LON0 + 0.20
# membership glyphs: no single sea colour
for sea, (t1, t2_) in QUARTERS.items():
    MH.key_marker(axa, m1, ROW_LAT[0], dict(marker=Path.wedge(t1, t2_), s=S_KEY, facecolor=FI.sea_colour(sea), edgecolor="none", linewidth=0.0), zorder=ZK)
MH.key_marker(axa, m1, ROW_LAT[0], dict(marker="o", s=S_KEY, facecolor="none", edgecolor="#000000", linewidth=FI.MOUTH_MARKERS["set_a"]["lw"]), zorder=ZK + 0.02)
MH.key_marker(axa, m1, ROW_LAT[1], dict(marker="o", s=S_KEY, facecolor="#ffffff", edgecolor="#000000", linewidth=RING_LW), zorder=ZK)
MH.key_marker(axa, m1, ROW_LAT[1], dict(marker="o", s=S_KEY, facecolor="#ffffff", edgecolor="none", linewidth=0.0), zorder=ZK + 0.01)
for sea, (t1, t2_) in QUARTERS.items():
    MH.key_marker(axa, m1, ROW_LAT[1], dict(marker=Path.arc(t1, t2_), s=S_KEY, facecolor="none", edgecolor=FI.sea_colour(sea), linewidth=SETB_LW), zorder=ZK + 0.02)
stc = FI.MOUTH_MARKERS["set_c_only"]
MH.key_marker(axa, m1, ROW_LAT[2], dict(marker="o", s=S_KEY, facecolor=stc["face"], edgecolor=stc["edge"], linewidth=stc["lw"]), zorder=ZK)
for lab, la in zip(("Set A", "Set B only", "Set C only"), ROW_LAT):
    keytexts.append(FI.key_text(axa, m1 + DX_TEXT, la, lab))
right1 = max(tb(fig, axa, t)[2] for t in keytexts)
m2 = right1 + COL_GAP
t2t = []
for (lab, st), la in zip(shapes, ROW_LAT):
    MH.key_marker(axa, m2, la, dict(st, facecolor="#ffffff", edgecolor="#000000", linewidth=KEY_SHAPE_LW)); t2t.append(FI.key_text(axa, m2 + DX_TEXT, la, SHORT_FLAG[lab]))
right2 = max(tb(fig, axa, t)[2] for t in t2t)
m3 = right2 + COL_GAP
t3 = []
ds_ = FI.overlay_style("dam")
MH.key_marker(axa, m3, ROW_LAT[0], dict(marker="o", s=S_KEY, facecolor="#ffffff", edgecolor="#000000", linewidth=FI.MOUTH_MARKERS["set_a"]["lw"]))
MH.key_marker(axa, m3, ROW_LAT[0], ds_, zorder=ZK + 0.02); t3.append(FI.key_text(axa, m3 + DX_TEXT, ROW_LAT[0], SHORT_FLAG["Dam-regulated"]))
MH.key_marker(axa, m3, ROW_LAT[1], POOL_STYLE); t3.append(FI.key_text(axa, m3 + DX_TEXT, ROW_LAT[1], POOL_LABEL))
MH.key_line(axa, m3 - 0.13, m3 + 0.13, ROW_LAT[2], FI.NEUTRALS["river"], RIVER_LW); t3.append(FI.key_text(axa, m3 + DX_TEXT, ROW_LAT[2], "River"))
keytexts += t2t + t3
right3 = max(tb(fig, axa, t)[2] for t in t3)
lat_lo = min(tb(fig, axa, t)[1] for t in keytexts); lat_hi = max(tb(fig, axa, t)[3] for t in keytexts)
kx1 = right3 + 0.10
assert kx1 <= zones["syria_iraq_strip"][2] - 0.04, "strip key reaches %.2f° E (zone ends %.2f° E)" % (kx1, zones["syria_iraq_strip"][2])
ky0, ky1 = lat_lo - 0.04, lat_hi + 0.04
assert ky0 >= zones["syria_iraq_strip"][1] + 0.02 and ky1 <= zones["syria_iraq_strip"][3], "strip key %.2f to %.2f° N leaves the strip" % (ky0, ky1)
boxes_a["a_membership_flags"] = MH.deg_box(axa, STRIP_KEY_LON0, ky0, kx1, ky1)
assert boxes_a["a_membership_flags"][0] >= STRIP_LON[0], "strip key starts west of %.1f° E" % STRIP_LON[0]
margin_a1 = key_text_margin(fig, axa, boxes_a["a_membership_flags"], keytexts)
assert margin_a1 >= KEY_TEXT_MARGIN_DEG, "strip key text %.3f degree from its box edge" % margin_a1
log("strip key: columns at %.2f, %.2f and %.2f° E, box %s, text margin %.3f degree" % (m1, m2, m3, tuple(round(v, 3) for v in boxes_a["a_membership_flags"]), margin_a1))
# key 2, Georgian zone north of the border: upland size scale
s_key = [float(FI.marker_size_upland(k)) for k in SIZE_KEY_KM2]
GZ = zones["georgia_north_of_border"]
g_rows = (42.40, 42.03)
g0 = GZ[0] + 0.30
tk = []
MH.key_marker(axa, g0, g_rows[0], dict(SIZE_KEY_STYLE, s=s_key[0])); tk.append(FI.key_text(axa, g0 + 0.17, g_rows[0], FI.fmt_thousands(SIZE_KEY_KM2[0])))
g1 = tb(fig, axa, tk[0])[2] + 0.30
MH.key_marker(axa, g1, g_rows[0], dict(SIZE_KEY_STYLE, s=s_key[1])); tk.append(FI.key_text(axa, g1 + 0.20, g_rows[0], FI.fmt_thousands(SIZE_KEY_KM2[1])))
MH.key_marker(axa, g0, g_rows[1], dict(SIZE_KEY_STYLE, s=s_key[2])); tk.append(FI.key_text(axa, g0 + 0.24, g_rows[1], FI.fmt_thousands(SIZE_KEY_KM2[2]) + " " + FI.unit_label("km2")))
gx1 = max(tb(fig, axa, t)[2] for t in tk) + 0.10
gy0 = min(min(tb(fig, axa, t)[1] for t in tk), g_rows[1] - 0.5 * np.sqrt(s_key[2]) / PT_PER_DEG_Y) - 0.05
gy1 = max(max(tb(fig, axa, t)[3] for t in tk), g_rows[0] + 0.5 * np.sqrt(s_key[1]) / PT_PER_DEG_Y) + 0.05
assert gx1 <= GZ[2] - 0.04 and gy0 >= GZ[1] + 0.02 and gy1 <= GZ[3] - 0.02, "size key %s leaves the Georgian zone %s" % ((gx1, gy0, gy1), GZ)
boxes_a["a_size_scale"] = MH.deg_box(axa, GZ[0] + 0.07, gy0, gx1, gy1)
margin_a2 = key_text_margin(fig, axa, boxes_a["a_size_scale"], tk)
assert margin_a2 >= KEY_TEXT_MARGIN_DEG, "size key text %.3f degree from its box edge" % margin_a2
labels_a = FI.place_sea_labels(fig, axa, coast, avoid=avoid, box=box, log=log)
assert all(v.get("placed") for v in labels_a.values()), labels_a
assert labels_a["Marmara"]["text"] == "Sea of Marmara", "Sea of Marmara not written in full: %r" % labels_a["Marmara"]
# leader from the Sea of Marmara label (on land) to open water, clear of every station dot and mouth marker
leader = None
if labels_a["Marmara"]["on_land"]:
    lx0, ly0, lx1, ly1 = labels_a["Marmara"]["box"]
    data_xy = np.vstack([df[["lon_mouth", "lat_mouth"]].to_numpy(float), np.column_stack([pool_lon, pool_lat])])
    data_r = np.r_[map_reach, np.full(pool_lon.size, 0.5 * np.sqrt(POOL_STYLE["s"]))]
    to_pt = np.array([PT_PER_DEG_X, PT_PER_DEG_Y])
    rx0, ry0, rx1, ry1 = LEADER_SEA_REGION
    best = None
    for ex_ in np.arange(rx0, rx1 + 1e-9, 0.02):
        for ey_ in np.arange(ry0, ry1 + 1e-9, 0.02):
            if ey_ > ly0 - 0.08:
                continue
            m_ = LEADER_SEA_MARGIN_DEG
            if MH.mask_fraction(coast, ex_ - m_, ey_ - m_, ex_ + m_, ey_ + m_, "sea") < 1.0 - 1e-9:
                continue
            for sx_ in np.linspace(lx0 + 0.3 * (lx1 - lx0), lx1 - 0.08 * (lx1 - lx0), 9):
                p0, p1 = np.array([sx_, ly0]) * to_pt, np.array([ex_, ey_]) * to_pt
                clear = float(np.min(seg_dist(p0, p1, data_xy * to_pt) - data_r - 0.5 * LEADER_LW))
                if clear < LEADER_CLEAR_PT:
                    continue
                L = float(np.hypot(*(p1 - p0)))
                if best is None or L < best[0]:
                    best = (L, (float(sx_), float(ly0)), (float(ex_), float(ey_)), clear)
    assert best is not None, "no leader position for the Sea of Marmara label"
    (sx_, sy_), (ex_, ey_) = best[1], best[2]
    axa.plot([sx_, ex_], [sy_, ey_], color=LEADER_COLOUR, linewidth=LEADER_LW, solid_capstyle="butt", zorder=MH.Z_SEALABEL, gid=MH.GID_BASEMAP)
    leader = dict(start=(round(sx_, 4), round(sy_, 4)), end=(round(ex_, 4), round(ey_, 4)), length_pt=round(best[0], 2), clearance_pt=round(best[3], 2),
                  end_sea_fraction=MH.mask_fraction(coast, ex_ - LEADER_SEA_MARGIN_DEG, ey_ - LEADER_SEA_MARGIN_DEG, ex_ + LEADER_SEA_MARGIN_DEG,
                                                     ey_ + LEADER_SEA_MARGIN_DEG, "sea"))
    log("Sea of Marmara leader: %s" % leader)
holes_a = list(boxes_a.values()) + [MH.letter_box_deg(fig, axa)] + [v["box"] for v in labels_a.values() if v.get("placed")]

# displaced map markers (review round 2, items 2 and 7): pairs that cannot be told apart at print
TO_PT = np.array([PT_PER_DEG_X, PT_PER_DEG_Y])
xy_true = df[["lon_mouth", "lat_mouth"]].to_numpy(float) * TO_PT
map_styles = [FI.mouth_style(r, s=float(s_)) for r, s_ in zip(rows, map_s)]
q_eq = np.array([0.5 * np.sqrt(st["s"]) + 0.5 * st["linewidth"] + (RING_EXTRA_PT if c_ == "set_b_only" else 0.0) for st, c_ in zip(map_styles, cls_of)])
z_map = np.array([(Z_SETB if c_ == "set_b_only" else st["zorder"]) + 0.0001 * k_ for k_, (st, c_) in enumerate(zip(map_styles, cls_of))])
pool_pt = np.column_stack([pool_lon, pool_lat]) * TO_PT


def exit_point(a, b, c, r):
    """the point where the segment a-b (a inside the circle of centre c and radius r, b outside) leaves the circle."""
    a = np.asarray(a, float); b = np.asarray(b, float); c = np.asarray(c, float)
    d = b - a; f = a - c
    A, B, Cc = float(d @ d), 2.0 * float(f @ d), float(f @ f) - r * r
    disc = max(B * B - 4.0 * A * Cc, 0.0)
    t = min(max((-B + np.sqrt(disc)) / (2.0 * A), 0.0), 1.0)
    return a + t * d


def nonseparable(xy, i, j):
    """True when more than SEPARABLE_FRAC of the smaller marker's diameter along the line of centres lies inside the larger marker
    (area-equivalent radii q_eq: half the square root of the drawn area plus half the edge, plus the outer ring of set B only)."""
    d = float(np.hypot(*(xy[i] - xy[j])))
    ql, qs = max(q_eq[i], q_eq[j]), min(q_eq[i], q_eq[j])
    return d < ql - (2.0 * SEPARABLE_FRAC - 1.0) * qs


def nonseparable_pairs(xy):
    return [(i, j) for i, j in combinations(range(len(rows)), 2) if nonseparable(xy, i, j)]


pairs_true = nonseparable_pairs(xy_true)
anchored, cover_of = [], {}
for i in sorted(range(len(rows)), key=lambda k_: (-q_eq[k_], k_)):          # larger markers keep their positions
    cov = [j for j in anchored if nonseparable(xy_true, i, j)]
    if cov:
        cover_of[i] = min(cov, key=lambda j: float(np.hypot(*(xy_true[i] - xy_true[j]))))
    else:
        anchored.append(i)
holes_pt = [np.array([b[0], b[1], b[2], b[3]]) * np.r_[TO_PT, TO_PT] for b in holes_a]
xy_draw = xy_true.copy()
placed_disp = set()
disp_rec = []
for i in sorted(cover_of, key=lambda k_: (-q_eq[k_], k_)):
    j = cover_of[i]
    nat = xy_true[i] - xy_true[j]
    th0 = float(np.arctan2(nat[1], nat[0])) if np.hypot(*nat) > 1e-6 else 0.5 * np.pi
    others = [k_ for k_ in range(len(rows)) if k_ != i and (k_ not in cover_of or k_ in placed_disp)]
    best = None
    why = {"frame": 0, "hole": 0, "marker": 0, "leader": 0}
    for extra in DISP_EXTRA_PT:
        D = map_reach[j] + DISP_LEADER_VIS_PT + map_reach[i] + extra
        for deg in range(0, 360, DISP_STEP_DEG):
            th = np.radians(deg)
            p_ = xy_true[j] + D * np.array([np.cos(th), np.sin(th)])
            mrg = map_reach[i] + 1.0
            if not (W * PT_PER_DEG_X + mrg <= p_[0] <= E * PT_PER_DEG_X - mrg and S * PT_PER_DEG_Y + mrg <= p_[1] <= N * PT_PER_DEG_Y - mrg):
                why["frame"] += 1
                continue
            if any(h_[0] - mrg <= p_[0] <= h_[2] + mrg and h_[1] - mrg <= p_[1] <= h_[3] + mrg for h_ in holes_pt):
                why["hole"] += 1
                continue
            clr = float(np.min(np.hypot(*(xy_draw[others] - p_).T) - map_reach[others] - map_reach[i]))
            if clr < DISP_CLEAR_PT:
                why["marker"] += 1
                continue
            ok_ = [k_ for k_ in others if k_ != j]
            a0 = exit_point(xy_true[i], p_, xy_true[j], map_reach[j])      # the leader is hidden under the covering marker up to here
            lclr = float(np.min(seg_dist(a0, p_, xy_draw[ok_]) - map_reach[ok_] - 0.5 * DISP_LW))
            if lclr < DISP_LEADER_CLEAR_PT:
                why["leader"] += 1
                continue
            n_dot = int(np.sum(np.hypot(*(pool_pt - p_).T) < map_reach[i] + POOL_R_PT + 0.3))
            n_dot_leader = int(np.sum(seg_dist(a0, p_, pool_pt) < POOL_R_PT + 0.5 * DISP_LW))
            dev = abs((th - th0 + np.pi) % (2.0 * np.pi) - np.pi)
            key_ = (n_dot + n_dot_leader, round(dev, 6), extra)
            if best is None or key_ < best[0]:
                best = (key_, p_.copy(), D, th, clr, lclr, n_dot, n_dot_leader)
        if best is not None:
            break
    assert best is not None, "no position for the displaced marker %d (rejected candidates: %s)" % (int(rows[i]["hyriv"]), why)
    xy_draw[i] = best[1]; placed_disp.add(i)
    disp_rec.append(dict(hyriv=int(rows[i]["hyriv"]), name=str(rows[i]["river_basin_name"]) if isinstance(rows[i]["river_basin_name"], str) else "",
                         covered_by=int(rows[j]["hyriv"]), covered_by_name=str(rows[j]["river_basin_name"]) if isinstance(rows[j]["river_basin_name"], str) else "",
                         sea=FI.sea_display(rows[i]["sea_r2"]), membership=cls_of[i], centre_distance_true_pt=round(float(np.hypot(*nat)), 2),
                         shift_pt=round(float(np.hypot(*(best[1] - xy_true[i]))), 2), direction_deg=int(round(np.degrees(best[3]))) % 360,
                         deviation_from_offset_deg=int(round(np.degrees(best[0][1]))), clearance_pt=round(best[4], 2), leader_clearance_pt=round(best[5], 2),
                         station_dots_covered=best[6], station_dots_under_leader=best[7],
                         lon_true=round(float(rows[i]["lon_mouth"]), 6), lat_true=round(float(rows[i]["lat_mouth"]), 6),
                         lon_drawn=round(float(best[1][0] / PT_PER_DEG_X), 6), lat_drawn=round(float(best[1][1] / PT_PER_DEG_Y), 6)))
lon_draw, lat_draw = xy_draw[:, 0] / PT_PER_DEG_X, xy_draw[:, 1] / PT_PER_DEG_Y
pairs_drawn = nonseparable_pairs(xy_draw)
log("non-separable map marker pairs at the true positions: %s; displaced %d markers: %s; non-separable pairs after displacement: %d" % (
    [(int(rows[i]["hyriv"]), int(rows[j]["hyriv"])) for i, j in pairs_true], len(disp_rec), json.dumps(disp_rec, ensure_ascii=False), len(pairs_drawn)))
assert not pairs_drawn, "non-separable map marker pairs remain: %s" % pairs_drawn
# dam glyphs: no marker drawn above a dam-flagged marker may reach its glyph
glyph_poly = marker_poly(ds_)
glyph_pts = np.vstack([glyph_poly, 0.5 * (glyph_poly[:-1] + glyph_poly[1:]), glyph_poly.mean(axis=0, keepdims=True)])
glyph_bad = []
glyph_min = np.inf
for i in [k_ for k_ in range(len(rows)) if dam_of[k_]]:
    for k_ in range(len(rows)):
        if k_ == i or z_map[k_] <= z_map[i] or np.hypot(*(xy_draw[k_] - xy_draw[i])) > map_reach[k_] + 3.0:
            continue
        reach_k = 0.5 * map_styles[k_]["linewidth"] + (RING_EXTRA_PT if cls_of[k_] == "set_b_only" else 0.0)
        dmin = float(np.min(poly_edge_dist(marker_poly(map_styles[k_]) + xy_draw[k_], glyph_pts + xy_draw[i]))) - reach_k - 0.5 * ds_["linewidth"]
        glyph_min = min(glyph_min, dmin)
        if dmin < 0.0:
            glyph_bad.append((int(rows[i]["hyriv"]), int(rows[k_]["hyriv"]), round(dmin, 2)))
log("dam glyphs: markers drawn above a dam-flagged marker keep %.2f pt from its glyph (smallest; %d cases below 0)" % (glyph_min, len(glyph_bad)))
assert not glyph_bad, "a dam glyph lies on a marker drawn above its own marker: %s" % glyph_bad

rv = MH.draw_rivers(axa, rivers, min_upland_km2=RIVER_MIN_UPLAND_KM2, holes=holes_a, lw=RIVER_LW)
pool_art = axa.scatter(pool_lon, pool_lat, marker=POOL_STYLE["marker"], s=POOL_STYLE["s"], c=[POOL_STYLE["facecolor"]], edgecolors="none", linewidths=0,
                       zorder=MH.Z_DATA - 0.3)
disp_leaders = {}
for i in sorted(cover_of):
    ln_ = axa.plot([float(rows[i]["lon_mouth"]), lon_draw[i]], [float(rows[i]["lat_mouth"]), lat_draw[i]], color=DISP_COLOUR, linewidth=DISP_LW,
                   solid_capstyle="butt", zorder=Z_DISP_LEADER)[0]
    disp_leaders[i] = ln_
mouth_arts = []
for k_, (r, s_) in enumerate(zip(rows, map_s)):
    mouth_arts.append(draw_mouth(axa, float(lon_draw[k_]), float(lat_draw[k_]), r, s_, z_extra=0.0001 * k_))
dam_pts = np.array([[float(lon_draw[k_]), float(lat_draw[k_])] for k_, d_ in enumerate(dam_of) if d_])
dam_art = axa.scatter(dam_pts[:, 0], dam_pts[:, 1], marker=ds_["marker"], s=ds_["s"], c=[ds_["facecolor"]], edgecolors=[ds_["edgecolor"]],
                      linewidths=ds_["linewidth"], zorder=ds_["zorder"])
log("panel (a): %d mouth markers (drawn %.2f to %.2f pt2, base %.2f to %.2f pt2, shape factors %s), %d dam glyphs, %d GTSM stations, rivers %s" % (
    len(rows), map_area.min(), map_area.max(), map_s.min(), map_s.max(), shape_factor, len(dam_pts), pool_lon.size, rv))
# overlapping map markers (conservative radii at print scale)
mxy = xy_draw                                  # drawn positions (displaced markers beside their covering marker)
map_overlaps = []
for i, j in combinations(range(len(rows)), 2):
    dd = float(np.hypot(*(mxy[i] - mxy[j])) - map_reach[i] - map_reach[j])
    if dd < 0:
        map_overlaps.append(dict(a=int(rows[i]["hyriv"]), b=int(rows[j]["hyriv"]), depth_pt=round(-dd, 2), centre_pt=round(float(np.hypot(*(mxy[i] - mxy[j]))), 2)))
map_overlaps.sort(key=lambda d: -d["depth_pt"])
log("map marker pairs whose conservative outlines overlap: %d (deepest %s)" % (len(map_overlaps), map_overlaps[:5]))
checks_a = MH.check_layout(fig, axa, boxes_a, coast, zones=zones, log=log)
# strait render tests on the drawn image: basemap only (data, keys and letter hidden) and basemap with the station dots (mouths hidden)
_, lg_a, lt_a, dt_a = MH._classify(axa)
vis0 = {id(a): a.get_visible() for a in lg_a + lt_a + dt_a}
try:
    for a in lg_a + lt_a + dt_a:
        a.set_visible(False)
    straits_basemap = render_sea_links(MH._render(fig), fig, axa, RENDER_SEEDS)
    pool_art.set_visible(True)
    straits_stations = render_sea_links(MH._render(fig), fig, axa, RENDER_SEEDS)
finally:
    for a in lg_a + lt_a + dt_a:
        a.set_visible(vis0[id(a)])
# every layer drawn except the mouth markers within STRAIT_NEAR_DEG of a channel vertex (which data symbols cover a strait entrance)
ch_xy = np.vstack([c_["vertices"] for c_ in channels.values()])
near_strait = [i for i in range(len(rows)) if np.min(np.hypot(ch_xy[:, 0] - lon_draw[i], ch_xy[:, 1] - lat_draw[i])) <= STRAIT_NEAR_DEG]
try:
    for i in near_strait:
        for a in mouth_arts[i]:
            a.set_visible(False)
    straits_no_near = render_sea_links(MH._render(fig), fig, axa, RENDER_SEEDS)
finally:
    for i in near_strait:
        for a in mouth_arts[i]:
            a.set_visible(True)
near_strait_ids = [int(rows[i]["hyriv"]) for i in near_strait]
chan_dots = {}
for nm_, ch_ in channels.items():
    P_ = ch_["vertices"] * TO_PT
    dd_ = np.full(len(pool_pt), np.inf)
    for a_p, b_p in zip(P_[:-1], P_[1:]):
        dd_ = np.minimum(dd_, seg_dist(a_p, b_p, pool_pt))
    chan_dots[nm_] = [(int(pool_idx[q_]), float(pool_lon[q_]), float(pool_lat[q_]), float(dd_[q_])) for q_ in np.argsort(dd_) if dd_[q_] <= 1.5]
log("station dots within 1.5 pt of a channel line: %s" % chan_dots)
log("rendered straits, basemap with the coastline strokes and channels: %s" % json.dumps(straits_basemap))
log("rendered straits, basemap plus station dots: %s" % json.dumps(straits_stations))
log("rendered straits, every layer except the mouth markers %s within %.2f degree of a channel: %s" % (near_strait_ids, STRAIT_NEAR_DEG, json.dumps(straits_no_near)))
if not straits_basemap["ok"] and args.debug_dir:
    try:
        for a in lg_a + lt_a + dt_a:
            a.set_visible(False)
        from PIL import Image as _Im
        _Im.fromarray(MH._render(fig)).save(os.path.join(args.debug_dir, "debug_basemap_render.png"))
    finally:
        for a in lg_a + lt_a + dt_a:
            a.set_visible(vis0[id(a)])
assert straits_basemap["ok"], "a strait reads closed on the rendered basemap: %s" % straits_basemap


# ------------------------------------------------------------------------------------------------ 5. strip panels (b) to (d)
def strip_axes(ax, xlim, ticks, xlabel):
    ax.set_xscale("log"); ax.set_xlim(*xlim); ax.set_ylim(-TOTAL_PT, 0.0)
    ax.xaxis.set_major_locator(FixedLocator(list(ticks)))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: FI.fmt_thousands(v) if v >= 1 else ("%g" % v)))
    ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 1.0, numticks=20))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis="x", which="major", labelsize=FI.FS_BASE, length=2.5, pad=1.5)
    ax.tick_params(axis="x", which="minor", length=1.4, width=0.5)
    ax.set_xlabel(xlabel, fontsize=FI.FS_LABEL, labelpad=2.0)
    ax.set_yticks([row[s]["centre_pt"] for s in FI.SEA_ORDER]); ax.yaxis.set_minor_locator(NullLocator())
    ax.tick_params(axis="y", length=0, labelleft=False)
    for s in FI.SEA_ORDER[1:]:
        ax.axhline(row[s]["top_pt"], color=BAND_COLOUR, linewidth=0.5, zorder=1.2)
    FI.box_panel(ax)


for p, col, xlabel, xlim, ticks, _, _, _ in STRIPS:
    strip_axes(axs[p], xlim, ticks, xlabel)
# the analytic x (pt) of the swarm equals the drawn x
for p, col, _, xlim, _, _, _, _ in STRIPS:
    xd = (axs[p].transData.transform(np.column_stack([df[col].to_numpy(float), np.zeros(len(df))]))[:, 0] - axs[p].transAxes.transform((0, 0))[0]) / PX
    assert np.max(np.abs(xd - x_pt(df[col], xlim))) < 0.05, "swarm x differs from the drawn x in (%s)" % p
    yd = axs[p].transData.transform([[1.0, 0.0], [1.0, -100.0]])[:, 1]
    assert abs((yd[0] - yd[1]) / PX - 100.0) < 0.05, "strip y unit is not one point in (%s)" % p
# markers
for p, col, _, _, _, _, _, _ in STRIPS:
    for k_, (xi, yi, r) in enumerate(zip(df[col].to_numpy(float), ypos[p], rows)):
        draw_mouth(axs[p], xi, yi, r, S_STRIP, z_extra=0.0001 * k_)
    dmask = np.array(dam_of)
    axs[p].scatter(df[col].to_numpy(float)[dmask], ypos[p][dmask], marker=ds_["marker"], s=ds_["s"], c=[ds_["facecolor"]], edgecolors=[ds_["edgecolor"]],
                   linewidths=ds_["linewidth"], zorder=ds_["zorder"])
# set A median ticks above and below every row, outside the swarm envelope; reference lines below the markers
ticks_rec = {}
tick_clear_min = np.inf
for p, col, _, xlim, _, ref, _, ref_lab in STRIPS:
    xall = x_pt(df[col], xlim)
    for sea in FI.SEA_ORDER:
        c_, env = row[sea]["centre_pt"], env_panel[(p, sea)]
        segs = [(c_ + env + TICK_GAP_PT, c_ + env + TICK_GAP_PT + TICK_LEN_PT), (c_ - env - TICK_GAP_PT - TICK_LEN_PT, c_ - env - TICK_GAP_PT)]
        xm = med[sea][col]
        for y0_, y1_ in segs:
            axs[p].plot([xm, xm], [y0_, y1_], color=TICK_COLOUR, linewidth=TICK_LW, solid_capstyle="butt", zorder=3.9)
            xm_pt = float(x_pt(xm, xlim))
            dmin = seg_dist((xm_pt, y0_), (xm_pt, y1_), np.column_stack([xall, ypos[p]])) - rad_strip - 0.5 * TICK_LW
            tick_clear_min = min(tick_clear_min, float(dmin.min()))
        ticks_rec["%s %s" % (p, sea)] = [[round(a, 2), round(b, 2)] for a, b in segs]
    axs[p].plot([ref] * 2, [-TOTAL_PT, -HEAD_PT], color=REF_COLOUR, linewidth=REF_LW, linestyle=REF_DASH, zorder=2.0)
log("median ticks: smallest clearance to any marker %.2f pt (tick %.1f pt long, %.1f pt from the swarm envelope)" % (tick_clear_min, TICK_LEN_PT, TICK_GAP_PT))
assert tick_clear_min >= 0.2, "a median tick touches a marker (clearance %.2f pt)" % tick_clear_min
# (b): sea names with sea swatches (the sea colour key of the figure)
axb = axs["b"]
axb.set_yticklabels([SEA_TICK_LABEL[s] for s in FI.SEA_ORDER])
axb.tick_params(axis="y", length=0, pad=10.5, labelsize=FI.FS_BASE, labelleft=True)
sw_tr = blended_transform_factory(axb.transAxes, axb.transData) + ScaledTranslation(-5.4 / 72.0, 0.0, fig.dpi_scale_trans)
axb.scatter([0.0] * 4, [row[s]["centre_pt"] for s in FI.SEA_ORDER], s=SWATCH_S, marker="o", c=[FI.sea_colour(s) for s in FI.SEA_ORDER], edgecolors="#000000",
            linewidths=0.45, transform=sw_tr, clip_on=False, zorder=4.0)
for p in ("b", "c", "d"):
    FI.panel_letter(axs[p], "(%s)" % p)
# keys of the strip panels: (b) set A median and upland threshold; (c) and (d) the label of the 25 km line
key_tests = {}
lo_b, hi_b = UPLAND_XLIM
kx = lo_b * (hi_b / lo_b) ** 0.37
txt_off = ScaledTranslation(5.0 / 72.0, 0.0, fig.dpi_scale_trans)
yk1, yk2 = KEY_ROW_Y
kb = []
for y0_, y1_ in ((yk1 + 1.2, yk1 + 1.2 + TICK_LEN_PT), (yk1 - 1.2 - TICK_LEN_PT, yk1 - 1.2)):
    kb.append(axb.plot([kx, kx], [y0_, y1_], color=TICK_COLOUR, linewidth=TICK_LW, solid_capstyle="butt", zorder=5.0, gid=KEY_GID)[0])
kb.append(axb.text(kx, yk1, "Set A median", ha="left", va="center", fontsize=FI.FS_LEGEND, zorder=5.0, gid=KEY_GID, transform=axb.transData + txt_off))
kb.append(axb.plot([kx, kx], [yk2 - 4.0, yk2 + 4.0], color=REF_COLOUR, linewidth=REF_LW, linestyle=REF_DASH, zorder=5.0, gid=KEY_GID)[0])
kb.append(axb.text(kx, yk2, "Upland threshold", ha="left", va="center", fontsize=FI.FS_LEGEND, zorder=5.0, gid=KEY_GID, transform=axb.transData + txt_off))
key_tests["(b) keys"] = kb
ref_texts, ref_shift_pt = {}, {}
for p, col, _, _, _, ref, _, ref_lab in STRIPS:
    if ref_lab:
        t_ = axs[p].text(ref, -HEAD_PT + 1.5, ref_lab, ha="center", va="bottom", fontsize=FI.FS_LEGEND, zorder=5.0, gid=KEY_GID)
        fig.canvas.draw()
        e_ = t_.get_window_extent(fig.canvas.get_renderer()); ab_ = axs[p].get_window_extent(fig.canvas.get_renderer())
        over = float(e_.x1 - (ab_.x1 - REF_LABEL_MARGIN_PT * PX))
        ref_shift_pt[p] = round(max(over, 0.0) / PX, 2)
        if over > 0:
            t_.set_transform(axs[p].transData + ScaledTranslation(-over / fig.dpi, 0.0, fig.dpi_scale_trans))
        ref_texts[p] = t_
        key_tests["(%s) %s" % (p, ref_lab)] = [t_]
log("reference labels: shifted left by %s pt to keep %.1f pt from the right spine" % (ref_shift_pt, REF_LABEL_MARGIN_PT))
checks_s = {p: MH.check_layout(fig, axs[p], {}, coast, zones=zones, log=log) for p in axs}
key_res = {}
for nm_, arts in key_tests.items():
    ax_ = axs[nm_[1]]
    key_res[nm_] = key_clear(fig, ax_, arts)
    log("in-panel key %s: %s" % (nm_, key_res[nm_]))
    assert key_res[nm_]["ok"], "in-panel key %s: %s" % (nm_, key_res[nm_])
# the reference labels and the (b) keys clear of the panel letters
fig.canvas.draw(); ren = fig.canvas.get_renderer()
for p in axs:
    lt = [t for t in axs[p].texts if t.get_gid() == MH.GID_LETTER][-1].get_bbox_patch().get_window_extent(ren)
    for a in [a for a in axs[p].get_children() if a.get_gid() == KEY_GID]:
        assert not a.get_window_extent(ren).overlaps(lt), "a key of (%s) overlaps the panel letter" % p
FI.outer_frame(fig)
frame_clear = MH.assert_clear_of_frame(fig, log=log)
overlaps, n_texts = text_overlaps(fig)
log("text overlap test: %d drawn texts, %d overlapping pairs%s" % (n_texts, len(overlaps), (": %s" % overlaps[:6]) if overlaps else ""))
assert not overlaps, "texts overlap: %s" % overlaps[:6]
for nm_, chk in [("(a)", checks_a)] + [("(%s)" % p, checks_s[p]) for p in axs]:
    MH.assert_layout_ok(chk)
    log("layout %s ok" % nm_)
live = FI.check_live(fig)
log("live check: %s" % json.dumps({k: live[k] for k in ("ok", "width_cm", "height_cm", "n_texts", "fs_min", "fs_max")}))
assert live["ok"], live["problems"]

# ------------------------------------------------------------------------------------------------ 6. values table, export, notes
k = FI.next_version(args.name, figures_dir=args.figures_dir)
BLANK = dict(sea_r2="", hyriv=np.nan, station=np.nan, station_in_cache67=np.nan, vertex=np.nan, membership="", shape_flag="", dam=np.nan, covered_by=np.nan,
             y_plot=np.nan, n_basis=np.nan)
vals_rows = []
for i, r in enumerate(rows):
    base = dict(BLANK, sea_r2=r["sea_r2"], hyriv=int(r["hyriv"]), membership=cls_of[i], shape_flag=shape_of[i] or "circle", dam=int(dam_of[i]))
    vals_rows += [dict(base, panel="a", element="mouth", quantity="lon_mouth", value=float(r["lon_mouth"]), unit="degree E"),
                  dict(base, panel="a", element="mouth", quantity="lat_mouth", value=float(r["lat_mouth"]), unit="degree N"),
                  dict(base, panel="a", element="mouth", quantity="marker_area", value=float(map_area[i]), unit="pt2"),
                  dict(base, panel="a", element="mouth", quantity="marker_area_base", value=float(map_s[i]), unit="pt2"),
                  dict(base, panel="b", element="mouth", quantity="upland_km2", value=float(r["upland_km2"]), unit="km2", y_plot=float(ypos["b"][i])),
                  dict(base, panel="c", element="mouth", quantity="p1_km", value=float(r["p1_km"]), unit="km", y_plot=float(ypos["c"][i]),
                       station=int(r["p1_station"]), station_in_cache67=in67["p1"][i]),
                  dict(base, panel="d", element="mouth", quantity="p2_km", value=float(r["p2_km"]), unit="km", y_plot=float(ypos["d"][i]),
                       station=int(r["p2_station"]), station_in_cache67=in67["p2"][i])]
    if i in cover_of:
        vals_rows += [dict(base, panel="a", element="mouth", quantity="lon_drawn", value=float(lon_draw[i]), unit="degree E"),
                      dict(base, panel="a", element="mouth", quantity="lat_drawn", value=float(lat_draw[i]), unit="degree N"),
                      dict(base, panel="a", element="mouth", quantity="displacement_pt", value=float(np.hypot(*(xy_draw[i] - xy_true[i]))), unit="pt",
                           covered_by=int(rows[cover_of[i]]["hyriv"]))]
        for j_, (x_, y_) in enumerate(((float(r["lon_mouth"]), float(r["lat_mouth"])), (float(lon_draw[i]), float(lat_draw[i])))):
            vals_rows += [dict(base, panel="a", element="displacement_leader", quantity="lon", value=x_, unit="degree E", vertex=j_),
                          dict(base, panel="a", element="displacement_leader", quantity="lat", value=y_, unit="degree N", vertex=j_)]
for x_, y_, s_, km_ in zip(pool_lon, pool_lat, pool_idx, pool_km):
    b0 = dict(BLANK, panel="a", element="gtsm_station", station=int(s_), station_in_cache67=1)
    vals_rows += [dict(b0, quantity="lon", value=float(x_), unit="degree E"), dict(b0, quantity="lat", value=float(y_), unit="degree N"),
                  dict(b0, quantity="nearest_mouth_km", value=float(km_), unit="km")]
for kk, ss in zip(SIZE_KEY_KM2, s_key):
    vals_rows.append(dict(BLANK, panel="a", element="size_key", quantity="marker_area_for_%d_km2" % int(kk), value=float(ss), unit="pt2"))
for nm, ch in channels.items():
    for j, (x_, y_) in enumerate(ch["vertices"]):
        vals_rows += [dict(BLANK, panel="a", element="strait_channel_" + nm.lower(), quantity="lon", value=float(x_), unit="degree E", vertex=j),
                      dict(BLANK, panel="a", element="strait_channel_" + nm.lower(), quantity="lat", value=float(y_), unit="degree N", vertex=j)]
    for j, fl in enumerate(ch["edged"]):
        vals_rows.append(dict(BLANK, panel="a", element="strait_channel_" + nm.lower(), quantity="segment_edged", value=float(fl), unit="flag", vertex=j))
    vals_rows.append(dict(BLANK, panel="a", element="strait_channel_" + nm.lower(), quantity="stroke_length_km", value=ch["length_km"], unit="km"))
if leader:
    for j, (x_, y_) in enumerate((leader["start"], leader["end"])):
        vals_rows += [dict(BLANK, panel="a", element="sea_label_leader_marmara", quantity="lon", value=float(x_), unit="degree E", vertex=j),
                      dict(BLANK, panel="a", element="sea_label_leader_marmara", quantity="lat", value=float(y_), unit="degree N", vertex=j)]
for sea in FI.SEA_ORDER:
    for q in ("centre_pt", "half_height_pt", "swarm_half_pt", "envelope_pt"):
        vals_rows.append(dict(BLANK, panel="b to d", element="strip_row", quantity=q, value=float(row[sea][q]), unit="pt", sea_r2=sea, n_basis=row[sea]["n"]))
    for p, col, _, _, _, _, unit, _ in STRIPS:
        vals_rows.append(dict(BLANK, panel=p, element="sea_median_set_a", quantity="median_" + col, value=med[sea][col], unit=unit, sea_r2=sea,
                              y_plot=float(row[sea]["centre_pt"]), n_basis=n_sea_a[sea]))
vals_rows += [dict(BLANK, panel="b", element="reference_line", quantity="upland_threshold_km2", value=SCOPE_UPLAND_KM2, unit="km2"),
              dict(BLANK, panel="c", element="reference_line", quantity="pair_radius_km", value=float(C.PAIR_RADIUS_KM), unit="km"),
              dict(BLANK, panel="d", element="reference_line", quantity="pair_radius_km", value=float(C.PAIR_RADIUS_KM), unit="km")]
vdf = pd.DataFrame(vals_rows)[["panel", "element", "quantity", "sea_r2", "hyriv", "station", "station_in_cache67", "vertex", "membership", "shape_flag",
                               "dam", "covered_by", "value", "unit", "y_plot", "n_basis"]]
for c_ in ("hyriv", "station", "station_in_cache67", "vertex", "dam", "covered_by", "n_basis"):
    vdf[c_] = vdf[c_].astype("Int64")
definitions = {
    "panel": "a map, b upland area strips, c P1 distance strips, d P2 distance strips; 'b to d' for the row geometry shared by the strip panels",
    "element": "mouth (one of the 77 set C mouths), gtsm_station (script 67 cache station inside the map box), size_key, strait_channel_bosphorus and "
               "strait_channel_dardanelles (vertices of the sea-coloured channel strokes, the segments with coast-grey edges and the stroke length), "
               "sea_label_leader_marmara (leader end points), displacement_leader (true mouth position, vertex 0, and drawn marker centre, vertex 1, "
               "of a displaced map marker), strip_row, sea_median_set_a, reference_line",
    "quantity": "lon_mouth, lat_mouth; marker_area (drawn map marker area in pt2: marker_area_base times the shape factor of p2_figstyle.mouth_style, "
                "diamond 0.85, square 0.8, triangle 1.15, circle 1); marker_area_base (p2_figstyle.marker_size_upland, 8 to 42 pt2 rising with log10 of "
                "upland_km2 between 500 and 80,000 km2); upland_km2 (x of b), p1_km (x of c) and p2_km (x of d), the stored straight distances to the "
                "P1 and P2 station of the master table; lon, lat; nearest_mouth_km (haversine); centre_pt, half_height_pt, swarm_half_pt, envelope_pt "
                "(row geometry in points); median_* (median over the set A mouths of the sea, set_a_pre_g1 = 1, as IJC Table 2); upland_threshold_km2 "
                "(spec 2.3); pair_radius_km (p2_config.PAIR_RADIUS_KM, P3 radius and distant-pairing threshold, labelled '25 km radius'); "
                "lon_drawn, lat_drawn and displacement_pt (drawn centre and shift in print points of a map marker displaced beside the marker that "
                "covered it; the mouth itself stays at lon_mouth, lat_mouth); segment_edged (1 when the channel segment after this vertex has "
                "coast-grey edges); stroke_length_km (length of the drawn channel line, not the length of the strait)",
    "membership": "set_a (set_a_pre_g1 = 1), set_b_only (set_b = 1, not set A), set_c_only (set_c = 1, not set B)",
    "shape_flag": "lagoon (lagoon_flag_pre_g1), distant (distant_pairing_flag), incomplete (incomplete_basin_flag), circle otherwise; priority in that order",
    "dam": "dam_flag of the master table (glyph at the marker centre)",
    "covered_by": "hyriv of the larger map marker that covers a displaced marker at its true position (displacement rows only)",
    "station": "GTSM station number: 0-based index into the %s stations of the GTSM archive (the numbering of p1_station and p2_station of the "
               "master table and of station_index of the script 67 cache); P1 station in c, P2 station in d, the drawn station in a" % FI.fmt_thousands(N_GTSM_ALL),
    "station_in_cache67": "1 when the station is one of the %d stations of the script 67 cache (gtsm_mouth_stations_daily_1980_2024.npz), 0 otherwise "
                          "(the İzmit P1 station 27606 and P2 station 6475; columns p1_in_cache67 and p2_in_cache67 of the master table)" % n_pool_all,
    "vertex": "vertex number along a drawn line (channel strokes, leaders); for segment_edged the first vertex of the segment",
    "y_plot": "plotted y of b to d in print points from the top of the strip axes (negative downward): row centre plus the swarm offset (display "
              "only, no data meaning)",
    "n_basis": "number of mouths behind a median (set A mouths of the sea) or in a strip row (all mouths of the sea)",
}
vals = FI.write_values(vdf, args.name, k, SCRIPT, scope="IJC figure 1 (study area and pairing), %s: every plotted number of panels a to d; the "
                       "coastline, land raster and river lines are drawn from the coast and river caches (counts in the notes)" % SCRIPT_VERSION,
                       definitions=definitions, inputs=INPUTS, tables_dir=args.values_dir,
                       extra=dict(n_mouths=len(rows), n_gtsm_stations=int(pool_lon.size), swarm=swarm_rec, rows_pt=row,
                                  median_basis="set A (set_a_pre_g1 = 1); equal to the set A medians of %s, the latest Table 2 values file at run "
                                               "time (found: %s)" % (os.path.basename(TABLE02_VALUES), ", ".join(TABLE02_FOUND)),
                                  displaced_map_markers=disp_rec, strait_channels={nm: dict(window=ch["window"], tol_deg=ch["tol_deg"],
                                  land_samples=ch["land_samples"], samples=ch["samples"], stroke_length_km=round(ch["length_km"], 2),
                                  start=ch["start"], end=ch["end"], edge_runs=ch["edge_runs"]) for nm, ch in channels.items()}))
log("values table %s (%d rows, SHA-256 %s)" % (vals["csv"], vals["n_rows"], vals["sha256"][:16]))
rec = FI.save_figure(fig, args.name, figures_dir=args.figures_dir, log=log, expect_width_cm="full")
assert rec["version"] == k, "figure version %d differs from the values version %d" % (rec["version"], k)
for kk in ("png", "pdf", "notes"):
    rec[kk] = fwd(rec[kk])
# the straits on the final PNG (every layer drawn; same pixel grid as the canvas at 300 dpi); reported
from PIL import Image
with Image.open(rec["png"]) as im_:
    png_arr = np.asarray(im_.convert("RGB"))
assert png_arr.shape[:2] == tuple(fig.canvas.get_width_height()[::-1]), "PNG size differs from the canvas"
straits_png = render_sea_links(png_arr, fig, axa, RENDER_SEEDS)
plt.close(fig)
log("straits on the final PNG (all layers): %s" % json.dumps(straits_png))
letters = dict(checks_a["letters"])
for p in axs:
    letters.update(checks_s[p]["letters"])
layout = dict(legends=dict(checks_a["legends"]), letters=letters, legend_artists=checks_a["legend_artists"],
              sea_labels={"(a) " + kk: v for kk, v in labels_a.items()}, ok=bool(checks_a["ok"] and all(c_["ok"] for c_ in checks_s.values())))
iz = df[df["hyriv"] == IZMIT].iloc[0]
i_max = int(np.argmax(map_area)); i_min = int(np.argmin(map_area))
circ = [i for i, r in enumerate(rows) if FI.mouth_style(r, s=1.0)["marker"] == "o"]
i_cmax = circ[int(np.argmax(map_area[circ]))]


def sq(v):
    return "%s (%s)" % ({"o": "circle", "D": "diamond", "s": "square", "v": "triangle"}[v], "%.2f" % shape_factor[v]) if v in shape_factor else ""


def fmt_straits(res):
    return "; ".join("%s: Bosphorus %s, Dardanelles %s" % (kk, "open" if v["Bosphorus"] else "closed", "open" if v["Dardanelles"] else "closed")
                     for kk, v in res["tests"].items())


ID_KEYS = {"a", "b", "hyriv", "covered_by", "station"}


def fmt_num(v):
    """number with thousands separators (integers as integers, other values with up to 4 decimals)."""
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return FI.fmt_thousands(int(v))
    v = float(v)
    if not np.isfinite(v):
        return str(v)
    s = ("%.4f" % v).rstrip("0").rstrip(".")
    ip, _, dp = s.partition(".")
    neg = ip.startswith("-")
    ip = FI.fmt_thousands(int(ip.lstrip("-"))) if ip.lstrip("-") else "0"
    return ("-" if neg else "") + ip + ("." + dp if dp else "")


def hjson(obj, key=None):
    """compact text of a dict or list for the notes: numbers with thousands separators (identifiers under ID_KEYS kept as they are),
    list items separated by '; ' so that the separators stay unambiguous."""
    if isinstance(obj, dict):
        return "{" + ", ".join("%s: %s" % (k_, hjson(v_, k_)) for k_, v_ in obj.items()) + "}"
    if isinstance(obj, (list, tuple)):
        return "[" + "; ".join(hjson(v_, key) for v_ in obj) + "]"
    if isinstance(obj, (bool, np.bool_)):
        return "true" if obj else "false"
    if isinstance(obj, (int, np.integer, float, np.floating)):
        return str(int(obj)) if key in ID_KEYS else fmt_num(obj)
    return str(obj)


def notes_numbers(text):
    """thousands separators in the notes text outside the json block: the PNG size line and the Counts section (the other sections
    are written with separators by this script). Returns the new text."""
    head, sep, tail = text.partition("```json p2_fig_notes")
    out, sec = [], ""
    for ln in head.split("\n"):
        if ln.startswith("## "):
            sec = ln[3:].strip()
        if ln.startswith("- PNG: "):
            ln = re.sub(r"(\d+) x (\d+) px", lambda m_: "%s x %s px" % (FI.fmt_thousands(int(m_.group(1))), FI.fmt_thousands(int(m_.group(2)))), ln)
        if sec == "Counts":
            m_ = re.match(r"^(- [A-Za-z0-9_]+: )(-?\d+)(\.\d+)?$", ln)
            if m_:
                ln = m_.group(1) + ("-" if m_.group(2).startswith("-") else "") + FI.fmt_thousands(int(m_.group(2).lstrip("-"))) + (m_.group(3) or "")
        out.append(ln)
    return "\n".join(out) + sep + tail


def notes_bare_numbers(text, ids):
    """numbers of four or more integer digits without separators outside the json block that are not identifiers (hyriv, station),
    years of dates and times, hash prefixes or parts of file names and paths."""
    head = text.partition("```json p2_fig_notes")[0]
    bad = []
    for m_ in re.finditer(r"(?<![\w.,/:-])(\d{4,})(?![\w/-])", head):
        tok = m_.group(1)
        pre, post = head[max(m_.start() - 1, 0):m_.start()], head[m_.end():m_.end() + 1]
        if int(tok) in ids or pre == "#":
            continue
        if 1900 <= int(tok) <= 2100 and re.search(r"(January|February|March|April|May|June|July|August|September|October|November|December) $",
                                                  head[max(m_.start() - 12, 0):m_.start()]):
            continue
        if post == "-" or pre == "-" or re.match(r"\d{4}-\d{2}-\d{2}", head[m_.start():m_.start() + 10]):
            continue
        if post == "." and head[m_.end():m_.end() + 4] in (".csv", ".npz", ".png", ".pdf", ".md", ".py"):
            continue
        if post == "," and re.match(r",\d{3}", head[m_.end():m_.end() + 4]):
            continue
        bad.append(head[max(m_.start() - 30, 0):m_.end() + 10].replace("\n", " "))
    return bad


MEMBER_TEXT = {"set_a": "set A", "set_b_only": "set B only", "set_c_only": "set C only"}


def disp_text(d):
    nm_ = (" %s" % d["name"]) if d["name"] else ""
    cn_ = (" %s" % d["covered_by_name"]) if d["covered_by_name"] else ""
    return ("%d%s (%s, %s) drawn %.2f pt from its mouth (%.4f° E %.4f° N) at %.4f° E %.4f° N, beside %d%s, whose marker covered it (centres %.2f pt "
            "apart at the true positions); %.2f pt from the nearest other marker, leader %.2f pt from other markers, %d station dots under the marker "
            "and %d under the leader" % (d["hyriv"], nm_, d["sea"], MEMBER_TEXT[d["membership"]], d["shift_pt"], d["lon_true"], d["lat_true"],
                                         d["lon_drawn"], d["lat_drawn"], d["covered_by"], cn_, d["centre_distance_true_pt"], d["clearance_pt"],
                                         d["leader_clearance_pt"], d["station_dots_covered"], d["station_dots_under_leader"]))


def chan_text(nm, ch):
    return ("%s: path of %d mask pixels (distance to land at least %.1f, median %.1f mask pixels), %s%s, %d vertices drawn, "
            "%d of %s samples on land pixels, stroke length %.1f km from %.3f° E %.3f° N to %.3f° E %.3f° N, coast-grey edges on %d run(s), %.1f km" % (
                nm, ch["n_mask_px"], ch["min_clearance_mask_px"], ch["median_clearance_mask_px"],
                ("moving average of %d vertices" % ch["window"]) if ch["window"] > 1 else "the pixel path itself (every smoothing window put samples on land)",
                (", Douglas-Peucker %.4f degree" % ch["tol_deg"]) if ch["tol_deg"] > 0 else ", no simplification", len(ch["vertices"]), ch["land_samples"],
                FI.fmt_thousands(ch["samples"]), ch["length_km"], ch["start"][0], ch["start"][1], ch["end"][0], ch["end"][1], len(ch["edge_runs"]),
                ch["edged_km"]))


drawn = [
    "layout: map (a) at full width (%.2f x %.2f cm axes) above the strip panels (b), (c) and (d) (%.2f x %.2f cm each), which share four sea rows: Black Sea, "
    "Sea of Marmara, Aegean Sea, Mediterranean Sea from top to bottom; (c) and (d) share one x axis; outer frame; boxed panels; panel letters (a) to (d) "
    "boxed in the upper left corners" % (map_w, map_h, strip_w, strip_h),
    "(a) map box %.1f to %.1f° E, %.1f to %.1f° N (coast cache box of p2_map_helpers, as v3); land raster from the EMODnet / GEBCO mask (%s x %s mask pixels, "
    "drawn at %s x %s output pixels, rasterised in the PDF), vector coastline (%d segments, %s vertices, 0.45 pt), no national boundary line, degree ticks 26 "
    "to 44° E and 36 to 42° N" % (W, E, S, N, FI.fmt_thousands(bm["mask_px"][0]), FI.fmt_thousands(bm["mask_px"][1]), FI.fmt_thousands(bm["land_raster_px"][0]),
                                FI.fmt_thousands(bm["land_raster_px"][1]), bm["coast_segments"], FI.fmt_thousands(bm["coast_vertices"])),
    "(a) straits: a sea-coloured line of %.1f pt over the coastline along a water path of the mask through the Bosphorus and the Dardanelles (Dijkstra over "
    "the water pixels with step cost 1 + %.0f / (distance to land in mask pixels), which keeps the path away from land), smoothed by the largest moving "
    "average of %s vertices whose line keeps every sample (every %.2f mask pixel) on water pixels; coast-grey edges (%s) of %.1f pt on both sides of the "
    "segments that lie between two coasts (first land pixel of the mask, mask pixel %.3f pt, within %.2f pt on both sides along the normal of the "
    "segment); %s; %s; the stroke lengths are lengths of the drawn lines, which run beyond the strait entrances into open water, not strait lengths" % (
        CHANNEL_LW, CHANNEL_K, ", ".join(str(w_) for w_ in SMOOTH_WINDOWS), CHANNEL_SAMPLE_PX, CHANNEL_EDGE_COLOUR, CHANNEL_EDGE_LW, MASK_PX_PT, EDGE_LIM_PT,
        chan_text("Bosphorus", channels["Bosphorus"]), chan_text("Dardanelles", channels["Dardanelles"])),
    "(a) HydroRIVERS reaches with upland area at least %s km2 as lines of %.1f pt in the river neutral (%s reaches, %d cut under the keys, the panel letter and "
    "the sea labels)" % (FI.fmt_thousands(RIVER_MIN_UPLAND_KM2), RIVER_LW, FI.fmt_thousands(rv["reaches"]), rv["cut"]),
    "(a) the %d set C mouths of %s at lon_mouth, lat_mouth (%d markers displaced, see below): fill by membership (set A %d in the sea colour with a black "
    "edge; set B only %d white with a sea-colour edge of %.1f pt and a black outer ring of %.2f pt, drawn above the set A markers; set C only %d grey), "
    "shape by the reason for leaving set A (lagoon diamond %d, distant pairing square %d, incomplete basin downward triangle %d, circle %d), dam glyph "
    "(black upward triangle, %.0f pt2) at the centre of %d markers; larger markers drawn first within a class" % (
        len(rows), os.path.basename(MASTER), len(cover_of), n_cls["set_a"], n_cls["set_b_only"], SETB_LW, RING_EXTRA_PT, n_cls["set_c_only"],
        n_shape["lagoon"], n_shape["distant"], n_shape["incomplete"], len(rows) - sum(n_shape.values()), ds_["s"], n_flag["dam"]),
    "(a) marker area: drawn %.2f to %.2f pt2 (smallest %d, %s km2, %s; largest %d, %s km2, %s); base size of p2_figstyle.marker_size_upland %.2f to %.2f "
    "pt2 (8 to 42 pt2 rising with log10 of upland_km2 between 500 and 80,000 km2) times the shape factor of p2_figstyle.mouth_style: %s; the largest "
    "circle is %d (%s km2, %.2f pt2); the size key shows circles" % (
        map_area.min(), map_area.max(), int(rows[i_min]["hyriv"]), FI.fmt_thousands(rows[i_min]["upland_km2"]), sq(FI.mouth_style(rows[i_min], s=1.0)["marker"]),
        int(rows[i_max]["hyriv"]), FI.fmt_thousands(rows[i_max]["upland_km2"]), sq(FI.mouth_style(rows[i_max], s=1.0)["marker"]), map_s.min(), map_s.max(),
        ", ".join(sq(v) for v in ("o", "D", "s", "v") if v in shape_factor), int(rows[i_cmax]["hyriv"]), FI.fmt_thousands(rows[i_cmax]["upland_km2"]),
        map_area[i_cmax]),
    "(a) displaced markers: at the true positions %d pairs of markers cannot be told apart at print (more than %d%% of the smaller marker's diameter along "
    "the line of centres inside the larger marker; area-equivalent radii plus half the edge): %s; the smaller marker of each is drawn beside the larger one, "
    "at %.1f pt of visible leader beyond the edges (a larger distance only when no direction is free), in the free direction (keys, labels, letter and frame "
    "excluded, at least %.1f pt from every other marker) that covers the fewest station dots and deviates least from the direction of its true offset, and "
    "joined to its mouth by a black leader of %.1f pt drawn below the markers: %s; after the displacement %d such pairs" % (
        len(pairs_true), int(round(100 * SEPARABLE_FRAC)), "; ".join("%d and %d" % (int(rows[i]["hyriv"]), int(rows[j]["hyriv"])) for i, j in pairs_true),
        DISP_LEADER_VIS_PT, DISP_CLEAR_PT, DISP_LW, "; ".join(disp_text(d) for d in disp_rec), len(pairs_drawn)),
    "(a) %d pairs of drawn mouth markers still touch or overlap at print (conservative outlines: circumradius of the shape plus half the edge), each with "
    "at most %d%% of the smaller marker's diameter inside the larger one; deepest %s" % (
        len(map_overlaps), int(round(100 * SEPARABLE_FRAC)),
        "; ".join("%d and %d by %.2f pt (centres %.2f pt apart)" % (o["a"], o["b"], o["depth_pt"], o["centre_pt"]) for o in map_overlaps[:4])),
    "(a) dam glyphs: every marker drawn above a dam-flagged marker keeps at least %.2f pt from its glyph (actual marker outlines), so each glyph lies on its "
    "own marker" % glyph_min,
    "(a) %d of the %d stations of %s (keys lon, lat; %d lie west of the box) as grey dots of %.1f pt2, nearest mouth %.2f to %.2f km (median %.2f km, "
    "haversine), all within %s km of a mouth; %d of the %d distinct P1 stations are among them (the P1 station 27606 of the distant İzmit mouth %d, %.2f km, "
    "is not in the cache); paired stations are not marked on the map: at this print scale a P1 station lies %.2f to %.2f pt (median %.2f pt) from the centre "
    "of its mouth, %d of the %d outside the drawn marker radius, so the pairing is shown in (c) and (d)" % (
        pool_lon.size, n_pool_all, os.path.basename(CANDIDATES), n_pool_all - pool_lon.size, POOL_STYLE["s"], pool_km.min(), pool_km.max(),
        np.median(pool_km), FI.fmt_thousands(C.PAIR_RADIUS_KM), n_p1_in_pool, len(p1_set), IZMIT, float(iz["p1_km"]), p1_off_pt.min(), p1_off_pt.max(),
        np.median(p1_off_pt), n_p1_outside, len(rows)),
    "(a) keys on empty land outside Türkiye, in the Syrian and Iraqi strip (from %.2f° E to %.2f° E, strict zone 37.6 to 45.0° E south of 36.55° N), all "
    "glyphs at %.0f pt2 area before the shape factor: Set A (circle in four quarters: Black Sea upper left, Sea of Marmara upper right, Aegean Sea lower "
    "left, Mediterranean Sea lower right, black edge), Set B only (white circle, ring of the four sea colours in the same quarters, black outer ring), Set C "
    "only (grey circle); shapes as black outlines on white (Lagoon, Distant pairing, Incomplete basin); the dam glyph on a white circle (Dam); the GTSM "
    "station dot; the river line (River); in the Georgian zone north of the border the upland size scale (white circles of %.1f, %.1f and %.1f pt2 for "
    "500, 5,000 and 50,000 km2)" % (STRIP_KEY_LON0, boxes_a["a_membership_flags"][2], S_KEY, s_key[0], s_key[1], s_key[2]),
    "(a) sea names at %.1f pt placed by p2_map_helpers.place_sea_labels clear of the mouths and stations: %s" % (
        FI.FS_LEGEND, "; ".join("%s at %.2f° E %.2f° N (%s, sea pixels %.3f)" % (v["text"], v["lon"], v["lat"], "on land beside the sea" if v["on_land"] else "in the sea",
                                                                             v["sea_fraction"]) for v in labels_a.values())),
    ("(a) leader line (%.2f pt, sea label colour) from the bottom of the Sea of Marmara label at %.3f° E %.3f° N to open water at %.3f° E %.3f° N "
     "(sea pixels within %.2f degree of the end %.3f), %.1f pt long, at least %.2f pt from every station dot and mouth marker; the shortest such "
     "leader from the bottom edge of the label box" % (
         LEADER_LW, leader["start"][0], leader["start"][1], leader["end"][0], leader["end"][1], LEADER_SEA_MARGIN_DEG, leader["end_sea_fraction"],
         leader["length_pt"], leader["clearance_pt"]))
    if leader else "(a) no leader line (every sea name on sea pixels)",
    "(b) upland_km2 of every mouth on a log axis (400 to 100,000 km2, ticks 500, 5,000 and 50,000 as the size scale of (a)); dotted grey line at %s km2 "
    "(upland threshold of the outlet scope, spec 2.3), keyed 'Upland threshold' in the head room of (b); sea names with a set A circle in the sea colour "
    "between the name and the axis (sea colour key of the figure); 'Set A median' key in the head room of (b)" % FI.fmt_thousands(SCOPE_UPLAND_KM2),
    "(c) p1_km and (d) p2_km on one shared log axis, 0.2 to 70 km (ticks 0.5, 1, 2, 5, 10, 25, 50 in both); dotted grey line at %s km in both, labelled "
    "'%s' at its top (the P3 radius and the distant-pairing threshold, spec 2.4), centred on the line%s; the İzmit mouth %d (set B only, distant pairing "
    "square, Sea of Marmara row) at %.2f km in (c) and %.2f km in (d), the only values beyond 25 km" % (
        FI.fmt_thousands(C.PAIR_RADIUS_KM), REF_LABEL,
        (" and shifted left by %s pt in (c) and %s pt in (d) to stay %.1f pt inside the right spine" % (ref_shift_pt.get("c", 0.0), ref_shift_pt.get("d", 0.0),
                                                                                                     REF_LABEL_MARGIN_PT))
        if max(ref_shift_pt.values()) > 0 else " (at least %.1f pt inside the right spine, %s px in the render test)" % (
            REF_LABEL_MARGIN_PT, " and ".join("%s" % key_res["(%s) %s" % (p_, REF_LABEL)]["right_margin_px"] for p_ in ("c", "d"))),
        IZMIT, float(iz["p1_km"]), float(iz["p2_km"])),
    "(b) to (d): markers of the map convention at %.0f pt2 base area (fill by membership, shape by flag with the shape factors, dam glyph at the centre, "
    "black outer ring on set B only); y spread by a deterministic swarm in print points around the row centre (greedy placement in steps of %.3f of the "
    "largest marker radius, then pairwise vertical relaxation inside the half-width); every pair of markers of a row at least %.1f pt apart edge to edge "
    "(smallest %.3f pt; %d pairs closer, %d overlapping); swarm half-width of each row and panel the smallest one in %.2f pt steps at which this holds; row "
    "heights: %s (half height in pt: the largest swarm half-width of the row in (b) to (d) plus the largest marker radius, a gap of %.1f pt, a tick of "
    "%.1f pt and %.1f pt padding; at least %.0f pt); thin grey lines between the sea rows" % (
        S_STRIP, SWARM_CAND_FRAC, SWARM_GAP_PT, swarm_min_clear, n_below_gap_total, n_overlap_total, HALF_STEP_PT,
        "; ".join("%s %.2f (swarm %.2f)" % (FI.sea_display(s), row[s]["half_height_pt"], row[s]["swarm_half_pt"]) for s in FI.SEA_ORDER),
        TICK_GAP_PT, TICK_LEN_PT, ROW_PAD_PT, MIN_ROW_HALF_PT),
    "(b) to (d): set A median of the sea (set_a_pre_g1 = 1, spec 2.3, the basis of IJC Table 2) as two black ticks (%.1f pt wide, %.1f pt long) above and "
    "below the row, %.1f pt outside the swarm envelope of that row in that panel (largest |offset| plus marker radius); smallest clearance between a tick "
    "and any marker %.2f pt" % (TICK_LW, TICK_LEN_PT, TICK_GAP_PT, tick_clear_min),
    "set A medians: %s; equal to the set A medians of %s, the latest Table 2 values file at run time (rows upland_median, p1_median, p2_median)" % (
        "; ".join("%s upland %s km2, P1 %.2f km, P2 %.2f km (n = %d of %d)" % (FI.sea_display(s), FI.fmt_thousands(med[s]["upland_km2"]), med[s]["p1_km"],
                                                                         med[s]["p2_km"], n_sea_a[s], n_sea[s]) for s in FI.SEA_ORDER),
        os.path.basename(TABLE02_VALUES)),
    "key definitions for the caption: %s (%s); P1 station, the nearest qualifying GTSM station of the mouth (p1_station); P2 station, the second nearest "
    "(p2_station); 25 km radius, the P3 radius (the radius of the qualifying stations whose daily maximum forms P3) and the distance beyond which a P1 "
    "pairing is flagged distant (spec 2.4); distances are the stored straight distances p1_km and p2_km of the master table; displaced markers (above) "
    "are joined to their mouths by a thin black line" % (POOL_LABEL, POOL_DEFINITION),
    "not drawn: the P1 and P2 station positions (see above), the full GTSM station set of the box (1,312 of the %s stations, count of the v3 log of "
    "11 September 2026), any P2 or P3 result" % FI.fmt_thousands(N_GTSM_ALL),
]
counts = dict(mouths=len(rows), set_a=n_cls["set_a"], set_b_only=n_cls["set_b_only"], set_c_only=n_cls["set_c_only"], set_b_total=int(df["set_b"].sum()),
              dam=n_flag["dam"], lagoon_flag=n_flag["lagoon"], distant_pairing=n_flag["distant"], incomplete_basin=n_flag["incomplete"],
              shape_lagoon=n_shape["lagoon"], shape_distant=n_shape["distant"], shape_incomplete=n_shape["incomplete"], shape_circle=len(rows) - sum(n_shape.values()),
              mouths_black_sea=n_sea["Black Sea"], mouths_marmara=n_sea["Marmara"], mouths_aegean=n_sea["Aegean"], mouths_mediterranean=n_sea["Mediterranean"],
              set_a_black_sea=n_sea_a["Black Sea"], set_a_marmara=n_sea_a["Marmara"], set_a_aegean=n_sea_a["Aegean"], set_a_mediterranean=n_sea_a["Mediterranean"],
              gtsm_stations_drawn=int(pool_lon.size), gtsm_stations_in_cache67=int(n_pool_all), p1_stations_distinct=len(p1_set), p1_stations_in_drawn_set=n_p1_in_pool,
              p1_not_in_cache67=in67["p1"].count(0), p2_not_in_cache67=in67["p2"].count(0),
              river_reaches=rv["reaches"], river_cut=rv["cut"], coast_segments=bm["coast_segments"], coast_vertices=bm["coast_vertices"],
              upland_km2_min=float(df["upland_km2"].min()), upland_km2_max=float(df["upland_km2"].max()), upland_km2_median_all=float(df["upland_km2"].median()),
              p1_km_min=float(df["p1_km"].min()), p1_km_max=float(df["p1_km"].max()), p1_km_median_all=float(df["p1_km"].median()),
              p2_km_min=float(df["p2_km"].min()), p2_km_max=float(df["p2_km"].max()), p2_km_median_all=float(df["p2_km"].median()),
              p1_beyond_25km=int((df["p1_km"] > C.PAIR_RADIUS_KM).sum()), p2_beyond_25km=int((df["p2_km"] > C.PAIR_RADIUS_KM).sum()),
              map_marker_drawn_pt2_min=float(map_area.min()), map_marker_drawn_pt2_max=float(map_area.max()),
              map_marker_base_pt2_min=float(map_s.min()), map_marker_base_pt2_max=float(map_s.max()), map_marker_overlapping_pairs=len(map_overlaps),
              map_nonseparable_pairs_true=len(pairs_true), map_nonseparable_pairs_drawn=len(pairs_drawn), map_markers_displaced=len(cover_of),
              dam_glyphs_on_other_markers=len(glyph_bad),
              p1_offset_pt_median=float(np.median(p1_off_pt)), p1_outside_marker=n_p1_outside, swarm_overlapping_pairs=n_overlap_total,
              swarm_pairs_below_gap=n_below_gap_total, swarm_min_clearance_pt=round(swarm_min_clear, 3),
              median_tick_min_clearance_pt=round(tick_clear_min, 3))
file_check_note = ("%d fail, %d warn, %d pass, %d info at export (code/88_p2_ijc_fig_checks.py through p2_figstyle_ijc.save_figure on the PNG and the "
                   "PDF only, before this notes file existed; the info rows include the rows that need the notes file); the complete check of PNG, PDF "
                   "and notes is the checker report written after the notes (review/p2_ijc_fig_checks_%s_v%d.csv)" % (
                       rec["ijc_checks"]["fail"], rec["ijc_checks"]["warn"], rec["ijc_checks"]["pass"], rec["ijc_checks"]["info"], args.name, k))
extra = dict(script_version=SCRIPT_VERSION,
             widths_ijc_cm="8.3 single column and 17.0 full width, provisional (spec r9, retarget section, consequence 2); the spec lists no intermediate "
                           "width (the style layer and the checker also accept 12.0 cm)",
             widths_status="provisional pending the author: 8.3 cm single column and 17.0 cm full width (design_spec_paper2_2026-09-11_r9.md, section Retarget "
                           "to the journal, consequence 2)",
             ijc_file_checks=file_check_note,
             table02_crosscheck="%s (latest of %s at run time)" % (os.path.basename(TABLE02_VALUES), ", ".join(TABLE02_FOUND)),
             map_box_deg="%.1f to %.1f E, %.1f to %.1f N" % (W, E, S, N), panels=4,
             key_boxes_deg=hjson({kk: [round(v, 3) for v in b] for kk, b in boxes_a.items()}),
             strip_zone_deg="(%.2f, %.2f, %.2f, %.2f)" % zones["syria_iraq_strip"], key_text_margin_deg="strip %.3f, size scale %.3f" % (margin_a1, margin_a2),
             strip_key_render_tests=hjson(key_res), text_overlap_test="%d drawn texts, 0 overlapping pairs" % n_texts,
             frame_clearance=hjson(frame_clear), swarm=hjson(swarm_rec), rows_pt=hjson({kk: {q: round(v, 2) for q, v in d.items()} for kk, d in row.items()}),
             median_ticks_pt=hjson(ticks_rec),
             land_raster="%s x %s px, straits %s, sea links %s" % (FI.fmt_thousands(bm["land_raster_px"][0]), FI.fmt_thousands(bm["land_raster_px"][1]),
                                                                  hjson(bm["land_raster"]["straits"]), hjson(bm["land_raster"]["connectivity"]["open"])),
             pdf_raster_straits=hjson(rec["raster_straits"]),
             straits_render_basemap="land raster, coastline strokes, channels, rivers and sea labels (data, keys and letter hidden), sea-like pixels (nearer "
                                    "the sea colour than the land colour, luminance above the level): %s" % fmt_straits(straits_basemap),
             straits_render_with_stations="as above plus the station dots: %s" % fmt_straits(straits_stations),
             straits_render_without_strait_mouths="every layer drawn except the mouth markers %s (within %.2f degree of a channel vertex): %s" % (
                 near_strait_ids, STRAIT_NEAR_DEG, fmt_straits(straits_no_near)),
             straits_final_png="every layer drawn: %s; the Karamenderes set A mouth 20614993 (26.21° E, 40.01° N, about 5 pt across at print) sits on the "
                               "Aegean entrance of the Dardanelles; the marker is neither moved nor covered (that would move or hide data), so whether the "
                               "entrance may stay closed by it is the author's decision" % fmt_straits(straits_png),
             station_dots_near_channels="station dots (drawn above the channel lines) within 1.5 pt of a channel line, distance in pt: %s" % "; ".join(
                 "%s: %s" % (nm_, ", ".join("station %d at %.3f° E %.3f° N, %.2f" % t_ for t_ in v_) if v_ else "none") for nm_, v_ in chan_dots.items()),
             marker_size_rule="map: base 8 to 42 pt2 (p2_figstyle.marker_size_upland) times the shape factor; strips: %.0f pt2 base; keys: %.0f pt2" % (S_STRIP, S_KEY),
             map_marker_overlaps=hjson(map_overlaps),
             displaced_map_markers=hjson(disp_rec),
             relation_to_v2="review round 2 of 24 September 2026: latest Table 2 cross-check, displaced non-separable map markers with leaders, swarm gap "
                            "enforced with relaxation, channel lines kept on water pixels with coast-grey edges and stroke lengths, (c) and (d) on one axis, "
                            "'25 km radius' labels, full shape names in the key, thousands separators in the notes; v2 kept unchanged",
             relation_to_v1="review round 1 of 24 September 2026: set A medians, median ticks outside the swarm, rows sized by the swarm, neutral "
                            "membership and shape keys, dark ring on the open markers, strait channels, Sea of Marmara leader, labelled reference "
                            "lines; v1 kept unchanged",
             relation_to_journal_v3="one map instead of the two stacked maps of figures/fig01_study_area_v3 (12 cm); the sea colour key at the sea names of (b); "
                                  "the paired stations of v3 (b) replaced by the distance strips of (c) and (d); v3 kept unchanged",
             seconds=round(time.time() - T0, 1))
# the notes: assembled by p2_figstyle_ijc.write_notes in a scratch folder, thousands separators added outside the json block, written once
notes_final = rec["notes"]
assert not os.path.exists(notes_final), "never overwrite: %s" % notes_final
tmpdir = tempfile.mkdtemp(prefix="p2_fig01_notes_")
rec_tmp = dict(rec, notes=os.path.join(tmpdir, os.path.basename(notes_final)).replace("\\", "/"))
_w_saved = FI.WIDTHS_CM
try:
    FI.WIDTHS_CM = (FI.WIDTH_ONE_COL_CM, FI.WIDTH_TWO_COL_CM)     # the Style line of the notes names the widths of the spec only
    tmp_notes = FI.write_notes(rec_tmp, drawn=drawn, data_files=[MASTER, coast["cache"], rivers["cache"], CANDIDATES, TABLE02_VALUES], counts=counts,
                               colours=dict(FI.SEA_COLOURS, **{POOL_LABEL.lower(): FI.NEUTRALS["reference"]}), colormaps=[], layout_checks=layout,
                               script=SCRIPT, extra=extra, values=vals)
finally:
    FI.WIDTHS_CM = _w_saved
with open(tmp_notes, encoding="utf-8") as f_:
    txt0 = f_.read()
txt = notes_numbers(txt0).replace(fwd(tmp_notes), notes_final)
assert txt.partition("```json p2_fig_notes")[2] == txt0.partition("```json p2_fig_notes")[2], "the json block changed"
id_set = set(int(v) for v in df["hyriv"]) | set(int(v) for v in df["p1_station"]) | set(int(v) for v in df["p2_station"]) | set(int(v) for v in pool_idx)
bare = notes_bare_numbers(txt, id_set)
log("notes numbers: %d numbers of four or more digits without separators outside the json block%s" % (len(bare), (": %s" % bare[:8]) if bare else ""))
assert not bare, bare[:8]
FI.assert_text_rules([txt], "notes", allow_turkey=True)
with open(notes_final, "x", encoding="utf-8") as f_:
    f_.write(txt)
notes = notes_final
log("wrote %s, %s, %s, %s (%.1f s)" % (rec["png"], rec["pdf"], fwd(notes), vals["csv"], time.time() - T0))
log("record: %s" % json.dumps({kk: rec[kk] for kk in ("version", "width_cm", "height_cm", "dpi", "png_px", "png_bytes", "pdf_bytes", "font_families", "pdf_span_pt",
                                                      "fs_min_drawn", "fs_max_drawn")}))
log("IJC file checks at export: %s" % json.dumps({kk: rec["ijc_checks"][kk] for kk in ("fail", "warn", "pass", "info", "warn_rows")}))
log("=== done in %.1f s" % (time.time() - T0))
