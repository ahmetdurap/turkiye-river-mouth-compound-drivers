"""94_p2_ijc_figS02_pairing_and_screen.py  Supplement figure S02 of this study (compound flood drivers at the river mouths of Türkiye)
for the paper: (a) regional locator map of the two zoom windows with the set B
mouths of the region, (b) and (c) the station pairing in the zoom windows Gulf of Saros and İzmit Bay, (d) and (e) the spike screen
windows of the two detected artefact dates. Script version v4 (24 September 2026, review round 2); writes figure version v4.

Purpose
  The batch 1 (earlier layout) supplement figure figS_pairing_and_screen_v3 (code/86_p2_figS_pairing_and_screen.py) redrawn for the IJC at
  the full width of 17.0 cm (provisional width, spec r9 retarget section, consequence 2), height at most about 20 cm, every text at
  least 7.0 pt (IJC style layer code/p2_figstyle_ijc.py: ticks 7.5 pt, keys, labels and sea names 7.0 pt, axis labels 8.5 pt, panel
  letters 9.5 pt). The data loading, the pairing geometry, the zoom land smoothing, the strait test and the render checks are
  imported unchanged from script 86.

Panels
  (a) Regional locator map 25.70 to 30.90° E, 39.85 to 41.65° N at its own latitude aspect (v3; the full map box 25 to 45° E is the
      IJC figure 1, panel (a), code/89_p2_ijc_fig01_study_area.py): land and coastline from the land mask as in the zoom windows
      (script 86 zoom_land), the Bosphorus and the Dardanelles kept open by sea-coloured channel strokes along the widest water path
      of the mask (asserted open on the rendered image); the set B mouths inside the box as white circles, the two re-paired mouths
      (İzmit 20597551, Saros 20600865) ringed; the two zoom windows as rectangles labelled (b) and (c); the sea names in the sea.
  (b), (c) Zoom windows Gulf of Saros (26.35 to 27.05° E) and İzmit Bay (28.90 to 30.10° E, 40.62 to 41.38° N), each at its own
      latitude aspect, smoothed mask coastline: every set B mouth inside the window with a solid connector to its P1 station (nearest
      same-sea station, black square) and a dashed connector to its P2 station (second same-sea station, white triangle); the nearest
      station before the re-pairing of a re-paired mouth (cache67_nearest_station, cross) with a dotted grey connector; the GTSM
      stations within 25 km of a set B mouth inside the window as diamonds, filled grey when the station carries the sea label of
      that mouth (column p3_qualifying_stations) and open when it carries another sea label; a station drawn with a P1, P2 or
      previous-station mark is not drawn again as a diamond; every connector labelled at its station with the stored straight
      distance (one decimal, km), clear of every data mark and of the coastline; a 10 km scale bar above each window; the Bosphorus
      channel stroke in (c) as in (a).
  (d), (e) Spike screen (spec r9 section 3.1, D11): the surge daily maximum (not screened) at the stations flagged by the surge rule
      on 22 April 1997 (2 stations) and 27 January 2001 (13 stations), 10 days before to 10 days after each date, lines in the Black
      Sea colour; flagged values as white circles spread horizontally about day 0 so that no two circles overlap; the station 99th
      percentiles and the screen thresholds max(5 p99, 0.5 m) of the flagged stations as two grey bands from their smallest to their
      largest value; the number of flagged stations beside the panel letter; the largest value annotated with its station
      coordinates. One legend for (d) and (e) below both panels.
  One key for (a) to (c), outside the map frames to the right of (a), vertically centred on (a). No statistic of dependence between
  discharge and water level is computed or drawn (gate G2).

Inputs (read only; paths from p2_config; every name passes p2_figstyle_ijc.assert_allowed_inputs)
  <P2_ROOT>/tables/p2_outlets_master_v4.csv            OUTPUTS["OUTLETS_MASTER_V4"]
  <P2_ROOT>/cache/p2_mouth_series_v2.npz               OUTPUTS["MOUTH_SERIES_V2"] (det_* keys, meta)
  <P2_ROOT>/cache/gtsm_mouth_stations_daily_1980_2024.npz   CACHE67 (379 station coordinates, surge_dmax)
  <P2_ROOT>/cache/p2_extra_stations_daily_1980_2024_v1.npz  OUTPUTS["EXTRA_STATIONS"] (İzmit stations)
  <P2_ROOT>/cache/p2_coast_box_v1.npz                  OUTPUTS["COAST_CACHE_V1"] (mask, coast segments)
Outputs (never overwritten; the first free version number is taken)
  figures/IJC/figS02_pairing_and_screen_ijc_v<k>.png (300 dpi), .pdf (vector, land fills at 300 dpi, Arial embedded) and
  _v<k>_notes.md (factual content record in the batch 1 format, no caption); tables/IJC/figvalues/
  p2_figS02_pairing_and_screen_ijc_values_v<k>.csv with _meta.json (every plotted number, inputs with SHA-256); the IJC checker
  report review/p2_ijc_fig_checks_figS02_pairing_and_screen_ijc_v<k>.csv (or the next free _rN name); logs/94_p2_ijc_figS02_pairing_and_screen.log
Spec sections
  design_spec_paper2_2026-09-11_r9.md: retarget to the IJC (widths, consequence 2), 2.4 (pairing, sea labels, P3 radius), 3.1 (spike
  screen, D11), 6 (supplement items pairing maps and spike screen, house figure rules).
Usage
  python -B code/94_p2_ijc_figS02_pairing_and_screen.py [--figures DIR] [--figvalues DIR] [--report PATH] [--no-checker]
  --figures DIR and --figvalues DIR   output folders (defaults figures/IJC and tables/IJC/figvalues); a scratch folder for trials
Versions
  v1 (24 September 2026): first IJC version, from script 86 (figure v3) re-laid for 17.0 cm and the 7.0 pt minimum. Kept as
     code/_prev/94_p2_ijc_figS02_pairing_and_screen_prev_review1.py; figure v1 files kept unchanged.
  v2 (24 September 2026, review round 1 of figure v1): locator overview, black and white station marks with distance labels, letters
     (a) to (e), one key outside the frames, one-decimal zoom ticks, bands in (d) and (e). Kept as
     code/_prev/94_p2_ijc_figS02_pairing_and_screen_prev_review2.py; figure v2 files kept unchanged.
  v3 (24 September 2026, review round 2 of figure v2; figure v3 files kept unchanged, script state kept as
     code/_prev/94_p2_ijc_figS02_pairing_and_screen_prev_v3labels.py):
     (1) blocking: the stations within 25 km are split by sea label: Same-sea station within 25 km (grey diamonds; 324 distinct
         stations, column p3_qualifying_stations) and Other-sea station within 25 km (open diamonds; 5 distinct stations, 6442, 6443,
         6444, 6445 and 27342, all within 25 km of the Saros mouth), 329 in all; per mouth equal to gtsm_n_within_25km and
         gtsm_n_qualifying_within_25km of the master table v4 (asserted); the key, the notes and the values table use the same terms;
     (2) blocking: distance labels, sea names and locator letters keep 1 pt from the coastline (smoothed outline densified to 1 display
         pixel) besides the data marks; the render check counts the coastline points under every label (0 asserted);
     (3) panels (d), (e): flagged-value circles spread horizontally about day 0 (no two overlap), the number of flagged stations beside
         the panel letter, the annotation names the station; flagged station lines at full opacity (#332288);
     (4) one legend for (d) and (e) below both panels; the band entries say that they give the range over the flagged stations;
     (5) key terms: Nearest same-sea station (P1), Second same-sea station (P2), Nearest station before re-pairing;
     (6) (a) is a regional locator (the full box is figure 1): no Georgian coast, the rings lie inside the (c) rectangle, the Sea of
         Marmara is written in the sea without a leader line, the key is vertically centred beside (a);
     (7) values table: locator content, sea labels and distance labels of (b) and (c), station sea labels, the distance of every
         station within 25 km to its nearest set B mouth, how each station is drawn, channel vertices, swarm offsets, counts;
     (8) notes: every number in the json lines of Other carries thousands separators (asserted).
  v4 (24 September 2026, this version; same review round, found on reading the v3 PNG): in v3 the label 10.1 km of the Saros P1
     station sat right under the P2 triangle and the label 37.8 km of the İzmit P1 station had the P2 connector between it and its
     square. Every distance label must now be nearer to its own station mark than to any other station mark or diamond by 2 pt, with
     no connector of another station across the sight line from the mark to the label (ownership_ok; asserted, no relaxed label);
     a label 6 pt or more from its station gets a leader line of 0.4 pt (#555555).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import json
import time
import argparse
import tempfile
import importlib

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
sys.path.insert(0, _P2 + "/code")

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, PathPatch, Patch
from matplotlib.path import Path
from matplotlib.text import Text
from matplotlib.spines import Spine
from matplotlib.axis import Axis
from matplotlib.ticker import FuncFormatter
from matplotlib.legend_handler import HandlerBase, HandlerTuple

import p2_config as C
import p2_figstyle_ijc as FI
import p2_map_helpers as MH
B1 = importlib.import_module("86_p2_figS_pairing_and_screen")     # batch 1 script (not edited): loading, geometry, zoom land, checks

NAME = "figS02_pairing_and_screen_ijc"
SCRIPT = "94_p2_ijc_figS02_pairing_and_screen.py"
SCRIPT_VERSION = "v4"
LOGSTEM = "94_p2_ijc_figS02_pairing_and_screen"
WINDOW_DAYS = B1.WINDOW_DAYS                     # 10 days before and after each detected date
BS = FI.sea_colour("Black Sea")                  # the flagged stations all lie in the Black Sea (asserted with the r2 rule)
ZOOM_SMOOTH = B1.ZOOM_SMOOTH
BOSPHORUS_BOX = B1.BOSPHORUS_BOX
STRAIT_SUPERSAMPLE = B1.STRAIT_SUPERSAMPLE
RADIUS_KM = C.PAIR_RADIUS_KM                     # 25 km, the P3 radius of spec 2.4

# ================================================================ marks (sizes in pt2, widths in pt)
INK = "#000000"
GREY_Q = "#8c8c8c"                               # same-sea stations within 25 km (filled diamonds)
REF = FI.NEUTRALS["reference"]                   # #555555: previous-station connector, band edges, edge of the open diamonds
BAND = FI.NEUTRALS["band"]                       # #d9d9d9: band fill of panels (d) and (e)
LABEL_COLOUR = FI.NEUTRALS["text"]               # #111111: distance labels, locator letters
SEA_HEX = FI.NEUTRALS["sea"]                     # sea face and the strait channel strokes
COL_MOUTH = dict(marker="o", s=13.0, facecolor="#ffffff", edgecolor=INK, linewidth=0.5)
COL_RING = dict(marker="o", s=40.0, facecolor="none", edgecolor=INK, linewidth=0.8)
COL_P1 = dict(marker="s", s=11.0, facecolor=INK, edgecolor="#ffffff", linewidth=0.4)
COL_P2 = dict(marker="^", s=15.0, facecolor="#ffffff", edgecolor=INK, linewidth=0.6)
COL_PREV = dict(marker="x", s=14.0, color=INK, linewidth=0.7)
COL_QS = dict(marker="D", s=6.0, facecolor=GREY_Q, edgecolor="none", linewidth=0.0)       # same-sea station within 25 km
COL_QO = dict(marker="D", s=6.0, facecolor="#ffffff", edgecolor=REF, linewidth=0.5)       # other-sea station within 25 km
LW_P1, LW_P2, LW_PREV = 0.8, 0.8, 0.8
P2_DASH = (0, (2.2, 1.3))                        # dash patterns in points, not scaled by the line width
PREV_DASH = (0, (0.8, 1.4))
Z_Q, Z_CONN, Z_PREVLINE, Z_LOCATOR, Z_P2, Z_P1, Z_PREV, Z_MOUTH, Z_RING, Z_LABEL = 2.6, 2.75, 2.8, 2.7, 3.1, 3.15, 3.2, 3.4, 3.5, 4.5
Z_CHANNEL = MH.Z_COAST + 0.05                    # above the coastline strokes, below the sea names and every data mark
LOC_COLOUR, LOC_LW = "#333333", 0.6
QS_LABEL = "Same-sea station within 25 km"
QO_LABEL = "Other-sea station within 25 km"
KEY_LABELS = ("Mouth", "Re-paired mouth", "Nearest same-sea station (P1)", "Second same-sea station (P2)", "Nearest station before re-pairing",
              QS_LABEL, QO_LABEL, "Zoom window")
Q_DEFINITION = ("GTSM stations of the script 67 cache (379 stations) within 25 km (haversine, Earth diameter 12,742 km) of a set B mouth: %d "
                "distinct stations; %s: the station carries the r2 sea label of that mouth (column p3_qualifying_stations of the master table v4, the "
                "P3 station set of spec 2.4), %d distinct stations; %s: the station carries another r2 sea label (coordinate rule p2_config.sea_r2), "
                "%d distinct stations (%s), all within 25 km of the Saros mouth 20600865; no station is within 25 km of one mouth of its own sea "
                "and of another mouth of another sea. Per mouth the counts equal gtsm_n_within_25km (all) and gtsm_n_qualifying_within_25km (same "
                "sea) of the master table v4 (asserted for the 63 set B mouths). İzmit 20597551 has no station within 25 km. A station drawn "
                "with a P1, P2 or previous-station mark is not drawn again as a diamond")      # filled in main
P_DEFINITION = ("Nearest same-sea station (P1): p1_station, the nearest station that shares the sea label of the mouth; Second same-sea station "
                "(P2): p2_station, the second nearest (spec 2.4). For %d of the %d set B mouths both lie within 25 km. İzmit 20597551 is the "
                "exception: its P1 station 27606 (%.3f km) and P2 station 6475 (%.3f km) are the two nearest stations with its Marmara label, "
                "outside the 379 stations of the script 67 cache and read from the raw GTSM files (p2_extra_stations cache); the mouth carries "
                "the distant pairing flag. Saros 20600865: P1 station 6433 (%.3f km) and P2 station 6434 (%.3f km) carry the Aegean label; the "
                "nearest station 6443 (%.3f km) carries the Marmara label")   # filled in main
PREV_DEFINITION = ("Nearest station before re-pairing: cache67_nearest_station of the master table v4, the nearest station of the script 67 "
                   "cache whatever its sea label (İzmit 20597551: 6711, Black Sea label; Saros 20600865: 6443, Marmara label)")

# ================================================================ layout (cm) at the IJC full width
W_CM = FI.WIDTH_FULL_CM                          # 17.0 (provisional)
L_CM, R_CM = 1.22, 0.34        # left margin holds the zoom tick labels "40.6° N" (7.5 pt) and the (d) axis label
T_CM = 0.16                    # top margin
KEY_GAP_CM = 0.30              # gap between the locator frame and the key
G1_CM = 0.98                   # locator x tick labels plus the zoom titles and scale bars
G2_CM = 0.80                   # zoom x tick labels plus the gap to panels (d) and (e)
B_H_CM = 3.60                  # height of the screen axes
XLAB_CM = 1.00                 # x tick labels and x labels of (d) and (e)
LEG_GAP_CM = 0.06              # between the x labels of (d), (e) and the shared legend
LEG_BOT_CM = 0.16              # between the shared legend and the figure bottom
GZ_CM = 1.25                   # gap between the two columns (holds the tick labels of the right column); same in both rows
SCALE_KM = 10.0

# ================================================================ panel (a): regional locator
LOC_BOX = (25.70, 30.90, 39.85, 41.65)           # (W, E, S, N): the 12 set B mouths of the region, both windows, both straits
LOC_XTICKS = (26.0, 27.0, 28.0, 29.0, 30.0)
LOC_YTICKS = (40.0, 41.0)
LOC_COAST_LW = 0.35
ZOOM_COAST_LW = 0.45
LOC_LABELS = [dict(name="Black Sea", variants=("Black Sea",), prefer=(29.90, 41.45), region=(28.60, 41.20, 30.90, 41.65)),
              dict(name="Sea of Marmara", variants=("Sea of Marmara", "Sea of\nMarmara"), prefer=(28.10, 40.72), region=(27.20, 40.45, 28.85, 41.00)),
              dict(name="Aegean Sea", variants=("Aegean Sea", "Aegean\nSea"), prefer=(25.95, 40.45), region=(25.70, 39.85, 26.45, 40.75))]
# strait channels: widest water path of the mask between two seeds (Dijkstra on the sea cells, step cost 1 + (K / clearance)^2)
CHANNELS = {"Bosphorus": dict(box=(28.95, 29.20, 40.98, 41.25), a=(29.00, 40.99), b=(29.15, 41.24)),
            "Dardanelles": dict(box=(26.10, 26.85, 39.98, 40.50), a=(26.15, 40.03), b=(26.80, 40.45))}
CH_K = 6.0                     # mask pixels
CH_SMOOTH = 7                  # moving average along the path (cells)
CH_DP_DEG = 0.0008
CH_LW_LOC, CH_LW_ZOOM = 0.9, 0.8
RENDER_SEEDS = {"locator": {"Aegean Sea": (25.95, 40.05), "Sea of Marmara": (28.00, 40.75), "Black Sea": (29.60, 41.50)},
                "izmit": {"Sea of Marmara": (29.00, 40.80), "Black Sea": (29.60, 41.32)}}
RENDER_LINKS = {"locator": (("Dardanelles", "Sea of Marmara", "Aegean Sea"), ("Bosphorus", "Sea of Marmara", "Black Sea")),
                "izmit": (("Bosphorus", "Sea of Marmara", "Black Sea"),)}
RENDER_TOL = 10                # a rendered pixel is sea when every channel is within this many levels of the sea colour
LABEL_COAST_PT = 1.0           # labels keep this distance from the coastline
LEADER_MIN_GAP_PT = 6.0        # a distance label placed this far or farther from its station gets a leader line
LEADER_LW, LEADER_END_PT = 0.4, 0.8

# ================================================================ panels (d), (e)
YMIN_FLOOR, YMAX = -0.15, 2.6
YTICKS = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5)
BAND_EDGE_LW = 0.6
P99_DASH = (0, (2.6, 1.4))                       # band edge of the 99th percentiles (dashed, points)
THR_DOT = (0, (0.8, 1.2))                        # band edge of the screen thresholds (dotted, points)
FLAG_S, FLAG_LW = 10.0, 0.6                      # flagged-value circles (pt2, edge pt)
FLAG_GAP_PT = 0.4                                # gap between two circles of the swarm
FLAG_STEP_PT = 0.25
LINE_LW = 0.6
DE_LABELS = ("Flagged station (Black Sea)", "Flagged value", "Station 99th percentile, range over flagged stations",
             "Screen threshold, range over flagged stations")

# zoom windows; the Saros latitude span is derived so that both windows have the same height at their own latitude aspect (as v1)
ZOOMS = [
    dict(key="saros", letter="(b)", title="Gulf of Saros", hyriv=20600865, lon=(26.35, 27.05), lat_mid=40.55, xticks=(26.5, 26.7, 26.9), yticks=(40.4, 40.6),
         channels=(),
         labels=[dict(name="Aegean Sea", variants=("Aegean Sea", "Aegean\nSea"), prefer=(26.55, 40.58), region=(26.35, 40.40, 26.90, 40.76)),
                 dict(name="Sea of Marmara", variants=("Sea of Marmara", "Sea of\nMarmara", "Marmara"), prefer=(26.95, 40.43), region=(26.60, 40.33, 27.05, 40.60))]),
    dict(key="izmit", letter="(c)", title="İzmit Bay", hyriv=20597551, lon=(28.90, 30.10), lat=(40.62, 41.38), xticks=(29.0, 29.5, 30.0), yticks=(40.8, 41.0, 41.2),
         channels=("Bosphorus",),
         labels=[dict(name="Black Sea", variants=("Black Sea",), prefer=(29.80, 41.30), region=(28.90, 41.05, 30.10, 41.38)),
                 dict(name="Sea of Marmara", variants=("Sea of Marmara", "Sea of\nMarmara", "Marmara"), prefer=(29.10, 40.72), region=(28.90, 40.62, 29.60, 41.02))]),
]


def fmt_deg(v, axis, nd=2):
    """Coordinate in the form '39.90° E' with a fixed number of decimals."""
    d = ("E" if v >= 0 else "W") if axis == "x" else ("N" if v >= 0 else "S")
    return "%.*f° %s" % (nd, abs(float(v)), d)


def deg_formatter_fixed(axis, nd=1):
    return FuncFormatter(lambda v, p: fmt_deg(v, axis, nd))


def cm_of(fig, e):
    return e.width / fig.dpi * 2.54, e.height / fig.dpi * 2.54


def json_sep(obj):
    """json text in which every integer or float of magnitude 1,000 or more is written with thousands separators (as a string)."""
    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, (bool, np.bool_)):
            return bool(o)
        if isinstance(o, (int, np.integer)):
            return FI.fmt_thousands(int(o)) if abs(int(o)) >= 1000 else int(o)
        if isinstance(o, (float, np.floating)):
            v = float(o)
            if abs(v) >= 1000:
                return FI.fmt_thousands(v, 2) if v != round(v) else FI.fmt_thousands(v)
            return v
        return o
    s = json.dumps(conv(obj), ensure_ascii=False, default=str)
    bare = re.findall(r'(?<!["\w.,])\d{4,}(?![\w".,])', s)
    assert not bare, "bare numbers in %s: %s" % (s[:80], bare)
    return s


# ================================================================ stations within 25 km (from the 379 cached stations)
def stations_within(D, log):
    """Every GTSM station of the script 67 cache within RADIUS_KM of a set B mouth, with its r2 sea label, its relation to the mouth
    (same or other sea label), the nearest set B mouth within the radius and that distance. Per mouth the counts are asserted equal to
    the master columns gtsm_n_within_25km and gtsm_n_qualifying_within_25km, and the same-sea set to p3_qualifying_stations."""
    b = D["setb"]
    c67 = np.load(C.CACHE67, allow_pickle=True)
    sid = c67["station_index"].astype(int); lon = c67["lon"].astype(float); lat = c67["lat"].astype(float)
    ssea = np.array([C.sea_r2(y, x) for x, y in zip(lon, lat)])
    per = {}
    for _, r in b.iterrows():
        dk = B1.hav_km(float(r["lon_mouth"]), float(r["lat_mouth"]), lon, lat)
        w = dk < RADIUS_KM
        same = w & (ssea == str(r["sea_r2"]))
        q = {int(t) for t in str(r["p3_qualifying_stations"]).split(";") if t.strip() and t.strip() != "nan"}
        assert int(w.sum()) == int(r["gtsm_n_within_25km"]), (int(r["hyriv"]), int(w.sum()), r["gtsm_n_within_25km"])
        assert int(same.sum()) == int(r["gtsm_n_qualifying_within_25km"]), (int(r["hyriv"]), int(same.sum()), r["gtsm_n_qualifying_within_25km"])
        assert set(int(s) for s in sid[same]) == q, (int(r["hyriv"]), sorted(set(int(s) for s in sid[same]) ^ q))
        for i in np.flatnonzero(w):
            s = int(sid[i])
            e = per.setdefault(s, dict(station=s, lon=float(lon[i]), lat=float(lat[i]), sea=str(ssea[i]), rel=set(), hyriv=None, km=np.inf, mouth_sea=None, n_mouths=0))
            e["rel"].add("same" if ssea[i] == str(r["sea_r2"]) else "other")
            e["n_mouths"] += 1
            if dk[i] < e["km"]:
                e.update(hyriv=int(r["hyriv"]), km=float(dk[i]), mouth_sea=str(r["sea_r2"]))
    both = sorted(s for s, e in per.items() if len(e["rel"]) > 1)
    assert not both, "stations of the same and of another sea label: %s" % both
    for e in per.values():
        e["rel"] = e["rel"].pop()
    same = sorted(s for s, e in per.items() if e["rel"] == "same"); other = sorted(s for s, e in per.items() if e["rel"] == "other")
    assert same == sorted(D["qual"]), "same-sea stations differ from p3_qualifying_stations"
    log("stations within %g km of a set B mouth (379 cached stations): %d distinct, same sea %d, other sea %d %s; per mouth equal to the master "
        "columns gtsm_n_within_25km and gtsm_n_qualifying_within_25km and to p3_qualifying_stations" % (
            RADIUS_KM, len(per), len(same), len(other), [(s, per[s]["sea"], per[s]["hyriv"], round(per[s]["km"], 2)) for s in other]))
    return dict(per=per, same=same, other=other, n_cache=int(len(sid)), c67_file=C.CACHE67)


# ================================================================ land, coastline, strait channels, render test
def draw_land(ax, coast, box, aspect, lw):
    """Sea face, smoothed land polygons of the mask (script 86 zoom_land; fill rasterised, outline as vector lines), limits, aspect."""
    W, E, S, N = box
    ax.set_facecolor(SEA_HEX)
    Lz = B1.zoom_land(coast, box)
    verts, codes, outlines = [], [], []
    for poly in Lz["polys"]:
        for r in poly:
            verts.append(np.vstack([r, r[:1]])); codes.append(np.r_[Path.MOVETO, np.full(len(r) - 1, Path.LINETO), Path.CLOSEPOLY])
            outlines.append(np.vstack([r, r[:1]]))
    fill = PathPatch(Path(np.vstack(verts), np.concatenate(codes).astype(np.uint8)), facecolor=FI.NEUTRALS["land"], edgecolor="none", linewidth=0.0,
                     zorder=MH.Z_LAND, gid=MH.GID_BASEMAP)
    fill.set_rasterized(True)
    ax.add_patch(fill)
    ax.add_collection(LineCollection(outlines, colors=FI.NEUTRALS["coast"], linewidths=lw, zorder=MH.Z_COAST, capstyle="round", joinstyle="round", gid=MH.GID_BASEMAP))
    ax.set_xlim(W, E); ax.set_ylim(S, N); ax.set_aspect(aspect)
    Lz["rings"] = [r for poly in Lz["polys"] for r in poly]
    return Lz


def strait_channel(coast, box, a, b, K=CH_K, win=CH_SMOOTH):
    """Widest water path of the land mask inside box between the sea cells nearest the seeds a and b (the cell of largest clearance
    within 0.02 degree): Dijkstra over the 8-neighbour sea cells with the step cost length x (1 + (K / clearance)^2), clearance being
    the distance to the nearest land cell (scipy distance_transform_edt, mask pixels); the path is smoothed by a moving average of win
    cells (end points kept) and simplified (Douglas-Peucker CH_DP_DEG)."""
    from scipy import ndimage
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra
    W, E, S, N = box
    glon, glat = coast["glon"], coast["glat"]
    iy = np.flatnonzero((glat >= S) & (glat <= N)); ix = np.flatnonzero((glon >= W) & (glon <= E))
    lo, la = glon[ix].astype(float), glat[iy].astype(float)
    sea = ~coast["land"][np.ix_(iy, ix)].astype(bool)
    dist = ndimage.distance_transform_edt(sea)
    h, w = sea.shape
    ys, xs = np.nonzero(sea)
    idx = np.full(sea.shape, -1, dtype=np.int64); idx[ys, xs] = np.arange(len(ys))
    rr, cc, ww = [], [], []
    for dy, dx in ((0, 1), (1, 0), (1, 1), (1, -1)):
        y1, x1 = ys + dy, xs + dx
        ok = (y1 < h) & (x1 >= 0) & (x1 < w)
        y0_, x0_, y1, x1 = ys[ok], xs[ok], y1[ok], x1[ok]
        ok = sea[y1, x1]
        y0_, x0_, y1, x1 = y0_[ok], x0_[ok], y1[ok], x1[ok]
        dm = 0.5 * (dist[y0_, x0_] + dist[y1, x1])
        rr.append(idx[y0_, x0_]); cc.append(idx[y1, x1]); ww.append(np.hypot(dy, dx) * (1.0 + (K / dm) ** 2))
    n = len(ys)
    G = coo_matrix((np.concatenate(ww), (np.concatenate(rr), np.concatenate(cc))), shape=(n, n)).tocsr()

    def seed(p, r_deg=0.02):
        c = np.flatnonzero((np.abs(lo[xs] - p[0]) <= r_deg) & (np.abs(la[ys] - p[1]) <= r_deg))
        assert len(c), "no sea cell within %.2f degree of %s" % (r_deg, p)
        return int(c[np.argmax(dist[ys[c], xs[c]])])
    ia, ib = seed(a), seed(b)
    Dd, pred = dijkstra(G, directed=False, indices=ia, return_predecessors=True)
    assert np.isfinite(Dd[ib]), "no water path between %s and %s" % (a, b)
    path = [ib]
    while path[-1] != ia:
        path.append(int(pred[path[-1]]))
    path = np.array(path[::-1])
    px_, py_ = xs[path], ys[path]
    x, y, dpath = lo[px_], la[py_], dist[py_, px_]
    h2 = win // 2; k = np.ones(win) / win
    xs_ = np.convolve(np.r_[np.full(h2, x[0]), x, np.full(h2, x[-1])], k, mode="valid")
    ys_ = np.convolve(np.r_[np.full(h2, y[0]), y, np.full(h2, y[-1])], k, mode="valid")
    xs_[0], ys_[0], xs_[-1], ys_[-1] = x[0], y[0], x[-1], y[-1]
    xy = MH.simplify_dp(np.column_stack([xs_, ys_]), CH_DP_DEG)
    px = float(glon[1] - glon[0])
    return dict(lon=xy[:, 0], lat=xy[:, 1], n_cells=int(len(path)), n_vertices=int(len(xy)), clearance_min_px=float(dpath.min()),
                clearance_median_px=float(np.median(dpath)), start=(float(x[0]), float(y[0])), end=(float(x[-1]), float(y[-1])), mask_px_deg=px)


def draw_channels(ax, coast, names, lw, where, log):
    out = {}
    for nm in names:
        sp = CHANNELS[nm]
        ch = strait_channel(coast, sp["box"], sp["a"], sp["b"])
        ax.add_line(Line2D(ch["lon"], ch["lat"], color=SEA_HEX, linewidth=lw, solid_capstyle="round", solid_joinstyle="round", zorder=Z_CHANNEL, gid=MH.GID_BASEMAP))
        ch["lw"] = lw
        out[nm] = ch
        log("%s: %s channel stroke (%s, %.1f pt) from %.3f E %.3f N to %.3f E %.3f N, %d mask cells, %d vertices; clearance along the path: "
            "smallest %.2f, median %.2f mask pixels" % (where, nm, SEA_HEX, lw, ch["start"][0], ch["start"][1], ch["end"][0], ch["end"][1], ch["n_cells"],
                                                         ch["n_vertices"], ch["clearance_min_px"], ch["clearance_median_px"]))
    return out


def render_sea_links(fig, ax, coast, seeds, links, where, log, tol=RENDER_TOL):
    """Straits open on the rendered image: every artist of ax that is not a basemap line, patch or collection is hidden (data, texts,
    letters), the figure is rendered, and the sea-coloured pixels of the axes (every channel within tol levels of the sea colour)
    are labelled in 4-neighbour components; a strait is open when its two seeds lie in the same component."""
    from scipy import ndimage
    from matplotlib.colors import to_rgb
    for nm, (lon, lat) in seeds.items():
        assert MH.mask_fraction(coast, lon - 0.02, lat - 0.02, lon + 0.02, lat + 0.02, "sea") >= 0.999, "render seed %s not in open sea" % nm
    hide = [a for a in ax.get_children() if not isinstance(a, (Spine, Axis)) and a is not ax.patch
            and (a.get_gid() != MH.GID_BASEMAP or isinstance(a, Text))]
    vis = {id(a): a.get_visible() for a in hide}
    try:
        for a in hide:
            a.set_visible(False)
        img = MH._render(fig)
    finally:
        for a in hide:
            a.set_visible(vis[id(a)])
    fig.canvas.draw()
    e = ax.get_window_extent(); H = img.shape[0]
    r0, r1 = int(np.ceil(H - e.y1)) + 3, int(np.floor(H - e.y0)) - 3
    c0, c1 = int(np.ceil(e.x0)) + 3, int(np.floor(e.x1)) - 3
    sub = img[r0:r1, c0:c1].astype(np.int64)
    sea_rgb = np.round(np.asarray(to_rgb(SEA_HEX)) * 255).astype(np.int64)
    sea = np.all(np.abs(sub - sea_rgb) <= tol, axis=-1)
    lab, ncomp = ndimage.label(sea)
    ids = {}
    for nm, (lon, lat) in seeds.items():
        x, y = ax.transData.transform((lon, lat))
        ids[nm] = int(lab[int(H - y) - r0, int(x) - c0])
    res = {st: bool(ids[s1] > 0 and ids[s1] == ids[s2]) for st, s1, s2 in links}
    out = dict(open=res, ok=bool(all(res.values())), components=int(ncomp), seed_components=ids, tol=tol, px=(int(c1 - c0), int(r1 - r0)))
    log("%s render test of the straits (sea pixels within %d levels of %s, 4-neighbour components): %s" % (where, tol, SEA_HEX, out))
    return out


def coast_display_points(ax, rings, step_px=1.0, margin_px=30.0):
    """Coastline of the smoothed land (closed rings in degrees) as display points at most step_px apart, inside the axes plus margin."""
    ax.apply_aspect()
    e = ax.get_window_extent()
    out = []
    for r in rings:
        P = ax.transData.transform(np.vstack([r, r[:1]]))
        d = P[1:] - P[:-1]; L = np.hypot(d[:, 0], d[:, 1])
        n = np.maximum(1, np.ceil(L / step_px).astype(int))
        rep = np.repeat(np.arange(len(L)), n)
        t = np.concatenate([np.arange(k) / k for k in n])
        out.append(P[:-1][rep] + t[:, None] * d[rep])
    Q = np.vstack(out)
    keep = (Q[:, 0] >= e.x0 - margin_px) & (Q[:, 0] <= e.x1 + margin_px) & (Q[:, 1] >= e.y0 - margin_px) & (Q[:, 1] <= e.y1 + margin_px)
    return Q[keep]


def _n_in_box(Q, box, pad):
    if Q is None or len(Q) == 0:
        return 0
    return int(np.sum((Q[:, 0] >= box[0] - pad) & (Q[:, 0] <= box[2] + pad) & (Q[:, 1] >= box[1] - pad) & (Q[:, 1] <= box[3] + pad)))


def coast_hits(fig, items, Q, pad_pt=0.5):
    """Coastline points (display) inside the ink box of every item (text extent with 12 % of the height trimmed top and bottom, grown by
    pad_pt): the render check of v3 (the pixel comparison of script 86 check_items treats the coastline as basemap)."""
    ren = fig.canvas.get_renderer(); pad = pad_pt * fig.dpi / 72.0
    out = {}
    for name, a in items:
        e = a.get_window_extent(ren); dy = 0.12 * e.height
        out[name] = _n_in_box(Q, (e.x0, e.y0 + dy, e.x1, e.y1 - dy), pad)
    return out


# ================================================================ key (outside the map frames) and legend of (d), (e)
def key_handles():
    with plt.rc_context({"lines.scale_dashes": False}):
        mouth = Line2D([], [], marker="o", markersize=np.sqrt(COL_MOUTH["s"]), markerfacecolor="#ffffff", markeredgecolor=INK, markeredgewidth=COL_MOUTH["linewidth"], linestyle="none")
        mouth2 = Line2D([], [], marker="o", markersize=np.sqrt(COL_MOUTH["s"]), markerfacecolor="#ffffff", markeredgecolor=INK, markeredgewidth=COL_MOUTH["linewidth"], linestyle="none")
        ring = Line2D([], [], marker="o", markersize=np.sqrt(COL_RING["s"]), markerfacecolor="none", markeredgecolor=INK, markeredgewidth=COL_RING["linewidth"], linestyle="none")
        p1 = Line2D([], [], color=INK, linewidth=LW_P1, linestyle="-", solid_capstyle="butt", marker="s", markersize=np.sqrt(COL_P1["s"]), markerfacecolor=INK,
                    markeredgecolor="#ffffff", markeredgewidth=COL_P1["linewidth"])
        p2 = Line2D([], [], color=INK, linewidth=LW_P2, linestyle=P2_DASH, dash_capstyle="butt", marker="^", markersize=np.sqrt(COL_P2["s"]), markerfacecolor="#ffffff",
                    markeredgecolor=INK, markeredgewidth=COL_P2["linewidth"])
        prev = Line2D([], [], color=REF, linewidth=LW_PREV, linestyle=PREV_DASH, dash_capstyle="round", marker="x", markersize=np.sqrt(COL_PREV["s"]), markeredgecolor=INK,
                      markeredgewidth=COL_PREV["linewidth"])
        qs = Line2D([], [], marker="D", markersize=np.sqrt(COL_QS["s"]), markerfacecolor=GREY_Q, markeredgecolor="none", linestyle="none")
        qo = Line2D([], [], marker="D", markersize=np.sqrt(COL_QO["s"]), markerfacecolor="#ffffff", markeredgecolor=REF, markeredgewidth=COL_QO["linewidth"], linestyle="none")
        box = Patch(facecolor="none", edgecolor=LOC_COLOUR, linewidth=LOC_LW)
    return [mouth, (mouth2, ring), p1, p2, prev, qs, qo, box], list(KEY_LABELS)


def build_key(fig, anchor):
    h, lab = key_handles()
    with plt.rc_context({"lines.scale_dashes": False}):
        leg = fig.legend(h, lab, loc="upper left", bbox_to_anchor=anchor, bbox_transform=fig.transFigure, fontsize=FI.FS_LEGEND, frameon=True, fancybox=False,
                         borderpad=0.6, borderaxespad=0.0, handlelength=2.6, handletextpad=0.6, labelspacing=0.62, numpoints=1,
                         handler_map={tuple: HandlerTuple(ndivide=1, pad=0.0)})
    fr = leg.get_frame(); fr.set_edgecolor("#333333"); fr.set_linewidth(0.6); fr.set_alpha(1.0)
    leg.set_gid(MH.GID_LEGEND); leg.set_zorder(MH.Z_KEY)
    return leg


class BandHandler(HandlerBase):
    """Legend sample of a min to max band: fill with an upper and a lower edge line in the band's line style (drawn as in the axes)."""
    def __init__(self, ls):
        super().__init__()
        self.ls = ls

    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height, fontsize, trans):
        y0, y1 = -ydescent + 0.36 * height, -ydescent + 0.64 * height          # about 1.4 pt, close to the drawn 2001 bands
        r = Rectangle((-xdescent, y0), width, y1 - y0, facecolor=BAND, edgecolor="none", linewidth=0.0, transform=trans)
        out = [r]
        with plt.rc_context({"lines.scale_dashes": False}):
            for y in (y0, y1):
                out.append(Line2D([-xdescent, -xdescent + width], [y, y], color=REF, linewidth=BAND_EDGE_LW, linestyle=self.ls, transform=trans))
        return out


def build_de_legend(fig, anchor):
    """One legend for panels (d) and (e), two columns, below both panels (loc lower center at anchor, figure fraction)."""
    hp99, hthr = Patch(facecolor=BAND), Patch(facecolor=BAND, edgecolor=REF)
    handles = [Line2D([], [], color=BS, linewidth=LINE_LW),
               Line2D([], [], marker="o", markersize=np.sqrt(FLAG_S), markerfacecolor="#ffffff", markeredgecolor=INK, markeredgewidth=FLAG_LW, linestyle="none"),
               hp99, hthr]
    with plt.rc_context({"lines.scale_dashes": False}):
        leg = fig.legend(handles, list(DE_LABELS), loc="lower center", bbox_to_anchor=anchor, bbox_transform=fig.transFigure, ncol=2, fontsize=FI.FS_LEGEND,
                         handlelength=2.4, borderaxespad=0.0, borderpad=0.5, columnspacing=1.6, labelspacing=0.45, fancybox=False, numpoints=1,
                         handler_map={hp99: BandHandler(P99_DASH), hthr: BandHandler(THR_DOT)})
    leg.get_frame().set_linewidth(0.6); leg.get_frame().set_edgecolor("#333333")
    leg.set_gid(MH.GID_LEGEND); leg.set_zorder(MH.Z_KEY)
    return leg


def measure_legend(builder):
    """Width and height (cm) of a figure legend at the IJC key size, measured on a scratch figure."""
    tmp = FI.new_figure("full", 10.0)
    leg = builder(tmp, (0.5, 0.5))
    tmp.canvas.draw()
    w, h = cm_of(tmp, leg.get_window_extent(tmp.canvas.get_renderer()))
    plt.close(tmp)
    return w, h


# ================================================================ label placement (display pixels)
def _boxes_overlap(a, b, pad=0.0):
    return not (a[2] + pad <= b[0] or b[2] + pad <= a[0] or a[3] + pad <= b[1] or b[3] + pad <= a[1])


def _clear_of_points(box, P, R_px):
    x0, y0, x1, y1 = box
    if len(P) == 0:
        return True
    ddx = np.clip(np.maximum(x0 - P[:, 0], P[:, 0] - x1), 0, None); ddy = np.clip(np.maximum(y0 - P[:, 1], P[:, 1] - y1), 0, None)
    return bool(np.all(np.hypot(ddx, ddy) >= R_px))


ANGLE_STEPS = np.radians([0, 15, -15, 30, -30, 45, -45, 60, -60, 75, -75, 90, -90, 105, -105, 120, -120, 135, -135, 150, -150, 165, -165, 180])


def _box_dist(box, pts):
    """Distance (display pixels) from a box to each point (0 inside)."""
    ddx = np.clip(np.maximum(box[0] - pts[:, 0], pts[:, 0] - box[2]), 0, None); ddy = np.clip(np.maximum(box[1] - pts[:, 1], pts[:, 1] - box[3]), 0, None)
    return np.hypot(ddx, ddy)


def _seg_point_dist(pts, a, b):
    """Distance of every point of pts (n x 2) to the segment a to b (display pixels)."""
    a = np.asarray(a, float); b = np.asarray(b, float); d = b - a; L2 = float(d @ d)
    if L2 == 0:
        return np.hypot(*(pts - a).T)
    tt = np.clip(((pts - a) @ d) / L2, 0.0, 1.0)
    return np.hypot(*(pts - (a + tt[:, None] * d)).T)


def ownership_ok(box, c, r_own_px, own, P, R_px, owner, is_mark, margin_px, line_px):
    """A distance label belongs to its own mark at display point c: (1) the box is nearer to its own mark than to any other station mark
    or diamond (edge distances, marker radii subtracted; mouths carry no distance label and are not counted) by at least margin_px; (2) no connector of another station passes within line_px of the
    sight line from the mark to the nearest point of the box. Returns (ok, own edge distance, nearest other edge distance)."""
    d_own = float(_box_dist(box, c[None, :])[0]) - r_own_px
    other = is_mark & (owner != own) & np.array([not str(o).startswith("mouth:") for o in owner])      # mouths carry no distance label
    d_oth = float(np.min(_box_dist(box, P[other]) - R_px[other])) if other.any() else np.inf
    if d_own + margin_px > d_oth:
        return False, d_own, d_oth
    q = np.array([np.clip(c[0], box[0], box[2]), np.clip(c[1], box[1], box[3])])
    conn = (~is_mark) & (owner != own)
    if conn.any() and np.any(_seg_point_dist(P[conn], c, q) < line_px):
        return False, d_own, d_oth
    return True, d_own, d_oth


def place_label_at_point(fig, ax, x, y, r_pt, text, away_from, P, R, blocks, Q, own=None, owner=None, is_mark=None, gaps_pt=(1.5, 2.5, 4.0, 6.0, 9.0, 13.0),
                         clear_pt=2.0, edge_pt=2.0, coast_pt=LABEL_COAST_PT, own_margin_pt=2.0, fs=None, colour=None, weight="normal"):
    """Text beside the mark at (x, y) (radius r_pt): candidate directions start away from the point away_from (the mouth) and turn in
    15 degree steps; the text box keeps gap_pt from the mark, clear_pt from every data mark (P in display pixels with radii R in pt),
    coast_pt from every coastline point (Q, display pixels), 1 pt from every box in blocks and edge_pt inside the frame; with own
    (item id) the box must also pass ownership_ok (nearer its own mark than any other mark by own_margin_pt, no other connector across
    the sight line). A first pass applies every test; only when it finds nothing does a second pass drop the ownership test (flagged
    in the result). Appends the box to blocks. Returns dict or raises."""
    ren = fig.canvas.get_renderer(); ax.apply_aspect()
    px = fig.dpi / 72.0
    t = ax.text(x, y, text, ha="center", va="center", fontsize=fs or FI.FS_LEGEND, color=colour or LABEL_COLOUR, fontweight=weight, zorder=Z_LABEL,
                gid=MH.GID_BASEMAP)
    e = t.get_window_extent(ren); hw, hh = 0.5 * e.width, 0.5 * e.height
    cx, cy = ax.transData.transform((x, y))
    if away_from is not None:
        ax_, ay_ = ax.transData.transform(away_from); base = float(np.arctan2(cy - ay_, cx - ax_))
    else:
        base = 0.5 * np.pi
    frame = ax.get_window_extent(ren)
    Rpx = (np.asarray(R) + clear_pt) * px
    passes = (True, False) if own is not None else (False,)
    for strict in passes:
        for g in gaps_pt:
            for da in ANGLE_STEPS:
                a = base + da; ux, uy = np.cos(a), np.sin(a)
                s = hw * abs(ux) + hh * abs(uy)
                d = (r_pt + g) * px + s
                bx, by = cx + ux * d, cy + uy * d
                box = (bx - hw, by - hh, bx + hw, by + hh)
                if box[0] < frame.x0 + edge_pt * px or box[2] > frame.x1 - edge_pt * px or box[1] < frame.y0 + edge_pt * px or box[3] > frame.y1 - edge_pt * px:
                    continue
                if not _clear_of_points(box, P, Rpx):
                    continue
                if _n_in_box(Q, box, coast_pt * px):
                    continue
                if any(_boxes_overlap(box, b, pad=1.0 * px) for b in blocks):
                    continue
                own_rec = None
                if own is not None:
                    ok, d_own, d_oth = ownership_ok(box, np.array([cx, cy]), r_pt * px, own, P, np.asarray(R) * px, owner, is_mark, own_margin_pt * px,
                                                    (0.5 * LW_P1 + 0.5) * px)
                    own_rec = dict(ok=bool(ok), own_edge_pt=round(d_own / px, 2), other_edge_pt=round(d_oth / px, 2) if np.isfinite(d_oth) else None)
                    if strict and not ok:
                        continue
                t.set_position(tuple(ax.transData.inverted().transform((bx, by))))
                blocks.append(box)
                lx, ly = ax.transData.inverted().transform((bx, by))
                return dict(artist=t, text=text, lon=float(lx), lat=float(ly), gap_pt=float(g), angle_deg=round(float(np.degrees(a)) % 360.0, 1), box_px=box,
                            ownership=own_rec, ownership_relaxed=bool(own is not None and not strict))
    t.remove()
    raise AssertionError("no free position for the label %r at %.3f° E, %.3f° N" % (text, x, y))


def place_label_at_rect(fig, ax, rect, text, P, R, blocks, Q, gaps_pt=(2.0, 3.5, 5.0), clear_pt=1.0, edge_pt=2.0, coast_pt=LABEL_COAST_PT, fs=None, weight="bold"):
    """Locator letter beside a rectangle (W, E, S, N in degrees): left, right, above or below the rectangle at three alignments each,
    first free position in that order; same clearance tests as place_label_at_point (data marks, coastline, blocks, frame)."""
    ren = fig.canvas.get_renderer(); ax.apply_aspect()
    px = fig.dpi / 72.0
    W, E, S, N = rect
    t = ax.text(W, N, text, ha="center", va="center", fontsize=fs or FI.FS_BASE, color=LABEL_COLOUR, fontweight=weight, zorder=Z_LABEL, gid=MH.GID_BASEMAP)
    e = t.get_window_extent(ren); hw, hh = 0.5 * e.width, 0.5 * e.height
    (rx0, ry0), (rx1, ry1) = ax.transData.transform([[W, S], [E, N]])
    frame = ax.get_window_extent(ren)
    Rpx = (np.asarray(R) + clear_pt) * px
    for g_pt in gaps_pt:
        g = g_pt * px
        cands = [("left", rx0 - g - hw, 0.5 * (ry0 + ry1)), ("left top", rx0 - g - hw, ry1 - hh), ("left bottom", rx0 - g - hw, ry0 + hh),
                 ("right", rx1 + g + hw, 0.5 * (ry0 + ry1)), ("right top", rx1 + g + hw, ry1 - hh), ("right bottom", rx1 + g + hw, ry0 + hh),
                 ("above left", rx0 + hw, ry1 + g + hh), ("above right", rx1 - hw, ry1 + g + hh), ("below left", rx0 + hw, ry0 - g - hh),
                 ("below right", rx1 - hw, ry0 - g - hh)]
        for side, bx, by in cands:
            box = (bx - hw, by - hh, bx + hw, by + hh)
            if box[0] < frame.x0 + edge_pt * px or box[2] > frame.x1 - edge_pt * px or box[1] < frame.y0 + edge_pt * px or box[3] > frame.y1 - edge_pt * px:
                continue
            if not _clear_of_points(box, P, Rpx):
                continue
            if _n_in_box(Q, box, coast_pt * px):
                continue
            if any(_boxes_overlap(box, b, pad=1.0 * px) for b in blocks):
                continue
            t.set_position(tuple(ax.transData.inverted().transform((bx, by))))
            blocks.append(box)
            lx, ly = ax.transData.inverted().transform((bx, by))
            return dict(artist=t, text=text, side=side, lon=float(lx), lat=float(ly), gap_pt=g_pt, box_px=box)
    t.remove()
    raise AssertionError("no free position for the locator label %s" % text)


def place_zoom_label(fig, ax, coast, spec, P, R, blocks, Q, win, log, clear_pt=1.5, edge_pt=2.0, sea_min=0.995, step=0.005, block_pad_pt=3.0,
                     coast_pt=LABEL_COAST_PT + 0.5):
    """Sea name at 7.0 pt: the first text form whose box covers sea pixels of the mask (fraction at least sea_min), stays edge_pt inside
    the frame, keeps clear_pt from every data mark, coast_pt from every coastline point and block_pad_pt from every box in blocks;
    candidates sorted by display distance from the preferred point."""
    W, E, S, N = win["box"]
    ren = fig.canvas.get_renderer(); ax.apply_aspect()
    px_pt = fig.dpi / 72.0
    Rpx = (np.asarray(R) + clear_pt) * px_pt
    for text in spec["variants"]:
        t = ax.text(spec["prefer"][0], spec["prefer"][1], text, ha="center", va="center", fontsize=FI.FS_LEGEND, color=FI.NEUTRALS["sea_text"],
                    zorder=MH.Z_SEALABEL, gid=MH.GID_BASEMAP, linespacing=1.0)
        e = t.get_window_extent(ren); hw_px, hh_px = 0.5 * e.width, 0.5 * e.height
        rx0, ry0, rx1, ry1 = spec["region"]
        cx = np.arange(max(rx0, W), min(rx1, E) + 1e-9, step); cy = np.arange(max(ry0, S), min(ry1, N) + 1e-9, step)
        cands = np.array([(a, c) for a in cx for c in cy] + [tuple(spec["prefer"])])
        Dp = ax.transData.transform(cands); pp = ax.transData.transform([spec["prefer"]])[0]
        order = np.argsort(np.hypot(Dp[:, 0] - pp[0], Dp[:, 1] - pp[1]))
        frame = ax.get_window_extent(ren)
        for j in order:
            dx_, dy_ = Dp[j]
            box = (dx_ - hw_px, dy_ - hh_px, dx_ + hw_px, dy_ + hh_px)
            if box[0] < frame.x0 + edge_pt * px_pt or box[2] > frame.x1 - edge_pt * px_pt or box[1] < frame.y0 + edge_pt * px_pt or box[3] > frame.y1 - edge_pt * px_pt:
                continue
            if not _clear_of_points(box, P, Rpx):
                continue
            if any(_boxes_overlap(box, b, pad=block_pad_pt * px_pt) for b in blocks):
                continue
            if _n_in_box(Q, box, coast_pt * px_pt):
                continue
            (lo_x, lo_y), (hi_x, hi_y) = ax.transData.inverted().transform([[box[0], box[1]], [box[2], box[3]]])
            sf = MH.mask_fraction(coast, lo_x, lo_y, hi_x, hi_y, "sea")
            if not np.isfinite(sf) or sf < sea_min:
                continue
            t.set_position(tuple(cands[j]))
            blocks.append(box)
            out = dict(placed=True, text=text.replace("\n", " "), lon=float(cands[j][0]), lat=float(cands[j][1]), on_land=False, sea_fraction=float(sf),
                       box=(float(lo_x), float(lo_y), float(hi_x), float(hi_y)), moved=bool(j != len(cands) - 1), artist=t)
            log("%s, sea label %s: %s at %.3f E %.3f N (sea fraction %.3f)" % (win["key"], spec["name"], out["text"], out["lon"], out["lat"], sf))
            return out
        t.remove()
    log("%s, sea label %s: not placed" % (win["key"], spec["name"]))
    return dict(placed=False, text=None, on_land=False)


# ================================================================ zoom windows
def draw_zoom_basemap(ax, coast, win, log):
    """Smoothed land (draw_land), strait channel strokes, ticks at 7.5 pt with one decimal, boxed axes and title; Bosphorus asserted
    open on the smoothed land when the window holds the Bosphorus box (script 86 strait_open)."""
    W, E, S, N = win["box"]
    Lz = draw_land(ax, coast, win["box"], win["aspect"], ZOOM_COAST_LW)
    ch = draw_channels(ax, coast, win["channels"], CH_LW_ZOOM, "zoom %s" % win["key"], log)
    ax.xaxis.set_major_formatter(deg_formatter_fixed("x")); ax.yaxis.set_major_formatter(deg_formatter_fixed("y"))
    ax.set_xticks(list(win["xticks"])); ax.set_yticks(list(win["yticks"]))
    ax.tick_params(labelsize=FI.FS_BASE, length=2.5, pad=1.5)
    FI.box_panel(ax)
    ax.set_title(win["title"], loc="left", fontsize=FI.FS_BASE, pad=2.5)
    res = dict(mask_px=Lz["mask_px"], rings=Lz["n_rings"], vertices=Lz["n_vertices"], raw_contour_vertices=Lz["n_raw_vertices"], islets_dropped=Lz["n_islets_dropped"],
               holes_dropped=Lz["n_holes_dropped"], max_shift_px=Lz["max_shift_px"], ring_list=Lz["rings"], channels=ch)
    bw, be, bs, bn = BOSPHORUS_BOX
    if W <= bw and E >= be and S <= bs and N >= bn:
        step = float(coast["glon"][1] - coast["glon"][0])
        ok, wmin = B1.strait_open(Lz["polys"], BOSPHORUS_BOX, step=step)
        res["bosphorus_open_smoothed"] = ok; res["bosphorus_narrowest_row_px"] = wmin
        assert ok, "Bosphorus closed on the smoothed zoom land"
    log("zoom %s land: mask %s px, %d rings with %s vertices (raw contour %s), islets dropped %d, holes dropped %d, largest shift of the smoothed outline %.2f mask px%s" % (
        win["key"], Lz["mask_px"], Lz["n_rings"], FI.fmt_thousands(Lz["n_vertices"]), FI.fmt_thousands(Lz["n_raw_vertices"]), Lz["n_islets_dropped"], Lz["n_holes_dropped"],
        Lz["max_shift_px"], ("; Bosphorus open on the smoothed land (narrowest sea row %.2f mask px at 1/%d px sampling)" % (res["bosphorus_narrowest_row_px"], STRAIT_SUPERSAMPLE))
        if "bosphorus_open_smoothed" in res else ""))
    return res


def zoom_content(D, g, W25, win):
    """Mouths of set B inside the window with their P1 and P2 stations, the nearest stations before re-pairing inside the window, and
    the stations within 25 km of a set B mouth inside the window (same sea and other sea; drawn_as says which mark shows each)."""
    W, E, S, N = win["box"]
    inside = lambda x, y: (W <= x <= E) and (S <= y <= N)
    b = D["setb"]
    Z = dict(mouths=[], p1=[], p2=[], prev=[], within=[], qs=[], qo=[])
    prev = {p["hyriv"]: p for p in g["prev"]}
    for i in range(len(g["mx"])):
        if not inside(g["mx"][i], g["my"][i]):
            continue
        r = b.iloc[i]; h = int(r["hyriv"])
        Z["mouths"].append(dict(hyriv=h, x=float(g["mx"][i]), y=float(g["my"][i]), sea=str(r["sea_r2"]), repaired=h in prev))
        for key, sx, sy, km, st, sc in (("p1", "p1x", "p1y", "km1", "p1_station", "p1_sea_r2"), ("p2", "p2x", "p2y", "km2", "p2_station", "p2_sea_r2")):
            assert inside(g[sx][i], g[sy][i]), "%s station of %d outside the window %s" % (key, h, win["key"])
            sea = str(r[sc]); assert sea == C.sea_r2(g[sy][i], g[sx][i]) == str(r["sea_r2"]), (h, key, sea)
            Z[key].append(dict(hyriv=h, station=int(r[st]), x=float(g[sx][i]), y=float(g[sy][i]), km=float(g[km][i]), mx=float(g["mx"][i]), my=float(g["my"][i]), sea=sea))
        if h in prev:
            p = prev[h]
            assert inside(p["x"], p["y"]), "previous station of %d outside the window" % h
            Z["prev"].append(dict(hyriv=h, station=p["station"], x=float(p["x"]), y=float(p["y"]), km=float(p["km"]), mx=float(p["mx"]), my=float(p["my"]),
                                  sea=C.sea_r2(p["y"], p["x"])))
    marks = {}
    for key, name in (("p1", "P1 square"), ("p2", "P2 triangle"), ("prev", "cross")):
        for p in Z[key]:
            marks.setdefault(p["station"], name)
    for s, e in sorted(W25["per"].items()):
        if not inside(e["lon"], e["lat"]):
            continue
        drawn = marks.get(s, "grey diamond" if e["rel"] == "same" else "open diamond")
        rec = dict(e, drawn_as=drawn, x=e["lon"], y=e["lat"])
        Z["within"].append(rec)
        if s not in marks:
            Z["qs" if e["rel"] == "same" else "qo"].append(rec)
    return Z


def draw_zoom_layers(ax, Z):
    segs = lambda key: [[(p["mx"], p["my"]), (p["x"], p["y"])] for p in Z[key]]
    with plt.rc_context({"lines.scale_dashes": False}):
        ax.add_collection(LineCollection(segs("p1"), colors=INK, linewidths=LW_P1, zorder=Z_CONN, capstyle="butt"))
        ax.add_collection(LineCollection(segs("p2"), colors=INK, linewidths=LW_P2, linestyles=[P2_DASH], zorder=Z_CONN, capstyle="butt"))
        if Z["prev"]:
            ax.add_collection(LineCollection(segs("prev"), colors=REF, linewidths=LW_PREV, linestyles=[PREV_DASH], zorder=Z_PREVLINE, capstyle="round"))
    xy = lambda key: ([p["x"] for p in Z[key]], [p["y"] for p in Z[key]])
    if Z["qs"]:
        ax.scatter(*xy("qs"), zorder=Z_Q, **COL_QS)
    if Z["qo"]:
        ax.scatter(*xy("qo"), zorder=Z_Q, **COL_QO)
    ax.scatter(*xy("p2"), zorder=Z_P2, **COL_P2)
    ax.scatter(*xy("p1"), zorder=Z_P1, **COL_P1)
    if Z["prev"]:
        ax.scatter(*xy("prev"), zorder=Z_PREV, **COL_PREV)
    ax.scatter(*xy("mouths"), zorder=Z_MOUTH, **COL_MOUTH)
    rp = [m for m in Z["mouths"] if m["repaired"]]
    if rp:
        ax.scatter([m["x"] for m in rp], [m["y"] for m in rp], zorder=Z_RING, **COL_RING)


def add_leader(fig, ax, x, y, r_pt, res):
    """Leader line (LEADER_LW, REF) from the edge of the station mark (r_pt plus LEADER_END_PT) to LEADER_END_PT short of the nearest
    point of the label box; stored in res['leader'] as (lon, lat) end points."""
    px = fig.dpi / 72.0
    c = ax.transData.transform((x, y)); box = res["box_px"]
    q = np.array([np.clip(c[0], box[0], box[2]), np.clip(c[1], box[1], box[3])])
    v = q - c; L = float(np.hypot(*v)); u = v / L
    a = c + u * (r_pt + LEADER_END_PT) * px; b = q - u * LEADER_END_PT * px
    (alon, alat), (blon, blat) = ax.transData.inverted().transform([a, b])
    ax.add_line(Line2D([alon, blon], [alat, blat], color=REF, linewidth=LEADER_LW, solid_capstyle="butt", zorder=Z_LABEL, gid=MH.GID_BASEMAP))
    res["leader"] = dict(start=(float(alon), float(alat)), end=(float(blon), float(blat)), length_pt=round(float(np.hypot(*(b - a))) / px, 2))
    return res


def item_id(key, station, hyriv):
    return "%s:%d:%d" % (key, station, hyriv)


def zoom_avoid(ax, Z, step_deg=0.002):
    """(display pixels n x 2, radius in pt, owner, is_mark) of every data mark of a zoom window, the connectors sampled every step_deg;
    owner names the station item (key:station:hyriv) of a station mark or connector, the mouth or the diamond otherwise."""
    pts, rad, own, mark = [], [], [], []

    def add(xs, ys, r, o, is_mark):
        if len(xs):
            pts.append(np.column_stack([xs, ys])); rad.append(np.full(len(xs), r)); own.extend([o] * len(xs)); mark.append(np.full(len(xs), is_mark))
    for m in Z["mouths"]:
        add([m["x"]], [m["y"]], 0.5 * np.sqrt(COL_RING["s"] if m["repaired"] else COL_MOUTH["s"]) + 0.5, "mouth:%d" % m["hyriv"], True)
    for key, col in (("p1", COL_P1), ("p2", COL_P2)):
        for p in Z[key]:
            add([p["x"]], [p["y"]], 0.5 * np.sqrt(col["s"]) * 1.25, item_id(key, p["station"], p["hyriv"]), True)
    for p in Z["prev"]:
        add([p["x"]], [p["y"]], 0.5 * np.sqrt(COL_PREV["s"]) + 0.3, item_id("prev", p["station"], p["hyriv"]), True)
    for q in Z["qs"] + Z["qo"]:
        add([q["x"]], [q["y"]], 0.5 * np.sqrt(COL_QS["s"]) * 1.3 + 0.25, "diamond:%d" % q["station"], True)
    for key in ("p1", "p2", "prev"):
        for p in Z[key]:
            n = max(2, int(np.ceil(np.hypot(p["x"] - p["mx"], p["y"] - p["my"]) / step_deg)) + 1)
            add(np.linspace(p["mx"], p["x"], n), np.linspace(p["my"], p["y"], n), 0.5 * LW_P1 + 0.3, item_id(key, p["station"], p["hyriv"]), False)
    P = np.vstack(pts); R = np.concatenate(rad)
    return ax.transData.transform(P), R, np.array(own, dtype=object), np.concatenate(mark)


def scale_bar(fig, ax, win, km=SCALE_KM, y_cm=0.20, gap_cm=0.08):
    """km scale bar above the right end of the zoom frame (outside the map), length from the km per degree of longitude at the window's
    middle latitude (p2_config.EARTH_DIAMETER_KM); returns dict(km, fraction, text artist)."""
    W, E, S, N = win["box"]; latm = 0.5 * (S + N)
    km_per_deg = np.pi * C.EARTH_DIAMETER_KM / 360.0 * np.cos(np.radians(latm))
    frac = km / ((E - W) * km_per_deg)
    pos = ax.get_position(); w_in, h_in = fig.get_size_inches()
    w_cm, h_cm = pos.width * w_in * 2.54, pos.height * h_in * 2.54
    y = 1.0 + y_cm / h_cm; x1 = 1.0; x0 = 1.0 - frac; th = 0.055 / h_cm
    kw = dict(transform=ax.transAxes, clip_on=False, color=INK, gid=MH.GID_BASEMAP, zorder=Z_LABEL)
    ax.add_line(Line2D([x0, x1], [y, y], linewidth=0.8, solid_capstyle="butt", **kw))
    for xx in (x0, x1):
        ax.add_line(Line2D([xx, xx], [y - th, y + th], linewidth=0.6, solid_capstyle="butt", **kw))
    t = ax.text(x0 - gap_cm / w_cm, y, "%g km" % km, transform=ax.transAxes, ha="right", va="center", fontsize=FI.FS_LEGEND, clip_on=False, gid=MH.GID_BASEMAP,
                color=INK, zorder=Z_LABEL)
    return dict(km=km, fraction=float(frac), km_per_degree_lon=float(km_per_deg), lat=float(latm), length_cm=round(frac * w_cm, 3), artist=t)


# ================================================================ panels (d), (e)
def swarm_offsets(y_pt, diam_pt, gap_pt=FLAG_GAP_PT, step_pt=FLAG_STEP_PT, max_pt=40.0):
    """Horizontal offsets (pt) of circles of diameter diam_pt at heights y_pt (pt) so that no two circles come closer than diam_pt +
    gap_pt: circles placed from the smallest value up, each at the smallest offset that is free, trying the side opposite the last
    offset first."""
    y_pt = np.asarray(y_pt, float); out = np.zeros(len(y_pt)); placed = []; side = 1.0
    need = diam_pt + gap_pt
    for i in np.argsort(y_pt, kind="stable"):
        got = None
        for k in range(0, int(max_pt / step_pt) + 1):
            for c in ([0.0] if k == 0 else [side * k * step_pt, -side * k * step_pt]):
                if all(np.hypot(c - px, y_pt[i] - py) >= need - 1e-9 for px, py in placed):
                    got = c
                    break
            if got is not None:
                break
        assert got is not None, "no swarm position within %g pt" % max_pt
        out[i] = got; placed.append((got, y_pt[i]))
        if got != 0.0:
            side = -np.sign(got)
    return out


def draw_screen(fig, axes, D, log):
    """One boxed axes per detected date: surge daily maximum windows, flagged values (swarm about day 0), p99 and threshold bands, the
    number of flagged stations beside the letter and the annotation of the largest value. Returns dict(ylim, annotations, bands,
    letters, counts, swarm, texts)."""
    dates = D["det_dates"]; wins = D["windows"]
    allv = np.concatenate([np.concatenate([r["series"] for r in wins[dt]["records"]]) for dt in dates])
    ymin = min(YMIN_FLOOR, float(np.floor(np.nanmin(allv) * 10) / 10) - 0.05); ymax = YMAX
    assert float(np.nanmax(allv)) < ymax, float(np.nanmax(allv))
    ann, bands, letters, counts, swarm, texts = {}, {}, [], {}, {}, {}
    diam = np.sqrt(FLAG_S) + FLAG_LW
    for j, (ax, dt) in enumerate(zip(axes, dates)):
        w = wins[dt]; x = w["x"]; xl = (-WINDOW_DAYS - 0.6, WINDOW_DAYS + 0.6)
        recs = w["records"]
        p99 = np.array([r["p99"] for r in recs]); thr = np.array([r["threshold"] for r in recs])
        bands[dt] = dict(p99_min=float(p99.min()), p99_max=float(p99.max()), threshold_min=float(thr.min()), threshold_max=float(thr.max()), n=len(p99))
        with plt.rc_context({"lines.scale_dashes": False}):
            for lo, hi, ls in ((p99.min(), p99.max(), P99_DASH), (thr.min(), thr.max(), THR_DOT)):
                ax.fill_between(list(xl), [lo, lo], [hi, hi], facecolor=BAND, edgecolor="none", linewidth=0.0, zorder=2.2)
                for yv in sorted({float(lo), float(hi)}):
                    ax.plot(list(xl), [yv, yv], color=REF, linewidth=BAND_EDGE_LW, linestyle=ls, zorder=2.3)
        for r in recs:
            ax.plot(x, r["series"], color=BS, linewidth=LINE_LW, zorder=3.0, solid_capstyle="round")
        ax.set_xlim(*xl); ax.set_ylim(ymin, ymax)
        pos = ax.get_position()
        pt_per_day = pos.width * fig.get_figwidth() * 72.0 / (xl[1] - xl[0]); pt_per_m = pos.height * fig.get_figheight() * 72.0 / (ymax - ymin)
        vals = np.array([r["value"] for r in recs])
        off_pt = swarm_offsets(vals * pt_per_m, diam)
        off_day = off_pt / pt_per_day
        ax.scatter(off_day, vals, marker="o", s=FLAG_S, facecolor="#ffffff", edgecolor=INK, linewidth=FLAG_LW, zorder=4.0)
        cc = [(np.hypot((off_pt[a] - off_pt[b_]), (vals[a] - vals[b_]) * pt_per_m)) for a in range(len(vals)) for b_ in range(a + 1, len(vals))]
        swarm[dt] = dict(offsets_day=[float(v) for v in off_day], offsets_pt=[float(v) for v in off_pt], stations=[r["station"] for r in recs],
                         max_offset_day=float(np.abs(off_day).max()), max_offset_pt=float(np.abs(off_pt).max()),
                         min_centre_distance_pt=float(min(cc)) if cc else None, diameter_pt=float(diam), pt_per_day=float(pt_per_day), pt_per_m=float(pt_per_m))
        it = int(np.argmax(vals)); top = recs[it]
        txt = "%.2f m, station at\n%s, %s" % (top["value"], fmt_deg(top["lon"], "x"), fmt_deg(top["lat"], "y"))
        xa = max(0.7, off_day[it] + (0.5 * diam + 2.5) / pt_per_day)
        ta = ax.text(xa, top["value"], txt, ha="left", va="center", fontsize=FI.FS_LEGEND, linespacing=1.05, zorder=4.1, gid=MH.GID_LEGEND)
        ann[dt] = dict(station=top["station"], value=top["value"], lon=top["lon"], lat=top["lat"], text=txt.replace("\n", " / "), x_day=float(xa), artist=ta)
        ax.set_xticks([-10, -5, 0, 5, 10]); ax.set_yticks(list(YTICKS))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: "%.1f" % v))
        ax.set_xlabel("Days from %s" % B1.journal_date(dt), fontsize=FI.FS_LABEL)
        ax.tick_params(labelsize=FI.FS_BASE)
        if j == 0:
            ax.set_ylabel("Surge daily maximum (m)", fontsize=FI.FS_LABEL)
        FI.box_panel(ax)
        L = FI.panel_letter(ax, "(d)" if j == 0 else "(e)")
        letters.append(L)
        fig.canvas.draw(); ren = fig.canvas.get_renderer()
        le = L.get_bbox_patch().get_window_extent(ren); ae = ax.get_window_extent(ren)
        xc = (le.x1 + 0.12 / 2.54 * fig.dpi - ae.x0) / ae.width; yc = (0.5 * (le.y0 + le.y1) - ae.y0) / ae.height
        tc = ax.text(xc, yc, "%d flagged stations" % len(recs), transform=ax.transAxes, ha="left", va="center", fontsize=FI.FS_LEGEND, color=LABEL_COLOUR,
                     zorder=4.1, gid=MH.GID_LEGEND)
        counts[dt] = len(recs); texts[dt] = dict(count=tc, annotation=ta)
    log("panels (d), (e): y range %.2f to %.2f m, x labels %s, bands %s, annotations %s, swarm %s" % (
        ymin, ymax, [a.get_xlabel() for a in axes], {k: {kk: round(v, 3) for kk, v in b.items()} for k, b in bands.items()}, {k: v["text"] for k, v in ann.items()},
        {k: dict(max_offset_day=round(v["max_offset_day"], 3), max_offset_pt=round(v["max_offset_pt"], 2), min_centre_distance_pt=round(v["min_centre_distance_pt"], 2)
                 if v["min_centre_distance_pt"] is not None else None) for k, v in swarm.items()}))
    return dict(ylim=(ymin, ymax), annotations=ann, bands=bands, letters=letters, counts=counts, swarm=swarm, texts=texts)


# ================================================================ values table
def values_rows(D, g, W25, loc, zooms, zres, Bp):
    """Long table of every plotted number (see the definitions of the meta file)."""
    b = D["setb"]
    rows = []

    def row(**k):
        base = dict(panel="", element="", quantity="", date="", hyriv=None, station=None, sea_r2="", day_offset=None, lon=np.nan, lat=np.nan,
                    value=np.nan, unit="", label="", colour="", drawn_as="")
        base.update(k)
        rows.append(base)
    # panel (a)
    for q, v in zip(("west", "east", "south", "north"), LOC_BOX):
        row(panel="a", element="locator_box", quantity=q, value=v, unit="degree")
    for m in loc["mouths"]:
        row(panel="a", element="mouth", quantity="position", hyriv=m["hyriv"], sea_r2=m["sea"], lon=m["x"], lat=m["y"], unit="degree", colour="#ffffff",
            drawn_as="white circle, ringed" if m["repaired"] else "white circle")
    for z in zooms:
        for q, v in zip(("west", "east", "south", "north"), z["box"]):
            row(panel="a", element="zoom_window", quantity=q, value=v, unit="degree", label="%s %s" % (z["letter"], z["title"]), colour=LOC_COLOUR)
        L = loc["letters"][z["key"]]
        row(panel="a", element="locator_letter", quantity="position", lon=L["lon"], lat=L["lat"], unit="degree", label=L["text"])
    for v in loc["labels"]:
        if v.get("placed"):
            row(panel="a", element="sea_label", quantity="sea_fraction", lon=v["lon"], lat=v["lat"], value=v["sea_fraction"], unit="fraction", label=v["text"])
    for pan, chans in (("a", loc["channels"]),) + tuple((z["letter"][1], zres[z["key"]]["basemap"]["channels"]) for z in zooms):
        for nm, ch in chans.items():
            for iv, (x, y) in enumerate(zip(ch["lon"], ch["lat"])):
                row(panel=pan, element="strait_channel", quantity="vertex", lon=float(x), lat=float(y), value=iv, unit="index", label=nm, colour=SEA_HEX)
            row(panel=pan, element="strait_channel", quantity="line_width", value=ch["lw"], unit="pt", label=nm, colour=SEA_HEX)
    # panels (b), (c)
    for z in zooms:
        r = zres[z["key"]]; Z = r["content"]; pan = z["letter"][1]
        lab = {(d["key"], d["station"], d["hyriv"]): d for d in r["dist_labels"]}
        for m in Z["mouths"]:
            row(panel=pan, element="mouth", quantity="position", hyriv=m["hyriv"], sea_r2=m["sea"], lon=m["x"], lat=m["y"], unit="degree", colour="#ffffff",
                drawn_as="white circle, ringed" if m["repaired"] else "white circle")
        for key, q, el, mk in (("p1", "p1_km", "p1_station", "P1 square"), ("p2", "p2_km", "p2_station", "P2 triangle"), ("prev", "cache67_nearest_km", "previous_station", "cross")):
            for p in Z[key]:
                d = lab[(key, p["station"], p["hyriv"])]
                row(panel=pan, element=el, quantity=q, hyriv=p["hyriv"], station=p["station"], sea_r2=p["sea"], lon=p["x"], lat=p["y"], value=p["km"], unit="km",
                    label=d["text"], drawn_as=mk)
                row(panel=pan, element="distance_label", quantity="label_centre", hyriv=p["hyriv"], station=p["station"], lon=d["lon"], lat=d["lat"], value=p["km"],
                    unit="km", label=d["text"], colour=LABEL_COLOUR)
                if d.get("leader"):
                    for q_, xy in (("leader_start", d["leader"]["start"]), ("leader_end", d["leader"]["end"])):
                        row(panel=pan, element="distance_label", quantity=q_, hyriv=p["hyriv"], station=p["station"], lon=xy[0], lat=xy[1], value=d["leader"]["length_pt"],
                            unit="pt", label=d["text"], colour=REF, drawn_as="leader line %.1f pt" % LEADER_LW)
        for q in Z["within"]:
            row(panel=pan, element="same_sea_station_within_25_km" if q["rel"] == "same" else "other_sea_station_within_25_km",
                quantity="distance_to_nearest_set_b_mouth", hyriv=q["hyriv"], station=q["station"], sea_r2=q["sea"], lon=q["x"], lat=q["y"], value=q["km"], unit="km",
                colour=GREY_Q if q["drawn_as"] == "grey diamond" else (REF if q["drawn_as"] == "open diamond" else ""), drawn_as=q["drawn_as"],
                label="mouth sea %s" % q["mouth_sea"])
        for p in r["labels"]:
            if p["placed"]:
                row(panel=pan, element="sea_label", quantity="sea_fraction", lon=p["lon"], lat=p["lat"], value=p["sea_fraction"], unit="fraction", label=p["text"])
        s = r["scale"]
        row(panel=pan, element="scale_bar", quantity="length", lat=s["lat"], value=s["km"], unit="km", label="%g km" % s["km"])
        row(panel=pan, element="scale_bar", quantity="km_per_degree_longitude", lat=s["lat"], value=s["km_per_degree_lon"], unit="km per degree")
    # panels (d), (e)
    for j, dt in enumerate(D["det_dates"]):
        pan = "d" if j == 0 else "e"
        w = D["windows"][dt]; sw = Bp["swarm"][dt]
        for i, r in enumerate(w["records"]):
            sea = C.sea_r2(r["lat"], r["lon"])
            for d_, v in zip(w["x"], r["series"]):
                row(panel=pan, element="surge_dmax", quantity="surge_daily_maximum", date=dt, station=r["station"], sea_r2=sea, day_offset=int(d_), lon=r["lon"], lat=r["lat"],
                    value=float(v), unit="m", colour=BS)
            for q, v in (("flagged_value", r["value"]), ("station_p99", r["p99"]), ("screen_threshold", r["threshold"]), ("day_before", r["prev"]), ("day_after", r["nxt"])):
                row(panel=pan, element="screen", quantity=q, date=dt, station=r["station"], sea_r2=sea, day_offset={"day_before": -1, "day_after": 1}.get(q, 0),
                    lon=r["lon"], lat=r["lat"], value=float(v), unit="m")
            assert sw["stations"][i] == r["station"]
            row(panel=pan, element="flagged_value_marker", quantity="x_offset_display", date=dt, station=r["station"], sea_r2=sea, day_offset=0, lon=r["lon"], lat=r["lat"],
                value=sw["offsets_day"][i], unit="day", drawn_as="white circle")
        bd = Bp["bands"][dt]
        for q in ("p99_min", "p99_max", "threshold_min", "threshold_max"):
            row(panel=pan, element="band", quantity=q, date=dt, value=bd[q], unit="m", colour=BAND)
        a = Bp["annotations"][dt]
        row(panel=pan, element="annotation", quantity="largest_flagged_value", date=dt, station=a["station"], day_offset=0, lon=a["lon"], lat=a["lat"], value=a["value"],
            unit="m", label=a["text"])
        row(panel=pan, element="count_text", quantity="flagged_stations", date=dt, value=Bp["counts"][dt], unit="stations", label="%d flagged stations" % Bp["counts"][dt])
        row(panel=pan, element="axis", quantity="y_min", value=Bp["ylim"][0], unit="m")
        row(panel=pan, element="axis", quantity="y_max", value=Bp["ylim"][1], unit="m")
    import pandas as pd
    df = pd.DataFrame(rows)
    for c in ("hyriv", "station", "day_offset"):
        df[c] = df[c].astype("Int64")
    return df


# ================================================================ notes: house writer, then separators, slashes and the checker tally
TALLY_MARK = "IJCTALLYPLACEHOLDER"


def fix_notes_text(txt):
    """Forward slashes in paths, thousands separators in the pixel size line and in the Counts list (the json block is left as data)."""
    head, sep, tail = txt.partition("```json p2_fig_notes")
    head = head.replace("\\", "/")
    head = re.sub(r"(\d{4,}) x (\d{4,}) px", lambda m: "%s x %s px" % (FI.fmt_thousands(int(m.group(1))), FI.fmt_thousands(int(m.group(2)))), head)
    head = re.sub(r"(?m)^(- [a-z0-9_]+: )(\d{4,})$", lambda m: m.group(1) + FI.fmt_thousands(int(m.group(2))), head)
    return head + sep + tail


def bare_numbers(txt):
    """Numbers of five or more digits without separators outside paths, hashes, identifiers and the json block (for the log)."""
    head = txt.partition("```json p2_fig_notes")[0]
    head = FI.strip_paths(head)
    found = re.findall(r"(?<![\w.,#-])(\d{5,})(?![\w.,])", head)
    return sorted(set(found))


def json_line_numbers(txt, keys):
    """Bare numbers of four or more digits in the Other lines of the notes that hold json text (keys): must be none."""
    head = txt.partition("```json p2_fig_notes")[0]
    bad = {}
    for k in keys:
        m = re.search(r"(?m)^- %s: (.*)$" % re.escape(k), head)
        if m:
            hits = re.findall(r'(?<!["\w.,])\d{4,}(?![\w".,])', m.group(1))
            if hits:
                bad[k] = hits
    return bad


def write_notes_checked(rec, notes_kw, rep_path, json_keys, log):
    """Write the notes with the house writer (p2_figstyle_ijc.write_notes) to a scratch file with a placeholder for the checker tally,
    apply fix_notes_text, run the IJC file checks on the PNG, the PDF and this draft (same file name in a scratch folder), put the tally
    into the text, write the final notes (never overwrites) and run the checks again on the three delivered files, asserting the same
    counts. Returns (notes path, summary of the final run, report path)."""
    final = rec["notes"].replace("\\", "/")
    assert not os.path.exists(final), "never overwrite %s" % final
    with tempfile.TemporaryDirectory(prefix="p2_figS02_notes_") as tmp:
        d1 = os.path.join(tmp, "a"); d2 = os.path.join(tmp, "b"); os.makedirs(d1); os.makedirs(d2)
        base = os.path.basename(final)
        r1 = dict(rec, png=rec["png"].replace("\\", "/"), pdf=rec["pdf"].replace("\\", "/"), notes=os.path.join(d1, base))
        FI.write_notes(r1, **notes_kw)
        txt = fix_notes_text(open(r1["notes"], encoding="utf-8").read())
        assert txt.count(TALLY_MARK) == 1, "tally placeholder missing"
        bad = json_line_numbers(txt, json_keys)
        assert not bad, "numbers without separators in the json lines of the notes: %s" % bad
        draft = os.path.join(d2, base)
        with open(draft, "x", encoding="utf-8") as f:
            f.write(txt)
        _, _, s0 = FI.check_files([rec["png"], rec["pdf"], draft], write=False)
    tally = "%d fail, %d warn, %d pass, %d info" % (s0["fail"], s0["warn"], s0["pass"], s0["info"])
    txt = txt.replace(TALLY_MARK, tally)
    with open(final, "x", encoding="utf-8") as f:
        f.write(txt)
    R, path, s1 = FI.check_files([rec["png"], rec["pdf"], final], out=rep_path, write=True, log=log)
    got = tuple(s1[k] for k in ("fail", "warn", "pass", "info")); want = tuple(s0[k] for k in ("fail", "warn", "pass", "info"))
    assert got == want, "IJC checker tally of the delivered files %s differs from the tally written in the notes %s" % (got, want)
    log("notes %s: checker tally %s recorded and confirmed on the three files; report %s; bare numbers of five or more digits outside paths: %s; "
        "json lines of Other without bare numbers of four or more digits" % (final, tally, path, bare_numbers(txt)))
    return final, s1, path.replace("\\", "/")


# ================================================================ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--figures", default=FI.FIGURES_IJC)
    ap.add_argument("--figvalues", default=FI.FIGVALUES_IJC)
    ap.add_argument("--report", default=None)
    ap.add_argument("--no-checker", action="store_true")
    a = ap.parse_args(argv)
    log = FI.logger(LOGSTEM)
    T0 = time.time()
    log("=== %s %s start (%s)" % (SCRIPT, SCRIPT_VERSION, " ".join(sys.argv[1:])))
    FI.apply_paper_style()
    D = B1.load_inputs(log)
    coast = MH.load_coast(log=log)
    files = D["files"] + [coast["cache"]]
    FI.assert_allowed_inputs(files)
    b = D["setb"]
    g = B1.pairing_geometry(D)
    log("set B mouths %d (%s); P1 distinct %d, P2 distinct %d; same-sea stations within 25 km %d; re-paired %s" % (
        len(b), {s: int((b["sea_r2"] == s).sum()) for s in FI.SEA_ORDER}, b["p1_station"].nunique(), b["p2_station"].nunique(), len(D["qual"]),
        [(p["hyriv"], p["p1"], round(p["p1_km"], 1), p["p2"], round(p["p2_km"], 1), p["station"], round(p["km"], 1)) for p in g["prev"]]))
    d1 = B1.hav_km(g["mx"], g["my"], g["p1x"], g["p1y"]); d2 = B1.hav_km(g["mx"], g["my"], g["p2x"], g["p2y"])
    log("stored distances against haversine of the drawn coordinates: P1 max difference %.4f km, P2 %.4f km" % (np.abs(d1 - g["km1"]).max(), np.abs(d2 - g["km2"]).max()))
    iz = b.index[b["hyriv"] == 20597551][0]
    assert str(b.loc[iz, "p3_qualifying_stations"]) in ("", "nan") and int(b.loc[iz, "gtsm_n_within_25km"]) == 0, "İzmit has stations within 25 km"
    pv = {p["hyriv"]: p for p in g["prev"]}
    assert (pv[20597551]["p1"], pv[20597551]["p2"], pv[20600865]["p1"], pv[20600865]["p2"], pv[20600865]["station"]) == (27606, 6475, 6433, 6434, 6443), pv
    ss = [(str(r["p1_sea_r2"]), str(r["p2_sea_r2"]), str(r["sea_r2"])) for _, r in b.iterrows()]
    assert all(x == y == z for x, y, z in ss), "P1 or P2 sea label differs from the mouth label"
    W25 = stations_within(D, log)
    assert (len(W25["per"]), len(W25["same"]), W25["other"]) == (329, 324, [6442, 6443, 6444, 6445, 27342]), (len(W25["per"]), len(W25["same"]), W25["other"])
    n_both = int(np.sum((g["km1"] < 25.0) & (g["km2"] < 25.0)))
    q_def = Q_DEFINITION % (len(W25["per"]), QS_LABEL, len(W25["same"]), QO_LABEL, len(W25["other"]), ", ".join(str(s) for s in W25["other"]))
    p_def = P_DEFINITION % (n_both, len(b), pv[20597551]["p1_km"], pv[20597551]["p2_km"], pv[20600865]["p1_km"], pv[20600865]["p2_km"], pv[20600865]["km"])
    log("definitions: %s | %s | %s" % (q_def, p_def, PREV_DEFINITION))
    seas_flagged = sorted({C.sea_r2(r["lat"], r["lon"]) for dt in D["det_dates"] for r in D["windows"][dt]["records"]})
    assert seas_flagged == ["Black Sea"], "flagged stations outside the Black Sea: %s" % seas_flagged
    # ================================================================ layout
    key_w, key_h = measure_legend(lambda f, anc: build_key(f, anc))
    leg_w, leg_h = measure_legend(build_de_legend)
    MW = W_CM - L_CM - R_CM - KEY_GAP_CM - key_w
    loc_aspect = float(1.0 / np.cos(np.radians(0.5 * (LOC_BOX[2] + LOC_BOX[3]))))
    HA = float(MW * (LOC_BOX[3] - LOC_BOX[2]) * loc_aspect / (LOC_BOX[1] - LOC_BOX[0]))
    assert key_h <= HA, "key %.2f cm higher than the locator %.2f cm" % (key_h, HA)
    WZ = 0.5 * (W_CM - L_CM - R_CM - GZ_CM)
    zooms = [dict(z) for z in ZOOMS]
    zi = [z for z in zooms if z["key"] == "izmit"][0]
    k_i = 1.0 / np.cos(np.radians(0.5 * (zi["lat"][0] + zi["lat"][1])))
    HZ = float(WZ * ((zi["lat"][1] - zi["lat"][0]) / (zi["lon"][1] - zi["lon"][0])) * k_i)
    for z in zooms:
        if "lat" not in z:
            kz = 1.0 / np.cos(np.radians(z["lat_mid"]))
            span = float(HZ / (WZ * kz) * (z["lon"][1] - z["lon"][0]))
            z["lat"] = (round(z["lat_mid"] - 0.5 * span, 5), round(z["lat_mid"] + 0.5 * span, 5))
        z["aspect"] = float(1.0 / np.cos(np.radians(0.5 * (z["lat"][0] + z["lat"][1]))))
        z["box"] = (float(z["lon"][0]), float(z["lon"][1]), float(z["lat"][0]), float(z["lat"][1]))
    BOT_CM = LEG_BOT_CM + leg_h + LEG_GAP_CM + XLAB_CM
    H_CM = T_CM + HA + G1_CM + HZ + G2_CM + B_H_CM + BOT_CM
    # whole pixels at 300 dpi (the Agg canvas truncates the height): the fraction of a pixel comes off the top margin
    H_CM = float(np.floor(H_CM / 2.54 * FI.DPI) * 2.54 / FI.DPI)
    assert H_CM <= 20.0 + 1e-9, "figure height %.2f cm above the 20 cm aim of the brief" % H_CM
    y_a = H_CM - T_CM - HA
    y_z = BOT_CM + B_H_CM + G2_CM
    col_x = (L_CM, L_CM + WZ + GZ_CM)
    log("layout: %.2f x %.2f cm; locator %.2f x %.2f cm (aspect %.4f); key %.2f x %.2f cm; zoom windows %.2f x %.2f cm (%s); screen axes %.2f x %.2f cm; "
        "legend of (d), (e) %.2f x %.2f cm; columns at %.2f and %.2f cm" % (
            W_CM, H_CM, MW, HA, loc_aspect, key_w, key_h, WZ, HZ, "; ".join("%s %s aspect %.4f" % (z["key"], z["box"], z["aspect"]) for z in zooms), WZ, B_H_CM,
            leg_w, leg_h, col_x[0], col_x[1]))
    fig = FI.new_figure("full", H_CM)
    axa = FI.add_axes_cm(fig, L_CM, y_a, MW, HA)
    axz = [FI.add_axes_cm(fig, col_x[i], y_z, WZ, HZ) for i in range(2)]
    axb = [FI.add_axes_cm(fig, col_x[i], BOT_CM, WZ, B_H_CM) for i in range(2)]
    # ================================================================ (a) regional locator
    La = draw_land(axa, coast, LOC_BOX, loc_aspect, LOC_COAST_LW)
    ch_a = draw_channels(axa, coast, ("Dardanelles", "Bosphorus"), CH_LW_LOC, "locator", log)
    axa.xaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt_deg(v, "x", 0))); axa.yaxis.set_major_formatter(FuncFormatter(lambda v, p: fmt_deg(v, "y", 0)))
    axa.set_xticks(list(LOC_XTICKS)); axa.set_yticks(list(LOC_YTICKS))
    axa.tick_params(labelsize=FI.FS_BASE, length=2.5, pad=1.5)
    FI.box_panel(axa)
    letter_a = FI.panel_letter(axa, "(a)")
    W0, E0, S0, N0 = LOC_BOX
    in_box = [i for i in range(len(g["mx"])) if W0 < g["mx"][i] < E0 and S0 < g["my"][i] < N0]
    loc_mouths = [dict(hyriv=int(b.iloc[i]["hyriv"]), x=float(g["mx"][i]), y=float(g["my"][i]), sea=str(b.iloc[i]["sea_r2"]), repaired=int(b.iloc[i]["hyriv"]) in pv)
                  for i in in_box]
    assert sum(m["repaired"] for m in loc_mouths) == 2, "a re-paired mouth outside the locator box"
    for z in zooms:
        W_, E_, S_, N_ = z["box"]
        axa.add_patch(Rectangle((W_, S_), E_ - W_, N_ - S_, fill=False, edgecolor=LOC_COLOUR, linewidth=LOC_LW, zorder=Z_LOCATOR))
    axa.scatter([m["x"] for m in loc_mouths], [m["y"] for m in loc_mouths], zorder=Z_MOUTH, **COL_MOUTH)
    rp_loc = [m for m in loc_mouths if m["repaired"]]
    axa.scatter([m["x"] for m in rp_loc], [m["y"] for m in rp_loc], zorder=Z_RING, **COL_RING)
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); axa.apply_aspect()
    # rings inside the zoom rectangles (review round 2): ring radius against the distance to the rectangle edges, in points
    px = fig.dpi / 72.0
    ring_clear = {}
    for z in zooms:
        W_, E_, S_, N_ = z["box"]
        m = [mm for mm in rp_loc if mm["hyriv"] == z["hyriv"]][0]
        (mx_, my_), (x0_, y0_), (x1_, y1_) = axa.transData.transform([[m["x"], m["y"]], [W_, S_], [E_, N_]])
        edge_pt = min(mx_ - x0_, x1_ - mx_, my_ - y0_, y1_ - my_) / px
        r_pt = 0.5 * np.sqrt(COL_RING["s"]) + 0.5 * COL_RING["linewidth"]
        ring_clear[z["key"]] = round(float(edge_pt - r_pt - 0.5 * LOC_LW), 2)
        assert ring_clear[z["key"]] > 0.5, "ring of %d meets the %s rectangle (%.2f pt)" % (z["hyriv"], z["key"], ring_clear[z["key"]])
    log("locator: %d set B mouths inside %s, rings clear of the rectangle edges by %s pt" % (len(loc_mouths), LOC_BOX, ring_clear))
    rect_pts = []
    for z in zooms:
        W_, E_, S_, N_ = z["box"]
        for (x0, y0), (x1, y1) in (((W_, S_), (E_, S_)), ((E_, S_), (E_, N_)), ((E_, N_), (W_, N_)), ((W_, N_), (W_, S_))):
            n = max(2, int(np.hypot(x1 - x0, y1 - y0) / 0.01) + 1)
            rect_pts.append(np.column_stack([np.linspace(x0, x1, n), np.linspace(y0, y1, n)]))
    rect_pts = np.vstack(rect_pts)
    mouth_xy = np.array([[m["x"], m["y"]] for m in loc_mouths]); rp_xy = np.array([[m["x"], m["y"]] for m in rp_loc])
    P_a = axa.transData.transform(np.vstack([mouth_xy, rect_pts, rp_xy]))
    R_a = np.r_[np.full(len(mouth_xy), 0.5 * np.sqrt(COL_MOUTH["s"]) + 0.3), np.full(len(rect_pts), 0.5 * LOC_LW + 0.3), np.full(len(rp_xy), 0.5 * np.sqrt(COL_RING["s"]) + 0.5)]
    Q_a = coast_display_points(axa, La["rings"])
    le = letter_a.get_bbox_patch().get_window_extent(ren)
    blocks_a = [(le.x0, le.y0, le.x1, le.y1)]
    locs = {}
    for z in zooms:
        L = place_label_at_rect(fig, axa, z["box"], z["letter"], P_a, R_a, blocks_a, Q_a)
        locs[z["key"]] = L
        log("locator letter %s beside the %s window: %s, centre %.2f E %.2f N" % (z["letter"], z["key"], L["side"], L["lon"], L["lat"]))
    win_a = dict(key="locator", box=LOC_BOX)
    labels_a = [place_zoom_label(fig, axa, coast, s, P_a, R_a, blocks_a, Q_a, win_a, log) for s in LOC_LABELS]
    assert all(v["placed"] for v in labels_a), "a locator sea name was not placed"
    assert labels_a[1]["text"] == "Sea of Marmara", "Sea of Marmara not written in one line: %r" % labels_a[1]["text"]
    render_a = render_sea_links(fig, axa, coast, RENDER_SEEDS["locator"], RENDER_LINKS["locator"], "locator", log)
    assert render_a["ok"], "a strait is closed on the rendered locator: %s" % render_a
    checks_a = MH.check_layout(fig, axa, {}, coast, zones=MH.legend_zones(MH.BOX_DEFAULT), log=log)
    MH.assert_layout_ok(checks_a)
    loc = dict(mouths=loc_mouths, letters=locs, labels=labels_a, channels=ch_a, render=render_a, ring_clear=ring_clear, rings=La)
    key_top = (y_a + 0.5 * HA + 0.5 * key_h) / H_CM
    key = build_key(fig, ((L_CM + MW + KEY_GAP_CM) / W_CM, key_top))
    # ================================================================ (b), (c) zoom windows
    zres = {}
    for ax, z in zip(axz, zooms):
        zb = draw_zoom_basemap(ax, coast, z, log)
        Z = zoom_content(D, g, W25, z)
        draw_zoom_layers(ax, Z)
        letter = FI.panel_letter(ax, z["letter"])
        fig.canvas.draw(); ren = fig.canvas.get_renderer()
        P, R, OWN, ISM = zoom_avoid(ax, Z)
        Q = coast_display_points(ax, zb["ring_list"])
        le = letter.get_bbox_patch().get_window_extent(ren)
        blocks = [(le.x0, le.y0, le.x1, le.y1)]
        dl = []
        items = [("p1", p) for p in Z["p1"]] + [("p2", p) for p in Z["p2"]] + [("prev", p) for p in Z["prev"]]
        items.sort(key=lambda kp: kp[1]["km"])
        for kk, p in items:
            r_pt = {"p1": 0.5 * np.sqrt(COL_P1["s"]) * 1.25, "p2": 0.5 * np.sqrt(COL_P2["s"]) * 1.25, "prev": 0.5 * np.sqrt(COL_PREV["s"]) + 0.3}[kk]
            res = place_label_at_point(fig, ax, p["x"], p["y"], r_pt, "%.1f km" % p["km"], (p["mx"], p["my"]), P, R, blocks, Q,
                                       own=item_id(kk, p["station"], p["hyriv"]), owner=OWN, is_mark=ISM)
            res.update(key=kk, station=p["station"], hyriv=p["hyriv"], km=p["km"], leader=None)
            if res["gap_pt"] >= LEADER_MIN_GAP_PT:
                add_leader(fig, ax, p["x"], p["y"], r_pt, res)
            dl.append(res)
            log("zoom %s: %s station %d of %d, label %s at %.3f E %.3f N (gap %.1f pt, direction %.0f degrees, ownership %s%s)" % (
                z["key"], kk, p["station"], p["hyriv"], res["text"], res["lon"], res["lat"], res["gap_pt"], res["angle_deg"], res["ownership"],
                ", RELAXED" if res["ownership_relaxed"] else ""))
        placed = [place_zoom_label(fig, ax, coast, s, P, R, blocks, Q, dict(z, key="zoom %s" % z["key"]), log) for s in z["labels"]]
        counts_z = dict(mouths=len(Z["mouths"]), p1_stations=len(Z["p1"]), p2_stations=len(Z["p2"]), previous_stations=len(Z["prev"]),
                        stations_within_25_km=len(Z["within"]), same_sea_within_25_km=sum(q["rel"] == "same" for q in Z["within"]),
                        other_sea_within_25_km=sum(q["rel"] == "other" for q in Z["within"]), grey_diamonds=len(Z["qs"]), open_diamonds=len(Z["qo"]),
                        distance_labels=len(dl))
        zres[z["key"]] = dict(ax=ax, basemap=zb, content=Z, labels=placed, dist_labels=dl, letter=letter, counts=counts_z, coast_px=Q)
        log("zoom %s %s: %s; stations within 25 km inside the window: %s" % (z["key"], z["box"], counts_z,
                                                                             [(q["station"], q["sea"], q["rel"], q["drawn_as"], round(q["km"], 2)) for q in Z["within"]]))
    relaxed = [(zk, d["text"]) for zk, r in zres.items() for d in r["dist_labels"] if d["ownership_relaxed"]]
    assert not relaxed, "distance labels without a clear owner: %s" % relaxed
    zs = zres["saros"]["content"]
    assert (sorted(q["station"] for q in zs["within"] if q["rel"] == "same"), sorted(q["station"] for q in zs["within"] if q["rel"] == "other")) == (
        [2307, 6432, 6433, 6434], [6442, 6443, 6444, 6445, 27342]), "Saros window stations within 25 km"
    for ax, z in zip(axz, zooms):
        zres[z["key"]]["scale"] = scale_bar(fig, ax, z)
        s = zres[z["key"]]["scale"]
        log("scale bar %s: %g km = %.3f of the window width (%.2f cm at print, %.2f km per degree of longitude at %.3f° N)" % (
            z["key"], s["km"], s["fraction"], s["length_cm"], s["km_per_degree_lon"], s["lat"]))
    render_c = render_sea_links(fig, zres["izmit"]["ax"], coast, RENDER_SEEDS["izmit"], RENDER_LINKS["izmit"], "zoom izmit", log)
    assert render_c["ok"], "the Bosphorus is closed on the rendered zoom (c): %s" % render_c
    # ================================================================ (d), (e)
    Bp = draw_screen(fig, axb, D, log)
    leg_de = build_de_legend(fig, (0.5 * (col_x[0] + col_x[1] + WZ) / W_CM, LEG_BOT_CM / H_CM))
    FI.outer_frame(fig)
    frame_clear = MH.assert_clear_of_frame(fig, log=log)
    # ================================================================ checks before export
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    ke = key.get_window_extent(ren); ae = axa.get_window_extent(ren); fw, fh = fig.canvas.get_width_height()
    key_gap_px = ke.x0 - ae.x1
    assert key_gap_px >= 0.25 / 2.54 * fig.dpi and ke.x1 <= fw - R_CM / 2.54 * fig.dpi + 1.0, "key box meets the locator frame or the right margin"
    key_centre_dev = abs(0.5 * (ke.y0 + ke.y1) - 0.5 * (ae.y0 + ae.y1))
    assert key_centre_dev <= 1.5 and ke.y1 <= ae.y1 + 0.5 and ke.y0 >= ae.y0 - 0.5, "key not centred on the locator (%.1f px)" % key_centre_dev
    lg = leg_de.get_window_extent(ren); xb = [ax.get_window_extent(ren) for ax in axb]
    xlab_bottom = min(ax.xaxis.label.get_window_extent(ren).y0 for ax in axb)
    assert lg.y1 < xlab_bottom - 1.0 and lg.x0 >= xb[0].x0 - 1.0 and lg.x1 <= xb[1].x1 + 1.0, "legend of (d), (e) meets the x labels or leaves the columns"
    checks_z, coast_z = {}, {}
    for z in zooms:
        r = zres[z["key"]]
        items = [("sea label %s" % p["text"], p["artist"]) for p in r["labels"] if p["placed"]] + [("distance label %s" % d["text"], d["artist"]) for d in r["dist_labels"]]
        coast_z[z["key"]] = coast_hits(fig, items, r["coast_px"])
        items.append(("letter %s" % z["letter"], r["letter"]))
        checks_z[z["key"]] = B1.check_items(fig, r["ax"], items, "zoom %s" % z["key"], log)
    items_loc = [("locator letter %s" % L["text"], L["artist"]) for L in locs.values()] + [("sea label %s" % v["text"], v["artist"]) for v in labels_a]
    checks_loc = B1.check_items(fig, axa, items_loc, "panel a", log)
    coast_a = coast_hits(fig, items_loc, Q_a)
    checks_b = B1.check_items(fig, axb[0], [("count text", Bp["texts"][D["det_dates"][0]]["count"]), ("annotation", Bp["texts"][D["det_dates"][0]]["annotation"]),
                                            ("letter (d)", Bp["letters"][0])], "panel d", log)
    checks_e = B1.check_items(fig, axb[1], [("count text", Bp["texts"][D["det_dates"][1]]["count"]), ("annotation", Bp["texts"][D["det_dates"][1]]["annotation"]),
                                            ("letter (e)", Bp["letters"][1])], "panel e", log)
    checks_t = B1.check_text_overlaps(fig, log)
    log("coastline points under the labels (0.5 pt pad): locator %s; zooms %s" % (coast_a, coast_z))
    assert all(v == 0 for v in coast_a.values()) and all(v == 0 for c in coast_z.values() for v in c.values()), "a label lies on the coastline"
    assert all(c["ok"] for c in checks_z.values()), "zoom labels or letters over data: %s" % {k: v["items"] for k, v in checks_z.items()}
    assert checks_loc["ok"], "locator labels over data: %s" % checks_loc["items"]
    assert checks_b["ok"] and checks_e["ok"], "panel (d) or (e) texts or letters over data: %s %s" % (checks_b["items"], checks_e["items"])
    assert checks_t["ok"], "overlapping texts: %s" % checks_t["overlaps"]
    assert all(p["placed"] for r in zres.values() for p in r["labels"]), "a zoom sea label was not placed"
    zx = [(r["ax"].get_window_extent(ren).x0, r["ax"].get_window_extent(ren).x1) for r in zres.values()]
    bx = [(ax.get_window_extent(ren).x0, ax.get_window_extent(ren).x1) for ax in axb]
    col_dev = max(abs(p - q) for u, v in zip(zx, bx) for p, q in zip(u, v))
    assert col_dev <= 1.0, "zoom and screen columns differ by %.1f px" % col_dev
    live = FI.check_live(fig)
    assert live["ok"], live["problems"]
    log("live IJC check: %d texts, sizes %.1f to %.1f pt, %.2f x %.2f cm (%s); key %.2f cm right of the locator, centred within %.1f px; column edges equal within %.2f px" % (
        live["n_texts"], live["fs_min"], live["fs_max"], live["width_cm"], live["height_cm"], live["width_label"], key_gap_px / fig.dpi * 2.54, key_centre_dev, col_dev))
    # ================================================================ values, export
    k = FI.next_version(NAME, figures_dir=a.figures)
    df = values_rows(D, g, W25, loc, zooms, zres, Bp)
    scope = ("figure S02 of the IJC batch (supplement): (a) regional locator of the two zoom windows with the 12 set B mouths of the master table v4 inside "
             "25.70 to 30.90° E, 39.85 to 41.65° N; (b) Gulf of Saros and (c) İzmit Bay, station pairing of the set B mouths inside each window and the GTSM "
             "stations within 25 km of a set B mouth; (d), (e) surge daily maximum at the 15 stations flagged by the surge rule of the spike screen on 22 April "
             "1997 and 27 January 2001, 10 days before to 10 days after each date")
    definitions = dict(
        panel="a to e",
        element="locator_box, mouth, zoom_window, locator_letter, sea_label, strait_channel (panel a); mouth, p1_station, p2_station, previous_station, "
                "distance_label, same_sea_station_within_25_km, other_sea_station_within_25_km, sea_label, scale_bar, strait_channel (panels b, c); "
                "surge_dmax, screen, flagged_value_marker, band, annotation, count_text, axis (panels d, e)",
        quantity="p1_km and p2_km: stored straight distance mouth to station of the master table v4; cache67_nearest_km: stored distance to the nearest "
                 "station before re-pairing; label_centre: position of the distance label (lon, lat) with the distance as value; "
                 "distance_to_nearest_set_b_mouth: haversine distance (Earth diameter 12,742 km) from the station to the nearest set B mouth within 25 km, "
                 "whose hyriv is given; sea_fraction: sea share of the mask under the sea name; vertex: channel stroke vertex (value = index); "
                 "surge_daily_maximum: surge_dmax of the station cache, not screened; flagged_value, station_p99, screen_threshold (max(5 p99, 0.5 m)), "
                 "day_before, day_after: det_* records of the series v2 cache; x_offset_display: horizontal display offset of the flagged-value circle "
                 "from day 0 (days; the value is drawn at its true height); p99_min, p99_max, threshold_min, threshold_max: smallest and largest value over "
                 "the flagged stations of the date (band edges); km_per_degree_longitude: pi x EARTH_DIAMETER_KM / 360 x cos(latitude) at the window's "
                 "middle latitude",
        date="detected date (panels d, e)", day_offset="days from the detected date",
        sea_r2="r2 sea label (spec 2.4): mouths from the master table, P1 and P2 stations from p1_sea_r2 and p2_sea_r2 (equal to the coordinate rule), "
               "other stations by the coordinate rule p2_config.sea_r2",
        label="zoom window title, sea name, distance label text (one decimal, km), annotation text, count text; for the stations within 25 km the sea "
              "label of the nearest set B mouth",
        colour="hex colour drawn", drawn_as="mark that shows the element in the figure (a station within 25 km that is also a P1, P2 or previous "
                                            "station is shown by that mark only)",
        stations_within_25_km=q_def, p1_p2=p_def, previous_station=PREV_DEFINITION)
    inputs = {"outlets_master_v4": D["files"][0], "mouth_series_v2": D["files"][1], "gtsm_mouth_stations_daily": D["files"][2],
              "extra_stations_daily": D["files"][3], "coast_box": coast["cache"]}
    vals = FI.write_values(df, NAME, k, SCRIPT, scope, definitions, inputs, tables_dir=a.figvalues)
    log("values table %s (%s rows, SHA-256 %s)" % (vals["csv"], FI.fmt_thousands(vals["n_rows"]), vals["sha256"][:16]))
    rec = FI.save_figure(fig, NAME, figures_dir=a.figures, log=log, expect_width_cm=W_CM,
                         metadata=dict(Author="Anonymous", Creator="matplotlib %s, code/%s %s" % (matplotlib.__version__, SCRIPT, SCRIPT_VERSION)))
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)
    # ================================================================ notes
    wins = D["windows"]; rule = D["rule"]
    zlab = {z["key"]: z for z in zooms}
    drawn = [
        "panel (a) regional locator: %.2f to %.2f° E, %.2f to %.2f° N, aspect 1 / cos(%.2f° N); land and coastline from the land mask as in (b) and (c) (0.5 "
        "contour polygons smoothed by a Gaussian of %g mask pixels along each ring, Douglas-Peucker %.4f degree, islets and holes under %g mask pixels omitted; "
        "%d rings with %s vertices; fill rasterised, outline %.2f pt as vector lines); the Bosphorus and the Dardanelles drawn open by sea-coloured channel strokes "
        "(%s, %.1f pt) along the widest water path of the mask (%s); straits open on the rendered image (%s); ticks %s° E and %s° N" % (
            LOC_BOX[0], LOC_BOX[1], LOC_BOX[2], LOC_BOX[3], 0.5 * (LOC_BOX[2] + LOC_BOX[3]), ZOOM_SMOOTH["sigma_px"], ZOOM_SMOOTH["dp_deg"], ZOOM_SMOOTH["min_px"],
            La["n_rings"], FI.fmt_thousands(La["n_vertices"]), LOC_COAST_LW, SEA_HEX, CH_LW_LOC,
            "; ".join("%s %d vertices from %.3f° E %.3f° N to %.3f° E %.3f° N, smallest clearance %.2f mask pixels" % (
                nm, c["n_vertices"], c["start"][0], c["start"][1], c["end"][0], c["end"][1], c["clearance_min_px"]) for nm, c in ch_a.items()),
            ", ".join("%s %s" % (k_, "open" if v else "closed") for k_, v in render_a["open"].items()),
            ", ".join("%g" % v for v in LOC_XTICKS), ", ".join("%g" % v for v in LOC_YTICKS)),
        "panel (a) marks: the %d set B mouths inside the box as white circles (%.0f pt2, black edge): %s; the two re-paired mouths ringed (%.0f pt2), each ring "
        "inside its zoom rectangle (clearance %s pt); the zoom windows as rectangles (%s, %.1f pt) labelled %s; the full map box with all 63 set B mouths is "
        "panel (a) of the IJC figure 1" % (
            len(loc_mouths), COL_MOUTH["s"], ", ".join("%d (%s)" % (m["hyriv"], m["sea"]) for m in loc_mouths), COL_RING["s"],
            ", ".join("%s %.2f" % (k_, v) for k_, v in ring_clear.items()), LOC_COLOUR, LOC_LW,
            " and ".join("%s beside the %s window (%s)" % (z["letter"], z["title"], locs[z["key"]]["side"]) for z in zooms)),
        "panel (a) sea names at %.1f pt in the sea (sea share of the mask at least 0.995, at least %.1f pt from the coastline): %s; panel letter (a)" % (
            FI.FS_LEGEND, LABEL_COAST_PT + 0.5, "; ".join("%s at %.2f° E %.2f° N (sea share %.3f)" % (v["text"], v["lon"], v["lat"], v["sea_fraction"]) for v in labels_a)),
        "key for (a) to (c) outside the map frames, right of (a), vertically centred on (a) (%.2f x %.2f cm, %.1f pt): %s; line samples of the P1 (solid, %.1f pt), "
        "P2 (dashed 2.2 on, 1.3 off pt, %.1f pt) and previous-station (dotted 0.8 on, 1.4 off pt, %s, %.1f pt) connectors through the markers; diamonds %.0f pt2: "
        "same sea filled %s, other sea white with a %s edge of %.1f pt" % (
            key_w, key_h, FI.FS_LEGEND, ", ".join(KEY_LABELS), LW_P1, LW_P2, REF, LW_PREV, COL_QS["s"], GREY_Q, REF, COL_QO["linewidth"]),
    ]
    for z in zooms:
        r = zres[z["key"]]; zb = r["basemap"]; Z = r["content"]
        drawn.append("panel %s %s: %.2f to %.2f° E, %.4f to %.4f° N, aspect 1 / cos(%.3f° N); land and coastline from the land mask (%d x %d mask pixels): 0.5 contour "
                     "polygons, each ring resampled every %g mask pixel and smoothed by a Gaussian of %g mask pixels along its length (largest outline shift %.2f mask "
                     "pixels), Douglas-Peucker %.4f degree, islets and holes under %g mask pixels omitted (%d islets, %d holes), %d rings with %s vertices, fill "
                     "rasterised, outline %.2f pt as vector lines%s%s; tick labels with one decimal; %g km scale bar above the right end of the frame (%.2f cm)" % (
                         z["letter"], z["title"], z["box"][0], z["box"][1], z["box"][2], z["box"][3], 0.5 * (z["box"][2] + z["box"][3]), zb["mask_px"][0], zb["mask_px"][1],
                         ZOOM_SMOOTH["step_px"], ZOOM_SMOOTH["sigma_px"], zb["max_shift_px"], ZOOM_SMOOTH["dp_deg"], ZOOM_SMOOTH["min_px"], zb["islets_dropped"], zb["holes_dropped"],
                         zb["rings"], FI.fmt_thousands(zb["vertices"]), ZOOM_COAST_LW,
                         ("; Bosphorus open on the smoothed land (sea connected from %.2f to %.2f° N inside %.2f to %.2f° E at a quarter of the mask pixel)" % (
                             BOSPHORUS_BOX[2], BOSPHORUS_BOX[3], BOSPHORUS_BOX[0], BOSPHORUS_BOX[1])) if zb.get("bosphorus_open_smoothed") else "",
                         ("; %s channel stroke (%s, %.1f pt) along the widest water path of the mask; open on the rendered image (%s)" % (
                             ", ".join(zb["channels"]), SEA_HEX, CH_LW_ZOOM, ", ".join("%s %s" % (k_, "open" if v else "closed") for k_, v in render_c["open"].items())))
                         if zb["channels"] else "",
                         r["scale"]["km"], r["scale"]["length_cm"]))
        pairs = []
        for m in Z["mouths"]:
            p1 = [p for p in Z["p1"] if p["hyriv"] == m["hyriv"]][0]; p2 = [p for p in Z["p2"] if p["hyriv"] == m["hyriv"]][0]
            pv_ = [p for p in Z["prev"] if p["hyriv"] == m["hyriv"]]
            pairs.append("mouth %d (%s, %s; %s%s): P1 station %d (%s, %s; %s) %.3f km, P2 station %d (%s, %s; %s) %.3f km%s" % (
                m["hyriv"], fmt_deg(m["x"], "x", 3), fmt_deg(m["y"], "y", 3), m["sea"], ", re-paired, ringed" if m["repaired"] else "",
                p1["station"], fmt_deg(p1["x"], "x", 3), fmt_deg(p1["y"], "y", 3), p1["sea"], p1["km"], p2["station"], fmt_deg(p2["x"], "x", 3), fmt_deg(p2["y"], "y", 3),
                p2["sea"], p2["km"],
                ("; nearest station before re-pairing %d (%s, %s; %s) %.3f km, cross with a dotted connector" % (
                    pv_[0]["station"], fmt_deg(pv_[0]["x"], "x", 3), fmt_deg(pv_[0]["y"], "y", 3), pv_[0]["sea"], pv_[0]["km"])) if pv_ else ""))
        wl = Z["within"]
        drawn.append("panel %s marks: %s" % (z["letter"], "; ".join(pairs)))
        drawn.append("panel %s stations within 25 km of a set B mouth inside the window: %d (same sea %d, other sea %d); %s; grey diamonds %d, open diamonds %d, "
                     "the others shown by their P1, P2 or previous-station mark" % (
                         z["letter"], len(wl), sum(q["rel"] == "same" for q in wl), sum(q["rel"] == "other" for q in wl),
                         "; ".join("%d (%s, %s; %s label, %s sea, %.2f km from mouth %d; %s)" % (
                             q["station"], fmt_deg(q["x"], "x", 3), fmt_deg(q["y"], "y", 3), q["sea"], q["rel"], q["km"], q["hyriv"], q["drawn_as"]) for q in wl),
                         len(Z["qs"]), len(Z["qo"])))
        drawn.append("panel %s labels (%.1f pt; distance labels at least 2.0 pt and sea names at least 1.5 pt from every data mark, marker radius added; distance "
                     "labels at least %.1f pt and sea names at least %.1f pt from the coastline; every distance label nearer to its own station mark than to any other "
                     "station mark or diamond by at least 2.0 pt, with no connector of another station between mark and label; a label %.0f pt or more from its "
                     "station joined to it by a leader line of %.1f pt, %s): distance labels %s; sea names %s; panel letter %s; title %s" % (
                         z["letter"], FI.FS_LEGEND, LABEL_COAST_PT, LABEL_COAST_PT + 0.5, LEADER_MIN_GAP_PT, LEADER_LW, REF,
                         ", ".join("%s beside station %d at %.3f° E %.3f° N (%.1f pt from the mark%s%s)" % (
                             d["text"], d["station"], d["lon"], d["lat"], d["gap_pt"], ", leader line %.1f pt long" % d["leader"]["length_pt"] if d.get("leader") else "",
                             ", ownership test relaxed" if d.get("ownership_relaxed") else "") for d in r["dist_labels"]),
                         "; ".join("%s at %.3f° E %.3f° N" % (p["text"], p["lon"], p["lat"]) for p in r["labels"] if p["placed"]), z["letter"], z["title"]))
    drawn.append("panels (d) and (e): one boxed axes per detected date, vertical axis %.2f to %.2f m in both; the surge daily maximum (surge_dmax of the station cache, "
                 "not screened) at the stations flagged by the surge rule of the screen, from %d days before to %d days after each detected date (%d days), lines of "
                 "%.1f pt in the Black Sea colour %s at full opacity; flagged values (det_value_m) as white circles (%.0f pt2, black edge %.1f pt) at their true height, "
                 "spread horizontally about day 0 so that no two circles come closer than their diameter plus %.1f pt (largest offset %s; the offsets are display "
                 "positions, not dates); the station 99th percentiles (det_p99_m) and the screen thresholds max(%g p99, %g m) of the flagged stations of each date as "
                 "grey bands (%s) from the smallest to the largest value, edges dashed (99th percentile, 2.6 on, 1.4 off pt) and dotted (threshold, 0.8 on, 1.2 off "
                 "pt), %s, %.1f pt; the number of flagged stations beside the panel letter; the largest value of each window annotated with its value and its station "
                 "coordinates; axis labels %s" % (
                     Bp["ylim"][0], Bp["ylim"][1], WINDOW_DAYS, WINDOW_DAYS, 2 * WINDOW_DAYS + 1, LINE_LW, BS, FLAG_S, FLAG_LW, FLAG_GAP_PT,
                     "; ".join("%s %.2f days (%.2f pt)" % (B1.journal_date(dt), v["max_offset_day"], v["max_offset_pt"]) for dt, v in Bp["swarm"].items()),
                     rule["factor"], rule["floor_m"], BAND, REF, BAND_EDGE_LW, " and ".join("Days from %s" % B1.journal_date(dt) for dt in D["det_dates"])))
    for j, dt in enumerate(D["det_dates"]):
        recs = wins[dt]["records"]; bd = Bp["bands"][dt]; sw = Bp["swarm"][dt]
        drawn.append("panel %s, %s: %d stations (count text '%d flagged stations'), %s; bands: 99th percentile %.3f to %.3f m, threshold %.3f to %.3f m%s" % (
            "(d)" if j == 0 else "(e)", B1.journal_date(dt), len(recs), len(recs), "; ".join(
                "%d (%s, %s) %.3f m, p99 %.3f m, day before %.3f m, day after %.3f m, circle offset %+.2f days" % (
                    r["station"], fmt_deg(r["lon"], "x"), fmt_deg(r["lat"], "y"), r["value"], r["p99"], r["prev"], r["nxt"], sw["offsets_day"][i]) for i, r in enumerate(recs)),
            bd["p99_min"], bd["p99_max"], bd["threshold_min"], bd["threshold_max"],
            " (both bands narrower than their edge lines, so each shows as one line)" if (bd["p99_max"] - bd["p99_min"]) * sw["pt_per_m"] < 2 * BAND_EDGE_LW and
            (bd["threshold_max"] - bd["threshold_min"]) * sw["pt_per_m"] < 2 * BAND_EDGE_LW else ""))
    drawn.append("legend of (d) and (e) below both panels (%.2f x %.2f cm, two columns): %s; band samples drawn with the fill and edge styles of the bands; panel "
                 "letters (d) and (e); the %d total water level detections of the screen are not drawn" % (leg_w, leg_h, "; ".join(DE_LABELS), D["n_twl"]))
    drawn.append("no dependence statistic between discharge and water level is drawn; no P2 or P3 result is read (gate G2)")
    counts = dict(set_b_mouths=int(len(b)), re_paired_mouths=int(len(g["prev"])), stations_within_25_km_total=len(W25["per"]),
                  same_sea_stations_within_25_km_total=len(W25["same"]), other_sea_stations_within_25_km_total=len(W25["other"]),
                  locator_mouths=len(loc_mouths), locator_rings=La["n_rings"], locator_vertices=La["n_vertices"])
    for sea in FI.SEA_ORDER:
        counts["set_b_%s" % sea.lower().replace(" ", "_")] = int((b["sea_r2"] == sea).sum())
    for z in zooms:
        for kk, v in zres[z["key"]]["counts"].items():
            counts["zoom_%s_%s" % (z["key"], kk)] = v
    counts.update(flagged_stations_1997_04_22=len(wins[D["det_dates"][0]]["records"]), flagged_stations_2001_01_27=len(wins[D["det_dates"][1]]["records"]),
                  window_days=2 * WINDOW_DAYS + 1, twl_detections_not_drawn=D["n_twl"])
    colours = {"Black Sea (flagged station lines)": BS, "black (P1 stations, connectors, edges, crosses, rings)": INK,
               "white (mouths, P2 stations, flagged values, other-sea diamonds)": "#ffffff", "grey (same-sea stations within 25 km)": GREY_Q,
               "grey (previous-station connector, band edges, edge of the other-sea diamonds)": REF}
    layout = dict(checks_a, sea_labels={})
    for v in labels_a:
        layout["sea_labels"]["locator: %s" % v["text"]] = {kk: vv for kk, vv in v.items() if kk != "artist"}
    for z in zooms:
        for p in zres[z["key"]]["labels"]:
            if p["placed"]:
                layout["sea_labels"]["zoom %s: %s" % (z["key"], p["text"])] = {kk: v for kk, v in p.items() if kk != "artist"}
    label_checks = []
    for part in list(checks_z.values()) + [checks_loc, checks_b, checks_e]:
        for kk, v in part["items"].items():
            if kk.startswith("letter "):
                layout["letters"][kk.replace("letter ", "", 1)] = dict(v, box=None)
            else:
                label_checks.append("%s: data pixels %d, data hits %d, %s" % (kk, v["n_data_px"], v["n_data_hits"], "ok" if v["ok"] else "NOT OK"))
    coast_checks = ["locator: %s" % ", ".join("%s %d" % (k_, v) for k_, v in coast_a.items())] + [
        "zoom %s: %s" % (zk, ", ".join("%s %d" % (k_, v) for k_, v in c.items())) for zk, c in coast_z.items()]
    rep = C.fresh(a.report or os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (NAME, rec["version"])))
    json_keys = ("channels_locator", "channels_zoom_c", "strait_render_checks", "frame_clearance", "swarm")
    extra = dict(ijc_file_checks="PNG, PDF and this notes file: %s (code/88_p2_ijc_fig_checks.py; report %s; run by the script on a draft of this file that "
                                 "differs only in this count, then repeated on the delivered file with the same counts); PNG and PDF at export, before the notes "
                                 "existed: %d fail, %d warn, %d pass, %d info" % (
                                     TALLY_MARK, rep.replace("\\", "/"), rec["ijc_checks"]["fail"], rec["ijc_checks"]["warn"], rec["ijc_checks"]["pass"], rec["ijc_checks"]["info"]),
                 key_definitions="%s. %s. %s. Mouth: set B mouth of the master table v4 (lon_mouth, lat_mouth). Re-paired mouth: a mouth whose P1 station differs "
                                 "from the nearest station before re-pairing (p1_equals_cache67_nearest = 0). Zoom window: extent of panels (b) and (c)" % (
                                     q_def, p_def, PREV_DEFINITION),
                 distance_labels="stored straight distances p1_km, p2_km and cache67_nearest_km of the master table v4 rounded to one decimal, written beside the "
                                 "station; the values table of this figure holds the P1 and P2 distances of the mouths inside the two windows only",
                 marks_pt2="mouth %.0f, ring %.0f, P1 square %.0f, P2 triangle %.0f, cross %.0f, diamonds %.0f; connector widths P1 %.1f, P2 %.1f, previous %.1f pt; "
                           "flagged-value circles %.0f" % (COL_MOUTH["s"], COL_RING["s"], COL_P1["s"], COL_P2["s"], COL_PREV["s"], COL_QS["s"], LW_P1, LW_P2, LW_PREV, FLAG_S),
                 layout_cm="width %.2f, height %.2f; locator %.2f x %.2f; key %.2f x %.2f, %.2f right of the locator, vertically centred on it; zoom windows %.2f x "
                           "%.2f each; screen axes %.2f x %.2f each; legend of (d), (e) %.2f x %.2f, %.2f above the bottom edge; columns from %.2f and %.2f cm (rows 2 "
                           "and 3); margins left %.2f, right %.2f, top %.2f" % (
                               W_CM, H_CM, MW, HA, key_w, key_h, KEY_GAP_CM, WZ, HZ, WZ, B_H_CM, leg_w, leg_h, LEG_BOT_CM, col_x[0], col_x[1], L_CM, R_CM, T_CM),
                 zoom_windows="; ".join("%s %s: %.2f to %.2f° E, %.4f to %.4f° N, ticks %s° E and %s° N" % (
                     z["letter"], z["title"], z["box"][0], z["box"][1], z["box"][2], z["box"][3], ", ".join("%.1f" % v for v in z["xticks"]), ", ".join("%.1f" % v for v in z["yticks"]))
                     for z in zooms),
                 scale_bars="; ".join("%s: %g km, %.3f of the window width, %.2f cm, %.2f km per degree of longitude at %.3f° N" % (
                     kk, zres[kk]["scale"]["km"], zres[kk]["scale"]["fraction"], zres[kk]["scale"]["length_cm"], zres[kk]["scale"]["km_per_degree_lon"], zres[kk]["scale"]["lat"])
                     for kk in zlab),
                 label_render_checks="; ".join(label_checks),
                 label_coast_checks="coastline points (smoothed outline densified to 1 display pixel) inside the ink box of each label grown by 0.5 pt: " + "; ".join(coast_checks),
                 text_overlap_check="%d texts, %d overlapping pairs" % (checks_t["n_texts"], checks_t["n_overlaps"]),
                 screen_rule=rule["text"], panel_de_y_range_m="%.2f to %.2f" % Bp["ylim"],
                 panel_de_annotations="; ".join("%s: %s" % (B1.journal_date(kk), v["text"]) for kk, v in Bp["annotations"].items()),
                 channels_locator=json_sep({nm: dict(start=[round(v, 3) for v in c["start"]], end=[round(v, 3) for v in c["end"]], vertices=c["n_vertices"], mask_cells=c["n_cells"], clearance_min_px=round(c["clearance_min_px"], 2),
                                                     clearance_median_px=round(c["clearance_median_px"], 2), line_width_pt=c["lw"]) for nm, c in ch_a.items()}),
                 channels_zoom_c=json_sep({nm: dict(start=[round(v, 3) for v in c["start"]], end=[round(v, 3) for v in c["end"]], vertices=c["n_vertices"], mask_cells=c["n_cells"], clearance_min_px=round(c["clearance_min_px"], 2),
                                                    line_width_pt=c["lw"]) for nm, c in zres["izmit"]["basemap"]["channels"].items()}),
                 strait_render_checks=json_sep(dict(locator=dict(open=render_a["open"], components=render_a["components"], px=render_a["px"]),
                                                    zoom_c=dict(open=render_c["open"], components=render_c["components"], px=render_c["px"]), tol_levels=RENDER_TOL)),
                 swarm=json_sep({B1.journal_date(kk): dict(max_offset_day=round(v["max_offset_day"], 3), max_offset_pt=round(v["max_offset_pt"], 2),
                                                         min_centre_distance_pt=round(v["min_centre_distance_pt"], 2) if v["min_centre_distance_pt"] is not None else None,
                                                         diameter_pt=round(v["diameter_pt"], 2)) for kk, v in Bp["swarm"].items()}),
                 frame_clearance=json_sep(frame_clear),
                 pdf_raster_straits="not applicable: no land raster of p2_map_helpers.draw_basemap in this figure (land fills are rasterised polygons; the straits "
                                    "are tested on the rendered image, strait_render_checks)",
                 batch1_version="figures/figS_pairing_and_screen_v3 (earlier layout, 12.0 cm, 6.5 pt; code/86_p2_figS_pairing_and_screen.py), kept unchanged",
                 previous_ijc_versions="figures/IJC/figS02_pairing_and_screen_ijc_v1, _v2 and _v3 (scripts code/_prev/94_p2_ijc_figS02_pairing_and_screen_prev_review1.py, "
                                       "_prev_review2.py and _prev_v3labels.py), kept unchanged",
                 revision="IJC v4 (24 September 2026, review round 2 of v2; v3 of the same round kept, its labels 10.1 km and 37.8 km were ambiguous): stations within 25 km split into same-sea (grey diamonds) and other-sea (open "
                          "diamonds) with the counts of the master table; labels clear of the coastline; flagged-value circles spread about day 0 with the "
                          "number of flagged stations and the station named in the annotation; one legend for (d) and (e) with band entries as ranges over "
                          "the flagged stations; key terms without code names; regional locator (a) with the key centred beside it and the Sea of Marmara "
                          "in the sea; lines at full opacity; values table and notes completed; v4: every distance label nearer its own station than any "
                          "other station mark, no other connector between mark and label, leader lines for labels 6 pt or more away",
                 script="%s %s" % (SCRIPT, SCRIPT_VERSION), seconds=round(time.time() - T0, 1))
    notes_kw = dict(drawn=drawn, data_files=files, counts=counts, colours=colours, colormaps=[], layout_checks=layout, script="code/" + SCRIPT, extra=extra, values=vals)
    result = dict(png=rec["png"].replace("\\", "/"), pdf=rec["pdf"].replace("\\", "/"), values=vals["csv"], values_meta=vals["meta"], version=rec["version"],
                  width_cm=rec["width_cm"], height_cm=rec["height_cm"], png_px=rec["png_px"], png_bytes=rec["png_bytes"], pdf_bytes=rec["pdf_bytes"], fonts=rec["fonts"],
                  fs_min_drawn=rec["fs_min_drawn"], fs_max_drawn=rec["fs_max_drawn"], pdf_span_pt=rec["pdf_span_pt"],
                  ijc_checks_export={kk: rec["ijc_checks"][kk] for kk in ("fail", "warn", "pass", "info")},
                  layout_ok=bool(checks_a["ok"] and checks_b["ok"] and checks_e["ok"] and checks_loc["ok"] and checks_t["ok"] and all(c["ok"] for c in checks_z.values())),
                  text_overlaps=checks_t["n_overlaps"], stations_within_25_km=(len(W25["per"]), len(W25["same"]), len(W25["other"])),
                  sea_labels_locator=[(v["text"], round(v["lon"], 2), round(v["lat"], 2)) for v in labels_a])
    if a.no_checker:
        notes_kw["extra"] = dict(extra, ijc_file_checks=extra["ijc_file_checks"].replace(TALLY_MARK, "not run (--no-checker)"))
        rr = dict(rec, png=rec["png"].replace("\\", "/"), pdf=rec["pdf"].replace("\\", "/"), notes=rec["notes"].replace("\\", "/"))
        tmpd = tempfile.mkdtemp(prefix="p2_figS02_nc_")
        r1 = dict(rr, notes=os.path.join(tmpd, os.path.basename(rr["notes"])))
        FI.write_notes(r1, **notes_kw)
        with open(rr["notes"], "x", encoding="utf-8") as f:
            f.write(fix_notes_text(open(r1["notes"], encoding="utf-8").read()))
        result["notes"] = rr["notes"]
    else:
        notes, summ, path = write_notes_checked(rec, notes_kw, rep, json_keys, log)
        result["notes"] = notes
        result["checker"] = dict(report=path, fail=summ["fail"], warn=summ["warn"], passed=summ["pass"], info=summ["info"], fail_rows=summ["fail_rows"], warn_rows=summ["warn_rows"])
        log("IJC checker on the three files: %d fail, %d warn, %d pass, %d info; report %s%s" % (
            summ["fail"], summ["warn"], summ["pass"], summ["info"], path, ("; warnings: %s" % summ["warn_rows"]) if summ["warn_rows"] else ""))
    log("=== done in %.1f s: %s" % (time.time() - T0, json.dumps(result, ensure_ascii=False, default=str)))
    return result


if __name__ == "__main__":
    main()
