"""86_p2_figS_pairing_and_screen.py  Supplement figure figS_pairing_and_screen of this study (compound flood drivers at the river mouths of
Türkiye): (a) the station pairing map of the 63 set B mouths with two zoom windows, and (b) the spike screen windows of the two
detected artefact dates.

Panel (a), pairing map (spec r7 section 6, supplement item "pairing maps"; pairing rule of spec 2.4)
  Overview: basemap of the default box (land raster, vector coastline, no border line) from p2_map_helpers. For every set B mouth of
  tables/p2_outlets_master_v4.csv (set_b = 1, 63 rows): a solid connector from the mouth to its P1 station (nearest qualifying
  station) and a dashed connector to its P2 station (second nearest), both coloured by the distance class of the stored straight
  distance (p1_km, p2_km): 0 to 5, 5 to 10, 10 to 15, 15 to 20, 20 to 25 km and 25 km and more, six colours of the Scientific colour
  map batlow sampled at i / 5, each connector over a dark casing so that the light classes stay visible on the sea. P1 stations are
  squares and P2 stations triangles filled in the class colour, mouths are white circles, and every station that qualifies within
  25 km of a set B mouth (column p3_qualifying_stations; 324 distinct stations) is a faint grey point. The two re-paired mouths
  (İzmit 20597551, whose stored nearest station 6711 lies on the Black Sea side, and Saros 20600865, whose nearest station 6443
  carries the Marmara label) are ringed, and a dotted line joins each to its previous station (cache67_nearest_station), drawn as a
  cross. Thin grey rectangles mark the two zoom windows.
  Zoom windows (same layers, same marker sizes): Gulf of Saros (26.40 to 27.10° E) and İzmit Bay (28.90 to 30.10° E, 40.62 to
  41.30° N), each at its own latitude aspect. Land and coastline come from the same land mask: the 0.5 contour polygons of the mask
  (contourpy), each ring resampled at a quarter of the mask pixel, smoothed along its length by a Gaussian of 1.2 mask pixels and
  simplified at 0.0006 degree, islets and holes under 6 mask pixels omitted, the fill rasterised and the outline drawn as vector
  lines (the cached coastline shows the mask pixel steps at this scale; the largest shift of the smoothed outline is logged).
  The Bosphorus is asserted open on the smoothed land (flood fill at a quarter of the mask pixel). Sea names are placed in the sea,
  clear of data (pixel check).
  Keys: marker key (Mouth; P1 station with a solid line; P2 station with a dashed line; Within 25 km; Re-paired mouth; Previous
  station with a dotted line) in the Syrian and Iraqi strip, restricted to 37.6 to 45.3° E south of 36.55° N (house rule of the
  figure batch; the helper zone starts at 37.0° E), and the distance class scale in the Georgian zone north of the border; layout
  checked at pixel level with p2_map_helpers.check_layout.
Panel (b), spike screen (spec 3.1, D11)
  Two boxed sub-axes with a shared vertical axis: the surge daily maximum (cache/gtsm_mouth_stations_daily_1980_2024.npz, key
  surge_dmax, not screened) at the stations flagged by the surge rule on 22 April 1997 (2 stations) and 27 January 2001 (13
  stations), from 10 days before to 10 days after each date (21 days); the flagged values (det_value_m of cache/p2_mouth_series_v2.npz)
  marked, the station p99 (det_p99_m) as a dashed line and the screen threshold max(5 p99, 0.5 m) as a dotted line per station; the
  largest value of each window annotated with its station coordinates. The rule constants are parsed from the series v2 meta
  (spec_rules 3.1) and the flagged values are asserted equal to the cache values on the flagged day and the two neighbouring days.
  The 9 total water level detections are not drawn. Axis labels give the dates in the earlier layout form (22 April 1997).

No statistic of dependence between discharge and water level is computed or drawn.

Checks in the script: check_layout on the overview (legend boxes on land in a zone, no sea or data pixels, legend artists inside
their boxes, panel letter clear of data); a render comparison under every zoom sea label, the panel (b) legend and the panel (b)
letter (no data pixel, no data artist); no two texts of the figure overlap; the Bosphorus open on the smoothed zoom land;
export_figure file checks; script 83 on the new files.

Inputs (read only; paths from p2_config)
  OUTPUTS["OUTLETS_MASTER_V4"], OUTPUTS["MOUTH_SERIES_V2"] (det_* keys, meta), CACHE67 (station coordinates and surge_dmax),
  OUTPUTS["EXTRA_STATIONS"] (the two İzmit stations), OUTPUTS["COAST_CACHE_V1"] through p2_map_helpers.load_coast (mask and segments)
Outputs (never overwritten; the first free version number is taken)
  figures/figS_pairing_and_screen_v<k>.png (300 dpi), _v<k>.pdf (vector, land rasters at 300 dpi, Arial embedded, at most 2 MB),
  _v<k>_notes.md (factual content note, no caption); logs/86_p2_figS_pairing_and_screen.log; the script 83 report
  review/p2_fig_checks_figS_pairing_and_screen_v<k>.csv (or the next free _rN name) on the three new files unless --no-checker
Usage
  python code/86_p2_figS_pairing_and_screen.py [--figures DIR] [--no-checker] [--report PATH]
  --figures DIR   output folder (default figures/); a scratch folder for trial runs

Revisions
  11 September 2026, first version (figure v1): overview map only, continuous batlow 0 to 20 km clipped above, keys in the helper
    zones. Kept as code/_prev/86_p2_figS_pairing_and_screen_pre_v2_2026-09-11.py; figure v1 files kept unchanged.
  11 September 2026, this version (figure v2): review of v1 found (1) the colour bar label ran into the key text ("P2 station
    Distance (km)", "Within 25 km 0"), (2) the 0 to 20 km scale clipped the two İzmit distances (37.8 and 51.5 km) without a sign,
    (3) the connectors are shorter than the marker size at the country scale, so the joins were visible only at İzmit, (4) the
    panel (b) axis labels wrote the dates as 1997-04-22 against the earlier layout form dd month yyyy, (5) the strip key started at 37.05° E,
    west of the 37.6° E bound of the house rule, (6) the key did not show which connector is solid and which dashed. v2 adds the
    zoom windows with smoothed mask coastlines, the distance classes with a 25 km and more class, casings under the connectors, the
    rearranged keys inside the stricter strip, the date form, a square legend frame, and the text overlap, zoom label and strait
    checks.
  11 September 2026, figure fix round (figure v3; script of the v2 state in code/_prev/86_p2_figS_pairing_and_screen_pre_v3_2026-09-11.py):
    (1) the overview carries the even ticks 26 to 44° E as figure 1 (the 45° E label of v2 ended 1 px from the outer frame stroke),
    and every text is asserted clear of the frame stroke (p2_map_helpers.assert_clear_of_frame); (2) the marker key rows moved down to
    36.30, 35.92 and 35.54° N and the key box follows the measured text extents with 0.03 degree of clearance, asserted inside the
    strip (v2: the cap tops of Mouth and Within 25 km touched the key frame); (3) the grey points are keyed Qualifying station (v2:
    Within 25 km, the words figure 1 used for another station set) and the notes define both sets; (4) the P1 and P2 class markers
    have a white edge, so the dark 0 to 5 km and 5 to 10 km fills read; (5) the overview writes the Sea of Marmara in full, in two
    lines on Thracian land (the short form is gone from p2_map_helpers), asserted; (6) the land raster keeps the Bosphorus and
    Dardanelles open on the exported raster (p2_map_helpers fix round).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import json
import time
import argparse
from itertools import combinations

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here if os.path.basename(_here) == "code" else _P2 + "/code")

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import to_hex
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Polygon, PathPatch
from matplotlib.path import Path
from matplotlib.transforms import Bbox

import p2_config as C
import p2_figstyle as FS
import p2_map_helpers as MH

NAME = "figS_pairing_and_screen"
SCRIPT = "86_p2_figS_pairing_and_screen.py"
LOGFILE = C.LOGS + "/86_p2_figS_pairing_and_screen.log"
WINDOW_DAYS = 10               # days before and after each detected date in panel (b)
CMAP_NAME = "batlow"
KM_EDGES = (5.0, 10.0, 15.0, 20.0, 25.0)          # class edges (km); class 5 holds distances of 25 km and more
CLASS_TEXT = ("0 to 5 km", "5 to 10 km", "10 to 15 km", "15 to 20 km", "20 to 25 km", "25 km and more")
CLASS_POS = tuple(i / 5.0 for i in range(6))      # batlow positions of the six classes
KEY_CLASS = 1                  # class colour of the P1 and P2 key markers and key lines
BS = FS.sea_colour("Black Sea")    # the flagged stations all lie in the Black Sea
COL_MOUTH = dict(marker="o", s=13.0, facecolor="#ffffff", edgecolor="#000000", linewidth=0.5)
COL_P1 = dict(marker="s", s=9.0, edgecolor="#ffffff", linewidth=0.35)     # v3: white edge (v2 black), so the dark class fills read
COL_P2 = dict(marker="^", s=10.0, edgecolor="#ffffff", linewidth=0.35)
COL_Q = dict(marker="o", s=2.5, facecolor=FS.NEUTRALS["flagged"], edgecolor="none", linewidth=0.0)
COL_RING = dict(marker="o", s=40.0, facecolor="none", edgecolor="#000000", linewidth=0.8)
COL_PREV = dict(marker="x", s=12.0, facecolor="#000000", linewidth=0.6)      # unfilled marker: the face colour is its line colour
RING_KEY_S = 30.0
LW_P1, LW_P2, CASING, CASING_EXTRA = 0.8, 0.7, "#333333", 0.5
P2_DASH = (0, (2.2, 1.3))      # dash pattern in points, not scaled by the line width (casing and colour dashes coincide)
Z_CASING, Z_CONN, Z_PREVLINE, Z_Q, Z_MOUTH, Z_P1, Z_P2, Z_PREV, Z_RING, Z_LOCATOR = 2.75, 2.8, 2.85, 2.9, 3.2, 3.4, 3.45, 3.5, 3.6, 2.7
LOCATOR_COLOUR, LOCATOR_LW = FS.NEUTRALS["reference"], 0.45
MONTHS = ("January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December")
STRIP_LON = (37.6, 45.3)       # house rule of the batch: Syrian and Iraqi strip south of 36.55° N between 37.6° E and 45.3° E
OVERVIEW_XTICKS = tuple(np.arange(26.0, 44.0 + 1e-9, 2.0))   # v3: even degrees as figure 1; no label at the frame longitude 45° E
KEY_ROWS = (36.30, 35.92, 35.54)                             # v3: marker key rows (v2 36.330, 35.935, 35.540)
KEY_CLEAR_DEG = 0.03                                         # v3: key texts at least this far inside the marker key box (about 2 px)
QUAL_LABEL = "Qualifying station"                            # v3: key of the grey points (v2 Within 25 km)
QUAL_DEFINITION = ("the distinct stations of column p3_qualifying_stations of the 63 set B mouths: stations within 25 km of the mouth that pass the "
                   "pairing rule of spec 2.4 (same sea label, water path); figure 1 instead draws, with the key GTSM station, the stations of the "
                   "script 67 cache inside the map box, which lie within 25 km of any of the 77 mouths")
ZOOM_SMOOTH = dict(sigma_px=1.2, step_px=0.25, dp_deg=0.0006, min_px=6.0, margin_deg=0.03)   # Gaussian along the ring, in mask pixels of arc length
BOSPHORUS_BOX = (28.95, 29.20, 40.98, 41.25)      # (W, E, S, N): the only sea path from its southern to its northern edge is the strait
STRAIT_SUPERSAMPLE = 4

# layout (cm) at the two-column width
W_CM = FS.WIDTH_TWO_COL_CM
L_CM, R_CM = 1.15, 0.38        # left margin holds the zoom tick labels "40.8° N"; right margin half of "45° E"
T_CM, G1_CM, G2_CM, B_H_CM, BOT_CM = 0.15, 0.84, 0.62, 3.0, 0.92     # v3: bottom margin 0.92 cm (v2 0.85; the x labels of (b) reached the frame stroke band)
GZ_CM, GB_CM = 1.15, 0.30      # gap between the zoom windows (holds the right window's tick labels) and between the screen axes

# zoom windows; the Saros latitude span is derived so that both windows have the same height at their own latitude aspect
ZOOMS = [
    dict(key="saros", title="Gulf of Saros", hyriv=20600865, lon=(26.40, 27.10), lat_mid=40.55, xticks=(26.5, 26.7, 26.9), yticks=(40.4, 40.6),
         labels=[dict(name="Aegean Sea", variants=("Aegean Sea", "Aegean\nSea"), prefer=(26.55, 40.58), region=(26.40, 40.40, 26.90, 40.76)),
                 dict(name="Sea of Marmara", variants=("Sea of Marmara", "Sea of\nMarmara", "Marmara"), prefer=(26.95, 40.43), region=(26.60, 40.34, 27.10, 40.60))]),
    dict(key="izmit", title="İzmit Bay", hyriv=20597551, lon=(28.90, 30.10), lat=(40.62, 41.30), xticks=(29.0, 29.5, 30.0), yticks=(40.8, 41.0, 41.2),
         labels=[dict(name="Black Sea", variants=("Black Sea",), prefer=(29.80, 41.26), region=(28.90, 41.05, 30.10, 41.30)),
                 dict(name="Sea of Marmara", variants=("Sea of Marmara", "Sea of\nMarmara", "Marmara"), prefer=(29.10, 40.72), region=(28.90, 40.62, 29.60, 41.02))]),
]


def hav_km(lon1, lat1, lon2, lat2):
    """Haversine distance (km) with the project Earth diameter (p2_config.EARTH_DIAMETER_KM), for consistency logging only."""
    p1, p2 = np.radians(lat1), np.radians(lat2); dl = np.radians(lon2 - lon1)
    a = np.sin(0.5 * (p2 - p1)) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(0.5 * dl) ** 2
    return C.EARTH_DIAMETER_KM * np.arcsin(np.sqrt(a))


def km_class(km):
    """Distance class 0 to 5 of KM_EDGES (0 to 5 km is class 0, 25 km and more class 5)."""
    return np.digitize(np.asarray(km, dtype=np.float64), KM_EDGES)


def class_colours():
    cm_ = FS.cmap(CMAP_NAME)
    return [to_hex(cm_(p)) for p in CLASS_POS]


def journal_date(iso):
    y, m, d = (int(v) for v in iso.split("-"))
    return "%d %s %d" % (d, MONTHS[m - 1], y)


def load_inputs(log):
    """Master v4 set B rows, station coordinates (379 cached plus the 2 extra), the det_* screen records and the surge windows."""
    import pandas as pd
    p_master = C.OUTPUTS["OUTLETS_MASTER_V4"]; p_series = C.OUTPUTS["MOUTH_SERIES_V2"]; p_c67 = C.CACHE67; p_extra = C.OUTPUTS["EXTRA_STATIONS"]
    for p in (p_master, p_series, p_c67, p_extra):
        if not os.path.exists(p):
            raise FileNotFoundError(p)
    d = pd.read_csv(p_master)
    b = d[d["set_b"] == 1].copy()
    assert len(d) == 77 and len(b) == 63, (len(d), len(b))
    c67 = np.load(p_c67, allow_pickle=True); ex = np.load(p_extra, allow_pickle=True)
    st_lon = {int(s): float(x) for s, x in zip(c67["station_index"], c67["lon"])}
    st_lat = {int(s): float(y) for s, y in zip(c67["station_index"], c67["lat"])}
    for s, x, y in zip(ex["station_index"], ex["lon"], ex["lat"]):
        st_lon[int(s)] = float(x); st_lat[int(s)] = float(y)
    dmax = 0.0
    for _, r in b.iterrows():
        s1 = int(r["p1_station"]); dmax = max(dmax, abs(st_lon[s1] - float(r["p1_lon"])), abs(st_lat[s1] - float(r["p1_lat"])))
        assert int(r["p2_station"]) in st_lon, "P2 station %d not in the caches" % int(r["p2_station"])
    assert dmax < 0.002, "P1 coordinates of the master differ from the caches by %.4f degree" % dmax
    q = set()
    for s in b["p3_qualifying_stations"].dropna():
        q |= {int(t) for t in str(s).split(";") if t.strip()}
    missing = [s for s in q if s not in st_lon]
    assert not missing, "qualifying stations missing from the caches: %s" % missing[:5]
    rep = b[b["p1_equals_cache67_nearest"] == 0]
    assert sorted(int(h) for h in rep["hyriv"]) == [20597551, 20600865], list(rep["hyriv"])
    z = np.load(p_series, allow_pickle=True)
    meta = json.loads(str(z["meta"]))
    det = [dict(variable=str(z["det_variable"][i]), station=int(z["det_station"][i]), date=str(z["det_date"][i]), value=float(z["det_value_m"][i]),
                p99=float(z["det_p99_m"][i]), prev=float(z["det_prev_m"][i]), nxt=float(z["det_next_m"][i])) for i in range(len(z["det_station"]))]
    det_dates = [str(x) for x in z["detected_dates"]]
    assert det_dates == list(C.SPIKE_DATES), det_dates
    rule = meta["spec_rules"]["3.1"]
    m1 = re.search(r"max\((\d+(?:\.\d+)?) p99_s, (\d+(?:\.\d+)?) m\)", rule); m2 = re.search(r"< (\d+(?:\.\d+)?) p99_s", rule)
    assert m1 and m2, rule
    factor, floor_m, nb_factor = float(m1.group(1)), float(m1.group(2)), float(m2.group(1))
    log("screen rule (series v2 meta, spec_rules 3.1): x > max(%g p99, %g m), neighbours < %g p99" % (factor, floor_m, nb_factor))
    dates = c67["dates"]; sd = c67["surge_dmax"]; idx = {int(s): i for i, s in enumerate(c67["station_index"])}
    windows = {}
    for dt in det_dates:
        k = int(np.searchsorted(dates, np.datetime64(dt))); assert str(dates[k]) == dt
        recs = sorted([r for r in det if r["variable"] == "surge_dmax" and r["date"] == dt], key=lambda r: st_lon[r["station"]])
        series = []
        for r in recs:
            col = sd[k - WINDOW_DAYS:k + WINDOW_DAYS + 1, idx[r["station"]]].astype(np.float64)
            assert abs(float(sd[k, idx[r["station"]]]) - r["value"]) < 5e-4, (r, float(sd[k, idx[r["station"]]]))
            assert abs(float(sd[k - 1, idx[r["station"]]]) - r["prev"]) < 5e-4 and abs(float(sd[k + 1, idx[r["station"]]]) - r["nxt"]) < 5e-4, r
            r = dict(r, lon=st_lon[r["station"]], lat=st_lat[r["station"]], threshold=max(factor * r["p99"], floor_m), series=col)
            series.append(r)
        windows[dt] = dict(k=k, records=series, x=np.arange(-WINDOW_DAYS, WINDOW_DAYS + 1))
        other = np.concatenate([np.delete(r["series"], WINDOW_DAYS) for r in series])
        log("window %s: %d flagged stations (surge), values %.3f to %.3f m, p99 %.3f to %.3f m, thresholds %.3f to %.3f m, other days %.3f to %.3f m" % (
            dt, len(series), min(r["value"] for r in series), max(r["value"] for r in series), min(r["p99"] for r in series), max(r["p99"] for r in series),
            min(r["threshold"] for r in series), max(r["threshold"] for r in series), float(np.nanmin(other)), float(np.nanmax(other))))
    n_twl = sum(1 for r in det if r["variable"] == "twl_dmax")
    return dict(master=d, setb=b, st_lon=st_lon, st_lat=st_lat, qual=sorted(q), repaired=rep, det=det, det_dates=det_dates, windows=windows,
                rule=dict(factor=factor, floor_m=floor_m, neighbour_factor=nb_factor, text=rule), n_twl=n_twl,
                files=[p_master, p_series, p_c67, p_extra])


def pairing_geometry(D):
    """Coordinates, distances and classes of the set B pairing (shared by the overview and the zoom windows)."""
    b = D["setb"]; st_lon, st_lat = D["st_lon"], D["st_lat"]
    g = dict(mx=b["lon_mouth"].to_numpy(float), my=b["lat_mouth"].to_numpy(float),
             p1x=np.array([st_lon[int(s)] for s in b["p1_station"]]), p1y=np.array([st_lat[int(s)] for s in b["p1_station"]]),
             p2x=np.array([st_lon[int(s)] for s in b["p2_station"]]), p2y=np.array([st_lat[int(s)] for s in b["p2_station"]]),
             km1=b["p1_km"].to_numpy(float), km2=b["p2_km"].to_numpy(float),
             qx=np.array([st_lon[s] for s in D["qual"]]), qy=np.array([st_lat[s] for s in D["qual"]]))
    g["c1"] = km_class(g["km1"]); g["c2"] = km_class(g["km2"])
    prev = []
    for _, r in D["repaired"].iterrows():
        s0 = int(r["cache67_nearest_station"])
        prev.append(dict(hyriv=int(r["hyriv"]), mx=float(r["lon_mouth"]), my=float(r["lat_mouth"]), station=s0, x=st_lon[s0], y=st_lat[s0], km=float(r["cache67_nearest_km"]),
                         p1=int(r["p1_station"]), p1_km=float(r["p1_km"]), p2=int(r["p2_station"]), p2_km=float(r["p2_km"])))
    g["prev"] = prev
    return g


def draw_pairing_layers(ax, g, cols):
    """Connectors (casing, then class colour), qualifying stations, previous links, mouths, stations, crosses and rings (data artists)."""
    ccol = np.array(cols)
    s1 = [[(x0, y0), (x1, y1)] for x0, y0, x1, y1 in zip(g["mx"], g["my"], g["p1x"], g["p1y"])]
    s2 = [[(x0, y0), (x1, y1)] for x0, y0, x1, y1 in zip(g["mx"], g["my"], g["p2x"], g["p2y"])]
    with plt.rc_context({"lines.scale_dashes": False}):
        ax.add_collection(LineCollection(s1, colors=CASING, linewidths=LW_P1 + CASING_EXTRA, zorder=Z_CASING, capstyle="butt"))
        ax.add_collection(LineCollection(s2, colors=CASING, linewidths=LW_P2 + CASING_EXTRA, zorder=Z_CASING, linestyles=[P2_DASH], capstyle="butt"))
        ax.add_collection(LineCollection(s1, colors=list(ccol[g["c1"]]), linewidths=LW_P1, zorder=Z_CONN, capstyle="butt"))
        ax.add_collection(LineCollection(s2, colors=list(ccol[g["c2"]]), linewidths=LW_P2, zorder=Z_CONN, linestyles=[P2_DASH], capstyle="butt"))
    ax.scatter(g["qx"], g["qy"], zorder=Z_Q, **COL_Q)
    for p in g["prev"]:
        ax.plot([p["mx"], p["x"]], [p["my"], p["y"]], color="#000000", linewidth=0.6, linestyle=":", zorder=Z_PREVLINE)
    ax.scatter(g["mx"], g["my"], zorder=Z_MOUTH, **COL_MOUTH)
    ax.scatter(g["p1x"], g["p1y"], c=list(ccol[g["c1"]]), zorder=Z_P1, **COL_P1)
    ax.scatter(g["p2x"], g["p2y"], c=list(ccol[g["c2"]]), zorder=Z_P2, **COL_P2)
    ax.scatter([p["x"] for p in g["prev"]], [p["y"] for p in g["prev"]], zorder=Z_PREV, **COL_PREV)
    ax.scatter([p["mx"] for p in g["prev"]], [p["my"] for p in g["prev"]], zorder=Z_RING, **COL_RING)


def avoid_points(g, step_deg):
    """(x, y, radius in points) of every data mark, with the connector and previous lines sampled every step_deg."""
    pts = [(g["mx"], g["my"], 0.5 * np.sqrt(COL_MOUTH["s"])), (g["p1x"], g["p1y"], 0.5 * np.sqrt(COL_P1["s"]) * 1.2), (g["p2x"], g["p2y"], 0.5 * np.sqrt(COL_P2["s"]) * 1.2),
           (g["qx"], g["qy"], 0.5 * np.sqrt(COL_Q["s"])), (np.array([p["x"] for p in g["prev"]]), np.array([p["y"] for p in g["prev"]]), 0.5 * np.sqrt(COL_PREV["s"])),
           (np.array([p["mx"] for p in g["prev"]]), np.array([p["my"] for p in g["prev"]]), 0.5 * np.sqrt(COL_RING["s"]))]
    segs = [(g["mx"][i], g["my"][i], g["p1x"][i], g["p1y"][i]) for i in range(len(g["mx"]))] + [(g["mx"][i], g["my"][i], g["p2x"][i], g["p2y"][i]) for i in range(len(g["mx"]))]
    segs += [(p["mx"], p["my"], p["x"], p["y"]) for p in g["prev"]]
    lx, ly = [], []
    for x0, y0, x1, y1 in segs:
        n = max(2, int(np.ceil(np.hypot(x1 - x0, y1 - y0) / step_deg)) + 1)
        lx.append(np.linspace(x0, x1, n)); ly.append(np.linspace(y0, y1, n))
    pts.append((np.concatenate(lx), np.concatenate(ly), 0.5 * (LW_P1 + CASING_EXTRA) + 0.2))
    X = np.concatenate([p[0] for p in pts]); Y = np.concatenate([p[1] for p in pts])
    R = np.concatenate([np.full(len(p[0]), p[2]) for p in pts])
    return X, Y, R


def strict_zones(box):
    """Helper legend zones clipped to the box, with the Syrian and Iraqi strip restricted to STRIP_LON."""
    z = dict(MH.legend_zones(box))
    x0, y0, x1, y1 = z["syria_iraq_strip"]
    z["syria_iraq_strip"] = (max(x0, STRIP_LON[0]), y0, min(x1, STRIP_LON[1], box[1]), y1)
    return z


def draw_keys(fig, ax, cols, zones, log):
    """Marker key in the Syrian and Iraqi strip (three rows, two columns, line samples before the P1, P2 and previous markers) and the
    distance class scale in the Georgian zone north of the border. Positions follow the measured text extents; returns dict(boxes, info)."""
    tb = lambda t: MH._text_box_deg(fig, ax, t)
    boxes, info = {}, {}
    # ---- Syrian and Iraqi strip
    zx0, zy0, zx1, zy1 = zones["syria_iraq_strip"]
    rows = KEY_ROWS
    x_box0 = zx0 + 0.03
    m1 = x_box0 + 0.52; dx = 0.24; seg = (0.44, 0.11)          # marker centre, text offset, line sample from m - 0.44 to m - 0.11
    t1 = []
    MH.key_marker(ax, m1, rows[0], dict(COL_MOUTH)); t1.append(MH.key_text(ax, m1 + dx, rows[0], "Mouth"))
    with plt.rc_context({"lines.scale_dashes": False}):
        for la, lw, ls in ((rows[1], LW_P1, "-"), (rows[2], LW_P2, P2_DASH)):
            MH.key_line(ax, m1 - seg[0], m1 - seg[1], la, CASING, lw + CASING_EXTRA, ls=ls).set_solid_capstyle("butt")
            ln = MH.key_line(ax, m1 - seg[0], m1 - seg[1], la, cols[KEY_CLASS], lw, ls=ls); ln.set_zorder(MH.Z_KEY + 1.05); ln.set_solid_capstyle("butt")
    MH.key_marker(ax, m1, rows[1], dict(COL_P1, facecolor=cols[KEY_CLASS]), zorder=MH.Z_KEY + 1.2); t1.append(MH.key_text(ax, m1 + dx, rows[1], "P1 station"))
    MH.key_marker(ax, m1, rows[2], dict(COL_P2, facecolor=cols[KEY_CLASS]), zorder=MH.Z_KEY + 1.2); t1.append(MH.key_text(ax, m1 + dx, rows[2], "P2 station"))
    right1 = max(tb(t)[2] for t in t1)
    m2 = right1 + 0.66
    t2 = []
    MH.key_marker(ax, m2, rows[0], dict(COL_Q)); t2.append(MH.key_text(ax, m2 + dx, rows[0], QUAL_LABEL))
    MH.key_marker(ax, m2, rows[1], dict(COL_MOUTH)); MH.key_marker(ax, m2, rows[1], dict(COL_RING, s=RING_KEY_S))
    t2.append(MH.key_text(ax, m2 + 0.30, rows[1], "Re-paired mouth"))
    MH.key_line(ax, m2 - seg[0], m2 - seg[1], rows[2], "#000000", 0.6, ls=":"); MH.key_marker(ax, m2, rows[2], dict(COL_PREV))
    t2.append(MH.key_text(ax, m2 + dx, rows[2], "Previous station"))
    right2 = max(tb(t)[2] for t in t2)
    lat_lo = min(tb(t)[1] for t in t1 + t2); lat_hi = max(tb(t)[3] for t in t1 + t2)
    x_box1 = right2 + 0.16
    assert x_box1 <= zx1 - 0.02, "marker key wider than the strip: right edge %.2f against %.2f" % (x_box1, zx1)
    assert m2 - seg[0] >= right1 + 0.12, "previous station line sample meets the first column"
    y_box0 = lat_lo - KEY_CLEAR_DEG; y_box1 = lat_hi + KEY_CLEAR_DEG                  # v3: the box follows the texts (v2 capped the top at the zone edge)
    assert y_box0 >= zy0 + 0.004 and y_box1 <= zy1, "marker key box %.3f to %.3f° N leaves the strip %.2f to %.2f° N" % (y_box0, y_box1, zy0, zy1)
    assert x_box0 >= STRIP_LON[0], "marker key starts west of %.1f° E" % STRIP_LON[0]
    boxes["pairing_key"] = MH.deg_box(ax, x_box0, y_box0, x_box1, y_box1)
    info["pairing_key"] = dict(texts=[t.get_text() for t in t1 + t2])
    log("marker key: columns at %.2f and %.2f E, text right edges %.2f and %.2f E, box %s (strip %s)" % (
        m1, m2, right1, right2, tuple(round(float(v), 3) for v in boxes["pairing_key"]), tuple(round(float(v), 2) for v in (zx0, zy0, zx1, zy1))))
    # ---- Georgian zone north of the border: distance classes
    gx0, gy0, gx1, gy1 = zones["georgia_north_of_border"]
    g_rows = (42.405, 41.990)
    bx0, bx1 = gx0 + 0.03, gx1 - 0.03
    cx = 0.5 * (bx0 + bx1)
    t_lab = MH.key_text(ax, cx, g_rows[0], "Distance (km)", ha="center")
    t0 = MH.key_text(ax, cx, g_rows[1], "0", ha="right"); t25 = MH.key_text(ax, cx, g_rows[1], "25", ha="left")
    w0 = tb(t0)[2] - tb(t0)[0]; w25 = tb(t25)[2] - tb(t25)[0]
    sw, sh, tri_w, gap, gap2 = 0.27, 0.16, 0.24, 0.05, 0.10
    total = w0 + gap + 5 * sw + gap + w25 + gap2 + tri_w
    x = cx - 0.5 * total
    t0.set_position((x + w0, g_rows[1])); bar0 = x + w0 + gap
    for i in range(5):
        ax.add_patch(Rectangle((bar0 + i * sw, g_rows[1] - 0.5 * sh), sw, sh, facecolor=cols[i], edgecolor="none", linewidth=0.0, zorder=MH.Z_KEY + 1, gid=MH.GID_LEGEND))
    ax.add_patch(Rectangle((bar0, g_rows[1] - 0.5 * sh), 5 * sw, sh, fill=False, edgecolor="black", linewidth=0.5, zorder=MH.Z_KEY + 1.1, gid=MH.GID_LEGEND))
    t25.set_position((bar0 + 5 * sw + gap, g_rows[1]))
    tri0 = bar0 + 5 * sw + gap + w25 + gap2
    ax.add_patch(Polygon([(tri0, g_rows[1] - 0.5 * sh), (tri0 + tri_w, g_rows[1]), (tri0, g_rows[1] + 0.5 * sh)], closed=True, facecolor=cols[5], edgecolor="black",
                         linewidth=0.5, zorder=MH.Z_KEY + 1.1, gid=MH.GID_LEGEND))
    gtexts = [t_lab, t0, t25]
    g_lo = min(min(tb(t)[1] for t in gtexts), g_rows[1] - 0.5 * sh); g_hi = max(tb(t)[3] for t in gtexts)
    g_left = min(min(tb(t)[0] for t in gtexts), bar0); g_right = max(max(tb(t)[2] for t in gtexts), tri0 + tri_w)
    assert g_left >= bx0 + 0.02 and g_right <= bx1 - 0.02, "distance scale wider than the Georgian zone: %.2f to %.2f" % (g_left, g_right)
    gy_box0 = max(gy0 + 0.02, g_lo - 0.03); gy_box1 = min(gy1 - 0.02, g_hi + 0.03)
    boxes["distance_key"] = MH.deg_box(ax, bx0, gy_box0, bx1, gy_box1)
    info["distance_key"] = dict(texts=[t.get_text() for t in gtexts])
    log("distance key: label %.2f to %.2f E, swatches %.2f to %.2f E, triangle %.2f to %.2f E, box %s" % (
        tb(t_lab)[0], tb(t_lab)[2], bar0, bar0 + 5 * sw, tri0, tri0 + tri_w, tuple(round(float(v), 3) for v in boxes["distance_key"])))
    return dict(boxes=boxes, info=info)


def _smooth_ring(r, px_deg):
    """Closed ring (n x 2, no repeated end vertex) resampled every ZOOM_SMOOTH['step_px'] mask pixels of arc length and smoothed by a
    periodic Gaussian of ZOOM_SMOOTH['sigma_px'] mask pixels (capped at a sixth of the ring length for small islets)."""
    closed = np.vstack([r, r[:1]])
    seg = np.hypot(*np.diff(closed, axis=0).T); s = np.r_[0.0, np.cumsum(seg)]; L = float(s[-1])
    n = max(12, int(np.ceil(L / (ZOOM_SMOOTH["step_px"] * px_deg))))
    su = np.linspace(0.0, L, n, endpoint=False)
    x = np.interp(su, s, closed[:, 0]); y = np.interp(su, s, closed[:, 1])
    sig = min(ZOOM_SMOOTH["sigma_px"] * px_deg / (L / n), n / 6.0)
    h = max(1, int(np.ceil(3.0 * sig)))
    k = np.exp(-0.5 * (np.arange(-h, h + 1) / sig) ** 2); k /= k.sum()
    xs = np.convolve(np.r_[x[-h:], x, x[:h]], k, mode="valid"); ys = np.convolve(np.r_[y[-h:], y, y[:h]], k, mode="valid")
    return np.column_stack([xs, ys])


def _max_nearest(a, b, chunk=512):
    """Largest distance from a vertex of a to the nearest point of b (same units)."""
    out = 0.0
    for i in range(0, len(a), chunk):
        d = np.hypot(a[i:i + chunk, None, 0] - b[None, :, 0], a[i:i + chunk, None, 1] - b[None, :, 1])
        out = max(out, float(d.min(axis=1).max()))
    return out


def _ring_area(r):
    x, y = r[:, 0], r[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def zoom_land(coast, box):
    """Smoothed land polygons of the mask inside box plus a margin: contourpy filled 0.5 contour (outer boundaries with their holes),
    islets and holes under ZOOM_SMOOTH['min_px'] mask pixels dropped, every ring smoothed (Gaussian along the arc) and simplified (Douglas-Peucker)."""
    import contourpy
    W, E, S, N = box; m = ZOOM_SMOOTH["margin_deg"]
    glat, glon, land = coast["glat"], coast["glon"], coast["land"]
    iy = np.flatnonzero((glat >= S - m) & (glat <= N + m)); ix = np.flatnonzero((glon >= W - m) & (glon <= E + m))
    la, lo = glat[iy[0]:iy[-1] + 1], glon[ix[0]:ix[-1] + 1]
    sub = land[iy[0]:iy[-1] + 1, ix[0]:ix[-1] + 1]
    px_area = abs(float((lo[1] - lo[0]) * (la[1] - la[0])))
    gen = contourpy.contour_generator(lo, la, sub.astype(np.float64), fill_type=contourpy.FillType.OuterCode)
    pts_list, codes_list = gen.filled(0.5, 1.5)
    polys, n_islets, n_holes, n_raw_v, shift = [], 0, 0, 0, 0.0
    px_deg = float(lo[1] - lo[0])
    for pts, codes in zip(pts_list, codes_list):
        st = np.flatnonzero(codes == 1)
        rings = []
        for a, b_ in zip(st, list(st[1:]) + [len(pts)]):
            r = pts[a:b_]
            rings.append(r[:-1] if np.allclose(r[0], r[-1]) else r)
        n_raw_v += int(sum(len(r) for r in rings))
        if abs(_ring_area(rings[0])) / px_area < ZOOM_SMOOTH["min_px"]:
            n_islets += 1; continue
        kept = [rings[0]]
        for h in rings[1:]:
            if abs(_ring_area(h)) / px_area < ZOOM_SMOOTH["min_px"]:
                n_holes += 1
            else:
                kept.append(h)
        sm = []
        for r in kept:
            r2 = _smooth_ring(r, px_deg)
            shift = max(shift, _max_nearest(r, r2) / px_deg)
            r3 = MH.simplify_dp(np.vstack([r2, r2[:1]]), ZOOM_SMOOTH["dp_deg"])[:-1]
            sm.append(r3)
        polys.append(sm)
    return dict(polys=polys, n_islets_dropped=n_islets, n_holes_dropped=n_holes, n_rings=int(sum(len(p) for p in polys)), max_shift_px=round(shift, 3),
                n_vertices=int(sum(len(r) for p in polys for r in p)), n_raw_vertices=n_raw_v, mask_px=(int(sub.shape[1]), int(sub.shape[0])))


def strait_open(polys, box, supersample=STRAIT_SUPERSAMPLE, step=None):
    """True when the sea of the smoothed land (even-odd parity of all rings on a grid at 1/supersample of the mask pixel) connects the
    southern and northern edges of box through 4-neighbour steps."""
    W, E, S, N = box
    gx = np.arange(W, E, step / supersample); gy = np.arange(S, N, step / supersample)
    XX, YY = np.meshgrid(gx, gy); P = np.column_stack([XX.ravel(), YY.ravel()])
    parity = np.zeros(len(P), bool)
    for poly in polys:
        for r in poly:
            if r[:, 0].max() < W or r[:, 0].min() > E or r[:, 1].max() < S or r[:, 1].min() > N:
                continue
            parity ^= Path(r).contains_points(P)
    sea = ~parity.reshape(XX.shape)
    reach = np.zeros_like(sea); reach[0] = sea[0]
    while True:
        g = reach.copy(); g[1:] |= reach[:-1]; g[:-1] |= reach[1:]; g[:, 1:] |= reach[:, :-1]; g[:, :-1] |= reach[:, 1:]; g &= sea
        if (g == reach).all():
            break
        reach = g
    widths = [int(sea[i].sum()) for i in range(sea.shape[0]) if sea[i].any()]
    return bool(reach[-1].any()), (min(widths) / supersample if widths else 0.0)


def draw_zoom_basemap(ax, coast, win, log):
    """Sea face, smoothed land fill (rasterised) and its outline (vector), ticks, local aspect, boxed axes and title."""
    W, E, S, N = win["box"]
    ax.set_facecolor(FS.NEUTRALS["sea"])
    Lz = zoom_land(coast, win["box"])
    verts, codes, outlines = [], [], []
    for poly in Lz["polys"]:
        for r in poly:
            verts.append(np.vstack([r, r[:1]])); codes.append(np.r_[Path.MOVETO, np.full(len(r) - 1, Path.LINETO), Path.CLOSEPOLY])
            outlines.append(np.vstack([r, r[:1]]))
    fill = PathPatch(Path(np.vstack(verts), np.concatenate(codes).astype(np.uint8)), facecolor=FS.NEUTRALS["land"], edgecolor="none", linewidth=0.0, zorder=MH.Z_LAND, gid=MH.GID_BASEMAP)
    fill.set_rasterized(True)
    ax.add_patch(fill)
    ax.add_collection(LineCollection(outlines, colors=FS.NEUTRALS["coast"], linewidths=0.45, zorder=MH.Z_COAST, capstyle="round", joinstyle="round", gid=MH.GID_BASEMAP))
    ax.set_xlim(W, E); ax.set_ylim(S, N); ax.set_aspect(win["aspect"])
    ax.xaxis.set_major_formatter(FS.deg_formatter("x")); ax.yaxis.set_major_formatter(FS.deg_formatter("y"))
    ax.set_xticks(list(win["xticks"])); ax.set_yticks(list(win["yticks"]))
    ax.tick_params(labelsize=FS.FS_BASE, length=2.5, pad=1.5)
    MH.box_panel(ax)
    ax.set_title(win["title"], loc="left", fontsize=FS.FS_BASE, pad=2.5)
    res = dict(mask_px=Lz["mask_px"], rings=Lz["n_rings"], vertices=Lz["n_vertices"], raw_contour_vertices=Lz["n_raw_vertices"], islets_dropped=Lz["n_islets_dropped"],
               holes_dropped=Lz["n_holes_dropped"], max_shift_px=Lz["max_shift_px"])
    bw, be, bs, bn = BOSPHORUS_BOX
    if W <= bw and E >= be and S <= bs and N >= bn:
        step = float(coast["glon"][1] - coast["glon"][0])
        ok, wmin = strait_open(Lz["polys"], BOSPHORUS_BOX, step=step)
        res["bosphorus_open_smoothed"] = ok; res["bosphorus_narrowest_row_px"] = wmin
        assert ok, "Bosphorus closed on the smoothed zoom land"
    log("zoom %s land: mask %s px, %d rings with %s vertices (raw contour %s), islets dropped %d, holes dropped %d, largest shift of the smoothed outline %.2f mask px%s" % (
        win["key"], Lz["mask_px"], Lz["n_rings"], FS.fmt_thousands(Lz["n_vertices"]), FS.fmt_thousands(Lz["n_raw_vertices"]), Lz["n_islets_dropped"], Lz["n_holes_dropped"], Lz["max_shift_px"],
        ("; Bosphorus open on the smoothed land (narrowest sea row %.2f mask px at 1/%d px sampling)" % (res["bosphorus_narrowest_row_px"], STRAIT_SUPERSAMPLE)) if "bosphorus_open_smoothed" in res else ""))
    return res


def place_zoom_label(fig, ax, coast, spec, X, Y, R, win, log, clear_pt=1.5, edge_pt=2.0, sea_min=0.995, step=0.005):
    """Sea name in a zoom window: the first text form whose box covers sea pixels of the mask (fraction at least sea_min), stays edge_pt
    inside the frame and keeps clear_pt from every data mark (marker radius added); candidates sorted by display distance from the
    preferred point."""
    W, E, S, N = win["box"]
    ren = fig.canvas.get_renderer(); ax.apply_aspect()
    px_pt = fig.dpi / 72.0
    P = ax.transData.transform(np.column_stack([X, Y]))
    for text in spec["variants"]:
        t = ax.text(spec["prefer"][0], spec["prefer"][1], text, ha="center", va="center", fontsize=FS.FS_LEGEND, color=FS.NEUTRALS["sea_text"],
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
            x0, x1, y0, y1 = dx_ - hw_px, dx_ + hw_px, dy_ - hh_px, dy_ + hh_px
            if x0 < frame.x0 + edge_pt * px_pt or x1 > frame.x1 - edge_pt * px_pt or y0 < frame.y0 + edge_pt * px_pt or y1 > frame.y1 - edge_pt * px_pt:
                continue
            (lo_x, lo_y), (hi_x, hi_y) = ax.transData.inverted().transform([[x0, y0], [x1, y1]])
            sf = MH.mask_fraction(coast, lo_x, lo_y, hi_x, hi_y, "sea")
            if not np.isfinite(sf) or sf < sea_min:
                continue
            ddx = np.clip(np.maximum(x0 - P[:, 0], P[:, 0] - x1), 0, None); ddy = np.clip(np.maximum(y0 - P[:, 1], P[:, 1] - y1), 0, None)
            if np.any(np.hypot(ddx, ddy) < (R + clear_pt) * px_pt):
                continue
            t.set_position(tuple(cands[j]))
            out = dict(placed=True, text=text.replace("\n", " "), lon=float(cands[j][0]), lat=float(cands[j][1]), on_land=False, sea_fraction=float(sf),
                       box=(float(lo_x), float(lo_y), float(hi_x), float(hi_y)), moved=bool(j != len(cands) - 1), artist=t)
            log("zoom %s, sea label %s: %s at %.3f E %.3f N (sea fraction %.3f)" % (win["key"], spec["name"], out["text"], out["lon"], out["lat"], sf))
            return out
        t.remove()
    log("zoom %s, sea label %s: not placed" % (win["key"], spec["name"]))
    return dict(placed=False, text=None, on_land=False)


def draw_screen(fig, axes, D, log):
    """Panel (b): one sub-axis per detected date; returns dict(ylim, annotations, legend)."""
    dates = D["det_dates"]; wins = D["windows"]
    allv = np.concatenate([np.concatenate([r["series"] for r in wins[dt]["records"]]) for dt in dates])
    ymin = min(-0.15, float(np.floor(np.nanmin(allv) * 10) / 10) - 0.05); ymax = 2.5
    assert float(np.nanmax(allv)) < ymax, float(np.nanmax(allv))
    ann = {}
    for j, (ax, dt) in enumerate(zip(axes, dates)):
        w = wins[dt]; x = w["x"]
        for r in w["records"]:
            ax.plot([x[0], x[-1]], [r["p99"], r["p99"]], color=FS.NEUTRALS["reference"], linewidth=0.35, linestyle="--", alpha=0.7, zorder=2.4)
            ax.plot([x[0], x[-1]], [r["threshold"], r["threshold"]], color=FS.NEUTRALS["reference"], linewidth=0.35, linestyle=":", alpha=0.7, zorder=2.4)
        for r in w["records"]:
            ax.plot(x, r["series"], color=BS, linewidth=0.6, alpha=0.85, zorder=3.0, solid_capstyle="round")
        ax.scatter([0.0] * len(w["records"]), [r["value"] for r in w["records"]], marker="o", s=14.0, facecolor="#ffffff", edgecolor="#000000", linewidth=0.7, zorder=4.0)
        top = max(w["records"], key=lambda r: r["value"])
        txt = "%.2f m\n%s, %s" % (top["value"], FS.deg_label(round(top["lon"], 2), "x"), FS.deg_label(round(top["lat"], 2), "y"))
        ax.text(0.7, top["value"], txt, ha="left", va="center", fontsize=FS.FS_LEGEND, linespacing=1.05, zorder=4.1)
        ann[dt] = dict(station=top["station"], value=top["value"], lon=top["lon"], lat=top["lat"], text=txt.replace("\n", " / "))
        ax.set_xlim(-WINDOW_DAYS - 0.6, WINDOW_DAYS + 0.6); ax.set_ylim(ymin, ymax)
        ax.set_xticks([-10, -5, 0, 5, 10]); ax.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
        ax.set_xlabel("Days from %s" % journal_date(dt))
        ax.tick_params(labelsize=FS.FS_BASE)
        if j == 0:
            ax.set_ylabel("Surge daily maximum (m)")
        else:
            ax.tick_params(labelleft=False)
        MH.box_panel(ax)
    MH.panel_letter(axes[0], "(b)")
    handles = [Line2D([], [], color=BS, linewidth=0.6, label="Flagged station"),
               Line2D([], [], marker="o", markersize=np.sqrt(14.0), markerfacecolor="#ffffff", markeredgecolor="#000000", markeredgewidth=0.7, linestyle="none", label="Flagged value"),
               Line2D([], [], color=FS.NEUTRALS["reference"], linewidth=0.4, linestyle="--", label="Station p99"),
               Line2D([], [], color=FS.NEUTRALS["reference"], linewidth=0.4, linestyle=":", label="Screen threshold")]
    leg = axes[0].legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 0.975), fontsize=FS.FS_LEGEND, handlelength=1.8, borderaxespad=0.0, fancybox=False)
    leg.set_gid(MH.GID_LEGEND); leg.set_zorder(MH.Z_KEY)
    log("panel (b): y range %.2f to %.2f m, x labels %s, annotations %s" % (ymin, ymax, [a.get_xlabel() for a in axes], {k: v["text"] for k, v in ann.items()}))
    return dict(ylim=(ymin, ymax), annotations=ann, legend=leg)


def check_items(fig, ax, items, where, log):
    """Render comparison under each item (name, artist): the pixels under the item box must not change when the data artists of ax
    are hidden, and no data artist of ax may meet the box (p2_map_helpers.data_hits)."""
    _, legend, letter, data = MH._classify(ax)
    vis = {id(a): a.get_visible() for a in data}
    try:
        for a in data:
            a.set_visible(False)
        B = MH._render(fig)
    finally:
        for a in data:
            a.set_visible(vis[id(a)])
    Dr = MH._render(fig)
    ren = fig.canvas.get_renderer(); H = fig.canvas.get_width_height()[1]
    out = {}; ok_all = True
    for name, a in items:
        bp = a.get_bbox_patch() if hasattr(a, "get_bbox_patch") else None
        bb = bp.get_window_extent(ren) if bp is not None else a.get_window_extent(ren)
        rs = slice(max(int(np.floor(H - bb.y1)) - 1, 0), int(np.ceil(H - bb.y0)) + 1); cs = slice(max(int(np.floor(bb.x0)) - 1, 0), int(np.ceil(bb.x1)) + 1)
        n_data = int(np.any(B[rs, cs] != Dr[rs, cs], axis=-1).sum()); hits = MH.data_hits(ax, bb, pad=1.0)
        ok = (n_data == 0) and (hits == 0); ok_all &= ok
        out["%s (%s)" % (name, where)] = dict(n_data_px=n_data, n_data_hits=hits, ok=bool(ok))
        log("%s %s: data px %d, data hits %d -> %s" % (where, name, n_data, hits, "ok" if ok else "NOT OK"))
    return dict(items=out, ok=bool(ok_all))


def check_text_overlaps(fig, log):
    """No two drawn texts of the figure overlap (ink boxes: 12 % of the height trimmed top and bottom, 0.5 px left and right)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    items = []
    for t in MH.live_texts(fig):
        bp = t.get_bbox_patch()
        e = bp.get_window_extent(ren) if bp is not None else t.get_window_extent(ren)
        dy = 0.12 * e.height
        items.append((t.get_text().replace("\n", " / "), Bbox([[e.x0 + 0.5, e.y0 + dy], [e.x1 - 0.5, e.y1 - dy]])))
    over = [(a, b) for (a, ea), (b, eb) in combinations(items, 2) if ea.overlaps(eb)]
    log("text overlap check: %d texts, %d overlapping pairs%s" % (len(items), len(over), (": %s" % over[:6]) if over else ""))
    return dict(n_texts=len(items), n_overlaps=len(over), overlaps=over[:12], ok=not over)


def cvd_of_classes(cols, log):
    """p2_cvd categorical report of the six class colours (every pair, under the three simulated deficiencies)."""
    try:
        import p2_cvd
        r = p2_cvd.categorical_report({CLASS_TEXT[i]: c for i, c in enumerate(cols)})
        per = {k: dict(min_de=round(float(v["min_de"]), 2), pair=list(v["pair"])) for k, v in r.items() if isinstance(v, dict) and "min_de" in v}
        log("distance class colours %s: minimum pairwise CIEDE2000 under the simulated deficiencies %.2f (%s): %s" % (cols, float(r["worst"]), r["verdict"], per))
        return dict(worst=round(float(r["worst"]), 2), verdict=r["verdict"], per_kind=per)
    except Exception as e:
        log("distance class colours: CVD report not computed (%s)" % e)
        return dict(error=str(e))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--figures", default=C.FIGURES)
    ap.add_argument("--no-checker", action="store_true")
    ap.add_argument("--report", default=None)
    a = ap.parse_args(argv)
    os.makedirs(C.LOGS, exist_ok=True)
    log = C.logger(LOGFILE)
    T0 = time.time()
    log("=== %s start (%s)" % (SCRIPT, " ".join(sys.argv[1:])))
    FS.apply_paper_style()
    D = load_inputs(log)
    b = D["setb"]
    g = pairing_geometry(D)
    cols = class_colours()
    n1 = np.bincount(g["c1"], minlength=6); n2 = np.bincount(g["c2"], minlength=6)
    log("set B mouths %d (%s); P1 distinct %d, P2 distinct %d; qualifying stations within 25 km %d; re-paired %s" % (
        len(b), {s: int((b["sea_r2"] == s).sum()) for s in FS.SEA_ORDER}, b["p1_station"].nunique(), b["p2_station"].nunique(), len(D["qual"]),
        [(p["hyriv"], p["p1"], round(p["p1_km"], 1), p["p2"], round(p["p2_km"], 1), p["station"], round(p["km"], 1)) for p in g["prev"]]))
    log("distance classes %s: P1 %s, P2 %s; colours %s (batlow at %s)" % (list(CLASS_TEXT), n1.tolist(), n2.tolist(), cols, list(CLASS_POS)))
    d1 = hav_km(g["mx"], g["my"], g["p1x"], g["p1y"]); d2 = hav_km(g["mx"], g["my"], g["p2x"], g["p2y"])
    log("stored distances against haversine of the drawn coordinates: P1 max difference %.3f km, P2 %.3f km" % (np.abs(d1 - g["km1"]).max(), np.abs(d2 - g["km2"]).max()))
    cvd_cls = cvd_of_classes(cols, log)
    coast = MH.load_coast(log=log)
    box = coast["box"]
    # ---------------------------------------------------------------- layout
    MW = W_CM - L_CM - R_CM
    map_h = MW * ((box[3] - box[2]) / (box[1] - box[0])) * MH.ASPECT
    WZ = 0.5 * (MW - GZ_CM)
    zi = [z for z in ZOOMS if z["key"] == "izmit"][0]
    k_i = 1.0 / np.cos(np.radians(0.5 * (zi["lat"][0] + zi["lat"][1])))
    HZ = float(WZ * ((zi["lat"][1] - zi["lat"][0]) / (zi["lon"][1] - zi["lon"][0])) * k_i)
    for z in ZOOMS:
        if "lat" not in z:
            kz = 1.0 / np.cos(np.radians(z["lat_mid"]))
            span = float(HZ / (WZ * kz) * (z["lon"][1] - z["lon"][0]))
            z["lat"] = (round(z["lat_mid"] - 0.5 * span, 5), round(z["lat_mid"] + 0.5 * span, 5))
        z["aspect"] = float(1.0 / np.cos(np.radians(0.5 * (z["lat"][0] + z["lat"][1]))))
        z["box"] = (float(z["lon"][0]), float(z["lon"][1]), float(z["lat"][0]), float(z["lat"][1]))
    H_CM = T_CM + map_h + G1_CM + HZ + G2_CM + B_H_CM + BOT_CM
    log("layout: %.2f x %.2f cm; overview %.2f x %.2f cm; zoom windows %.2f x %.2f cm (%s); screen axes %.2f cm high" % (
        W_CM, H_CM, MW, map_h, WZ, HZ, "; ".join("%s %s aspect %.4f" % (z["key"], z["box"], z["aspect"]) for z in ZOOMS), B_H_CM))
    fig = FS.new_figure(W_CM, H_CM)
    fx = lambda cm: cm / W_CM; fy = lambda cm: cm / H_CM
    axa = fig.add_axes([fx(L_CM), fy(BOT_CM + B_H_CM + G2_CM + HZ + G1_CM), fx(MW), fy(map_h)])
    axz = [fig.add_axes([fx(L_CM + i * (WZ + GZ_CM)), fy(BOT_CM + B_H_CM + G2_CM), fx(WZ), fy(HZ)]) for i in range(2)]
    wb = 0.5 * (MW - GB_CM)
    axb = [fig.add_axes([fx(L_CM + i * (wb + GB_CM)), fy(BOT_CM), fx(wb), fy(B_H_CM)]) for i in range(2)]
    # ---------------------------------------------------------------- panel (a), overview
    bm = MH.draw_basemap(axa, coast, log=log)
    axa.set_xticks(list(OVERVIEW_XTICKS))                                           # v3
    MH.panel_letter(axa, "(a)")
    zones = strict_zones(box)
    K = draw_keys(fig, axa, cols, zones, log)
    draw_pairing_layers(axa, g, cols)
    for z in ZOOMS:
        W_, E_, S_, N_ = z["box"]
        axa.add_patch(Rectangle((W_, S_), E_ - W_, N_ - S_, fill=False, edgecolor=LOCATOR_COLOUR, linewidth=LOCATOR_LW, zorder=Z_LOCATOR))
    X, Y, _R = avoid_points(g, 0.02)
    SEA_AVOID_DEG = 0.12
    labels = MH.place_sea_labels(fig, axa, coast, avoid=np.column_stack([X, Y]), avoid_margin_deg=SEA_AVOID_DEG, log=log)
    assert labels["Marmara"].get("placed") and labels["Marmara"]["text"] == "Sea of Marmara", "Sea of Marmara not written in full: %r" % labels["Marmara"]   # v3
    checks_a = MH.check_layout(fig, axa, K["boxes"], coast, zones=zones, log=log)
    MH.assert_layout_ok(checks_a)
    # ---------------------------------------------------------------- panel (a), zoom windows
    zres = {}
    for ax, z in zip(axz, ZOOMS):
        zb = draw_zoom_basemap(ax, coast, z, log)
        draw_pairing_layers(ax, g, cols)
        X, Y, R = avoid_points(g, 0.002)
        placed = [place_zoom_label(fig, ax, coast, s, X, Y, R, z, log) for s in z["labels"]]
        W_, E_, S_, N_ = z["box"]
        inside = lambda xs, ys: int(np.sum((np.asarray(xs) >= W_) & (np.asarray(xs) <= E_) & (np.asarray(ys) >= S_) & (np.asarray(ys) <= N_)))
        zres[z["key"]] = dict(ax=ax, basemap=zb, labels=placed, counts=dict(
            mouths=inside(g["mx"], g["my"]), p1_stations=inside(g["p1x"], g["p1y"]), p2_stations=inside(g["p2x"], g["p2y"]), qualifying_stations=inside(g["qx"], g["qy"]),
            previous_stations=inside([p["x"] for p in g["prev"]], [p["y"] for p in g["prev"]])))
        log("zoom %s %s: %s" % (z["key"], z["box"], zres[z["key"]]["counts"]))
    # ---------------------------------------------------------------- panel (b)
    Bp = draw_screen(fig, axb, D, log)
    MH.outer_frame(fig)
    frame_clear = MH.assert_clear_of_frame(fig, log=log)                             # v3
    # ---------------------------------------------------------------- checks
    checks_z = {}
    for z in ZOOMS:
        r = zres[z["key"]]
        items = [("sea label %s" % p["text"], p["artist"]) for p in r["labels"] if p["placed"]]
        checks_z[z["key"]] = check_items(fig, r["ax"], items, "zoom %s" % z["key"], log)
    checks_b = check_items(fig, axb[0], [("legend", Bp["legend"])] + [("letter %s" % t.get_text(), t) for t in axb[0].texts if t.get_gid() == MH.GID_LETTER], "panel b", log)
    checks_t = check_text_overlaps(fig, log)
    assert all(c["ok"] for c in checks_z.values()), "zoom sea labels over data: %s" % {k: v["items"] for k, v in checks_z.items()}
    assert checks_b["ok"], "panel (b) keys or letters over data: %s" % checks_b["items"]
    assert checks_t["ok"], "overlapping texts: %s" % checks_t["overlaps"]
    assert all(p["placed"] for r in zres.values() for p in r["labels"]), "a zoom sea label was not placed"
    assert all(v["placed"] for v in labels.values()), "an overview sea label was not placed: %s" % [k for k, v in labels.items() if not v["placed"]]
    rec = MH.export_figure(fig, NAME, figures_dir=a.figures, log=log, expect_width_cm=W_CM,
                           metadata=dict(Author="Anonymous", Creator="matplotlib %s, code/%s" % (matplotlib.__version__, SCRIPT)))
    plt.close(fig)
    # ---------------------------------------------------------------- notes
    wins = D["windows"]; rule = D["rule"]
    prev_txt = "; ".join("%d: P1 station %d at %.3f km, P2 station %d at %.3f km, previous station %d at %.3f km" % (
        p["hyriv"], p["p1"], p["p1_km"], p["p2"], p["p2_km"], p["station"], p["km"]) for p in g["prev"])
    drawn = [
        "panel (a) overview: basemap of the box %s (land raster from the mask, coastline as vector lines, no border line); for each of the %d set B mouths of the master "
        "table v4 a solid connector (%.1f pt) to its P1 station and a dashed connector (%.1f pt, dashes %s pt) to its P2 station, each over a %s casing %.1f pt wider, coloured "
        "by the distance class of the stored distances p1_km and p2_km (classes %s; colours %s from %s at %s); P1 stations as squares and P2 stations as triangles filled in "
        "the class colour with a white edge; mouths as white circles; %d distinct stations qualifying within 25 km of a set B mouth (p3_qualifying_stations) as grey points" % (
            box, len(b), LW_P1, LW_P2, "2.2 on, 1.3 off", CASING, CASING_EXTRA, ", ".join(CLASS_TEXT), ", ".join(cols), CMAP_NAME, ", ".join("%g" % p for p in CLASS_POS), len(D["qual"])),
        "panel (a): stations per distance class, P1 %s and P2 %s (classes in the order above)" % (n1.tolist(), n2.tolist()),
        "panel (a): the two re-paired mouths ringed, each joined by a dotted line to its previous station (cache67_nearest_station, cross): %s" % prev_txt,
        "panel (a): stored distances (km): P1 %.3f to %.3f (median %.3f), P2 %.3f to %.3f (median %.3f)" % (
            g["km1"].min(), g["km1"].max(), float(np.median(g["km1"])), g["km2"].min(), g["km2"].max(), float(np.median(g["km2"]))),
        "panel (a): thin rectangles (%s, %.2f pt) on the overview mark the two zoom windows" % (LOCATOR_COLOUR, LOCATOR_LW),
        "panel (a): marker key (%s; line samples before the P1, P2 and previous station markers) in the Syrian and Iraqi strip at %s, inside %.1f to %.1f° E south of "
        "36.55° N; distance class scale (%s; five 5 km swatches from 0 to 25 km and a triangle for 25 km and more) in the Georgian zone north of the border at %s; "
        "overview sea labels placed by p2_map_helpers.place_sea_labels with a clearance of %.2f degree; panel letter (a)" % (
            ", ".join(K["info"]["pairing_key"]["texts"]), tuple(round(float(v), 3) for v in K["boxes"]["pairing_key"]), STRIP_LON[0], STRIP_LON[1],
            ", ".join(K["info"]["distance_key"]["texts"]), tuple(round(float(v), 3) for v in K["boxes"]["distance_key"]), SEA_AVOID_DEG),
    ]
    for z in ZOOMS:
        r = zres[z["key"]]; zb = r["basemap"]
        drawn.append("panel (a) zoom window %s (title %s): %.2f to %.2f° E, %.4f to %.4f° N, aspect 1 / cos(%.3f° N), same layers and marker sizes as the overview; land "
                     "and coastline from the land mask (%d x %d mask pixels): 0.5 contour polygons, each ring resampled every %g mask pixel and smoothed by a Gaussian of %g mask pixels "
                     "along its length (largest outline shift %.2f mask pixels), Douglas-Peucker %.4f degree, islets and holes under %g mask pixels omitted (%d islets, %d holes), "
                     "%d rings with %s vertices, fill rasterised, outline as vector lines%s; inside the window: %s; sea labels %s" % (
                         z["key"], z["title"], z["box"][0], z["box"][1], z["box"][2], z["box"][3], 0.5 * (z["box"][2] + z["box"][3]), zb["mask_px"][0], zb["mask_px"][1],
                         ZOOM_SMOOTH["step_px"], ZOOM_SMOOTH["sigma_px"], zb["max_shift_px"], ZOOM_SMOOTH["dp_deg"], ZOOM_SMOOTH["min_px"], zb["islets_dropped"], zb["holes_dropped"], zb["rings"], FS.fmt_thousands(zb["vertices"]),
                         ("; Bosphorus open on the smoothed land (sea connected from %.2f to %.2f° N inside %.2f to %.2f° E at a quarter of the mask pixel)" % (
                             BOSPHORUS_BOX[2], BOSPHORUS_BOX[3], BOSPHORUS_BOX[0], BOSPHORUS_BOX[1])) if zb.get("bosphorus_open_smoothed") else "",
                         ", ".join("%s %d" % (k.replace("_", " "), v) for k, v in r["counts"].items()),
                         "; ".join("%s at %.3f° E %.3f° N" % (p["text"], p["lon"], p["lat"]) for p in r["labels"] if p["placed"])))
    drawn.append("panel (b): two sub-axes with a shared vertical axis, the surge daily maximum (surge_dmax of the station cache, not screened) at the stations flagged by the surge rule "
                 "of the screen, from %d days before to %d days after each detected date (%d days); flagged values (det_value_m) as white circles; station p99 (det_p99_m) dashed and the "
                 "screen threshold max(%g p99, %g m) dotted per station; the largest value of each window annotated with its station coordinates; axis labels %s" % (
                     WINDOW_DAYS, WINDOW_DAYS, 2 * WINDOW_DAYS + 1, rule["factor"], rule["floor_m"], " and ".join("Days from %s" % journal_date(dt) for dt in D["det_dates"])))
    for dt in D["det_dates"]:
        recs = wins[dt]["records"]
        drawn.append("panel (b) %s: %d stations, %s" % (journal_date(dt), len(recs), "; ".join(
            "%d (%s, %s) %.3f m, p99 %.3f m, day before %.3f m, day after %.3f m" % (r["station"], FS.deg_label(round(r["lon"], 2), "x"), FS.deg_label(round(r["lat"], 2), "y"), r["value"], r["p99"], r["prev"], r["nxt"]) for r in recs)))
    drawn.append("panel (b): legend (Flagged station, Flagged value, Station p99, Screen threshold) in the first sub-axis; panel letter (b); the %d total water level detections of the screen are not drawn" % D["n_twl"])
    drawn.append("no dependence statistic between discharge and water level is drawn")
    counts = dict(set_b_mouths=int(len(b)), p1_stations_distinct=int(b["p1_station"].nunique()), p2_stations_distinct=int(b["p2_station"].nunique()),
                  qualifying_stations_within_25_km=int(len(D["qual"])), re_paired_mouths=int(len(g["prev"])), connectors_p1=int(len(b)), connectors_p2=int(len(b)),
                  p1_in_class_25_km_and_more=int(n1[5]), p2_in_class_25_km_and_more=int(n2[5]), coast_segments=bm["coast_segments"], coast_vertices=bm["coast_vertices"])
    for sea in FS.SEA_ORDER:
        counts["set_b_%s" % sea.lower().replace(" ", "_")] = int((b["sea_r2"] == sea).sum())
    for z in ZOOMS:
        for k, v in zres[z["key"]]["counts"].items():
            counts["zoom_%s_%s" % (z["key"], k)] = v
    counts.update(flagged_stations_1997_04_22=len(wins[D["det_dates"][0]]["records"]), flagged_stations_2001_01_27=len(wins[D["det_dates"][1]]["records"]),
                  window_days=2 * WINDOW_DAYS + 1, twl_detections_not_drawn=D["n_twl"])
    colours = {"Black Sea (flagged station lines)": BS, "black (edges, previous station, rings)": "#000000", "white (mouths, flagged values)": "#ffffff",
               "grey (stations within 25 km)": FS.NEUTRALS["flagged"], "grey (p99 and threshold lines)": FS.NEUTRALS["reference"]}
    layout = dict(checks_a, sea_labels=dict(labels))
    for z in ZOOMS:
        for p in zres[z["key"]]["labels"]:
            if p["placed"]:
                layout["sea_labels"]["zoom %s: %s" % (z["key"], p["text"])] = {k: v for k, v in p.items() if k != "artist"}
    for part in list(checks_z.values()) + [checks_b]:
        for k, v in part["items"].items():
            layout["letters"][k] = dict(v, box=None)
    extra = dict(distance_classes_km=", ".join(CLASS_TEXT), class_colours_batlow=", ".join("%s %s" % (CLASS_TEXT[i], c) for i, c in enumerate(cols)),
                 class_colours_cvd_min_ciede2000=cvd_cls, key_marker_fill="class %s colour %s" % (CLASS_TEXT[KEY_CLASS], cols[KEY_CLASS]), connector_casing=CASING,
                 strip_zone_deg="(%.2f, %.2f, %.2f, %.2f)" % zones["syria_iraq_strip"], georgia_zone_deg="(%.2f, %.2f, %.2f, %.2f)" % zones["georgia_north_of_border"],
                 zoom_land_smoothing="contourpy 0.5 contour, rings resampled every %g mask pixel, periodic Gaussian of %g mask pixels along the ring, Douglas-Peucker %.4f degree, islets and holes under %g mask pixels omitted" % (
                     ZOOM_SMOOTH["step_px"], ZOOM_SMOOTH["sigma_px"], ZOOM_SMOOTH["dp_deg"], ZOOM_SMOOTH["min_px"]),
                 text_overlap_check="%d texts, %d overlapping pairs" % (checks_t["n_texts"], checks_t["n_overlaps"]),
                 screen_rule=rule["text"], panel_b_y_range_m="%.2f to %.2f" % Bp["ylim"], panel_b_annotations="; ".join("%s: %s" % (journal_date(k), v["text"]) for k, v in Bp["annotations"].items()),
                 key_marker_sizes_pt2="mouth %.0f, P1 %.0f, P2 %.0f, within 25 km %.1f, ring %.0f (key %.0f), cross %.0f" % (COL_MOUTH["s"], COL_P1["s"], COL_P2["s"], COL_Q["s"], COL_RING["s"], RING_KEY_S, COL_PREV["s"]),
                 layout_cm="width %.2f, height %.2f; overview %.2f x %.2f; zoom windows %.2f x %.2f each; screen axes %.2f x %.2f each" % (W_CM, H_CM, MW, map_h, WZ, HZ, wb, B_H_CM),
                 previous_version="figS_pairing_and_screen_v1 and v2 (kept; script versions in code/_prev/86_p2_figS_pairing_and_screen_pre_v2_2026-09-11.py and _pre_v3_2026-09-11.py)",
                 key_definitions="%s: %s. P1 station: the nearest qualifying station of the mouth; P2 station: the second nearest (spec 2.4 pairing names)" % (QUAL_LABEL, QUAL_DEFINITION),
                 overview_xticks_deg=", ".join("%g" % v for v in OVERVIEW_XTICKS), frame_clearance=json.dumps(frame_clear),
                 marker_key_rows_deg=", ".join("%.2f" % v for v in KEY_ROWS),
                 land_raster_overview="%s px, straits %s, sea links %s" % (bm["land_raster_px"], json.dumps(bm["land_raster"]["straits"]), bm["land_raster"]["connectivity"]["open"]),
                 pdf_raster_straits=json.dumps(rec["raster_straits"]),
                 revision="v3: ticks 26 to 44° E, frame clearance, key rows and box clearance, Qualifying station, white class marker edges, Sea of Marmara in full, open straits on the land raster",
                 script=SCRIPT, seconds=round(time.time() - T0, 1))
    notes = FS.write_notes(rec, drawn=drawn, data_files=D["files"] + [coast["cache"]], counts=counts, colours=colours, colormaps=[CMAP_NAME], layout_checks=layout,
                           script="code/" + SCRIPT, extra=extra)
    log("notes %s" % notes)
    result = dict(png=rec["png"], pdf=rec["pdf"], notes=notes, version=rec["version"], width_cm=rec["width_cm"], height_cm=rec["height_cm"], png_px=rec["png_px"], png_bytes=rec["png_bytes"],
                  pdf_bytes=rec["pdf_bytes"], fonts=rec["fonts"], fs_min_drawn=rec["fs_min_drawn"], fs_max_drawn=rec["fs_max_drawn"], pdf_span_pt=rec["pdf_span_pt"],
                  pdf_images=rec["pdf_images"], layout_ok=bool(checks_a["ok"] and checks_b["ok"] and checks_t["ok"] and all(c["ok"] for c in checks_z.values())),
                  legends={k: v["ok"] for k, v in checks_a["legends"].items()}, letters={k: v["ok"] for k, v in checks_a["letters"].items()},
                  zoom_labels={k: v["items"] for k, v in checks_z.items()}, panel_b=checks_b["items"], text_overlaps=checks_t["n_overlaps"],
                  zoom_land={k: {kk: vv for kk, vv in v["basemap"].items()} for k, v in zres.items()},
                  sea_labels={k: (v["text"], round(v["lon"], 2), round(v["lat"], 2), "land" if v["on_land"] else "sea") if v["placed"] else None for k, v in labels.items()})
    if not a.no_checker:
        import subprocess
        rep = a.report or C.fresh(os.path.join(C.REVIEW, "p2_fig_checks_%s_v%d.csv" % (NAME, rec["version"])))
        cmd = [sys.executable, os.path.join(C.CODE, "83_p2_fig_checks.py"), "--figures", rec["png"], rec["pdf"], notes, "--out", rep, "--simulate"]
        r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", env=dict(os.environ, PYTHONIOENCODING="utf-8"))
        tail = r.stdout.strip().splitlines()[-3:] if r.stdout.strip() else []
        log("checker exit %d, report %s: %s" % (r.returncode, rep, " | ".join(tail)))
        if r.stderr.strip():
            log("checker stderr: %s" % r.stderr.strip()[-800:])
        result["checker"] = dict(exit=r.returncode, report=rep, tail=tail)
    log("=== done in %.1f s: %s" % (time.time() - T0, json.dumps(result, ensure_ascii=False, default=str)))
    return result


if __name__ == "__main__":
    main()
