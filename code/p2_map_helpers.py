"""p2_map_helpers.py  Basemap, legend zones, pixel-level legend and letter checks, sea labels, river lines and the 300 dpi export of
the this study figures (compound flood drivers at the river mouths of Türkiye).

Source
  Adapted copy of <P1_ROOT>/code/map_helpers.py (companion reconstruction, read only): apply_paper_style (now in
  p2_figstyle and re-exported here), box_panel, outer_frame, panel_letter, deg_box, LEGEND_ZONES_DEG and the degree ticks of
  draw_basemap are copied; from <P1_ROOT>/code/50_fig01_study_area.py the functions fresh_version,
  densify, outside_holes, cut_lines and letter_box_deg; from <P1_ROOT>/code/33_sensitivity.py the
  functions seg_box_hit and data_hits (the companion reconstruction test of every legend, key and letter against the drawn data).

this study changes (11 September 2026)
  1. No national boundary line is drawn (earlier layout map rule: avoid drawing borders). companion reconstruction drew the GADM outline of Türkiye and the
     Natural Earth borders; neither file is read here. The legend zones keep the companion reconstruction constants that were derived from the GADM
     outline (the Turkish border lies at 36.62° N or higher for lon >= 37.0° E, the north-eastern border reaches 41.60° N west of
     43.0° E and 41.20° N east of 43.25° E, the Georgian coast lies at lon <= 41.8° E), so that legends still sit on empty land
     outside Türkiye without any border being drawn.
  2. Coastline and land come from the EMODnet / GEBCO land mask through code/p2_coastmask.py and code/p2_config.py
     (p2_config.load_landmask, p2_coastmask.coast_segments, check_straits), not from Natural Earth. The land is drawn as a raster
     (mask pixels at 15 arcsec, finer than a print pixel at 300 dpi) and the coastline as vector lines (fragments below 15 km
     dropped, vertices simplified with a tolerance of 0.0015 degree, below one print pixel). The Bosphorus and Dardanelles are
     asserted open when the cache is built. The clipped mask and the coast segments of the figure box are cached once in the
     registered file p2_config.OUTPUTS["COAST_CACHE_V1"] (never overwritten; another box or tolerance needs another cache name).
  3. Dense layers inside the PDF: rasterise_dense(ax) calls set_rasterized(True) on every artist with zorder below RASTER_ZORDER
     (1.9): the land raster at 0.5 (draw_basemap sets it itself), dense meshes or point clouds at 1.0 to 1.8. matplotlib merges
     consecutive rasterised artists into one image at the export dpi (300) inside the vector PDF; coast, rivers, data points, keys,
     letters and the axis ticks stay vector. ax.set_rasterization_zorder is not used: in matplotlib 3.11.1 the axis artists carry
     zorder 1.5 and were rasterised with the ticks (export test of 11 September 2026: tick labels missing from the PDF text layer).
     export_figure asserts the 2 MB PDF limit and the 5 MB PNG limit.
  4. Sea name labels for the four seas (SEA_LABELS, United Nations names: Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea)
     placed by place_sea_labels at a preferred point and moved on a search grid until the rendered text box covers only sea pixels
     of the mask and keeps a margin from the points in avoid; the one-line name is tried first, then the two-line form, then the
     short form (Marmara, Aegean, Mediterranean). When no sea-only position exists at the figure width (the Sea of Marmara at 12 cm),
     the label is placed on land beside the sea (land_region, all land pixels, same margin) and the result records on_land.
  5. Optional river lines from the companion reconstruction reach geometry (p2_config.P1_HYRIV_SHP polylines joined on HYRIV_ID with the reach table
     P1_REACHES_NPZ for Strahler order and upland area), cached once in p2_config.OUTPUTS["RIVER_LINES_V1"]; draw_rivers cuts the
     lines under legend boxes (companion reconstruction practice) and draws them as vector lines.
  6. Layout checks at pixel level (check_layout): for every legend box in map degrees and every panel letter the figure is rendered
     at 300 dpi three times (basemap only; basemap plus data; everything) and the check counts (i) the pixels under the box that
     change when the data layers are added (must be 0), (ii) the pixels under the box that show the sea colour in the basemap render
     (must be 0 for legends), (iii) the land fraction of the mask under the box (must be 1), (iv) whether the box lies inside one of
     the legend zones outside Türkiye, and (v) the companion reconstruction geometric hit count of data artists (must be 0). Every legend artist
     (key text, key marker, colour bar, box) must lie inside one of the declared boxes (tolerance 1.5 px) and no two legend texts may
     overlap. Artists are classified by gid: GID_BASEMAP (land, coast, rivers, sea labels), GID_LEGEND (deg_box, keys, colour
     bars), GID_LETTER (panel letters); everything else in the axes counts as data.
  7. export_figure(fig, name) writes figures/<name>_v<k>.png at 300 dpi and figures/<name>_v<k>.pdf with the raster layers at 300
     dpi and the fonts embedded (TrueType, Arial), k being the first free version (never overwrites), asserts no U+2013 or U+2014 in
     any text, no text below 6.5 pt, no text cut by the figure edge, one font family in the PDF, the width against the template
     widths and the size limits, and returns a record (width, height, dpi, pixel size, file sizes, fonts) for p2_figstyle.write_notes.

Revision of the figure fix round (11 September 2026; previous version code/_prev/p2_map_helpers_pre_figfix_2026-09-11.py)
  8. Land raster at the print resolution (land_raster, called by draw_basemap): the mask is reduced to the pixel grid of the axes at
     the figure dpi (300) as the land share of each output pixel (smooth coast edges), and imshow draws that grid with nearest
     interpolation. Inside STRAIT_BOXES_DEG (Bosphorus 28.95 to 29.20° E, 40.98 to 41.25° N; Dardanelles 26.15 to 26.75° E, 40.0 to
     40.5° N) an output pixel is water where any of its mask pixels is water (minimum filter), and the water is dilated by
     STRAIT_DILATE_PX output pixel. Reason: the review of 11 September 2026 found the Bosphorus closed and the Dardanelles broken in the
     300 dpi land rasters inside the PDFs, because the antialiased resampling averaged a strait narrower than one print pixel into land.
     The sea connectivity (4 neighbours, alpha at most SEA_ALPHA_MAX) from the Sea of Marmara seed to the Black Sea and Aegean Sea seeds
     is asserted on the drawn array, and export_figure asserts it again on the raster image read back from the PDF with its soft mask
     (pdf_land_raster_check).
  9. assert_clear_of_frame(fig): every drawn text stays clear of the inner edge of the outer frame stroke (a 45° E tick label ended
     1 px from the stroke in figS_pairing_and_screen_v2).
  10. SEA_LABELS: the Sea of Marmara has no short form any more (Marmara alone on land reads as the name of the land region); the land
     fallback region is 26.1 to 28.4° E, 40.95 to 41.95° N with the preferred point 27.2° E, 41.42° N (the region of figure 1 v2),
     where the two-line name fits at 12 cm.

API
  style and frames   apply_paper_style (re-export), box_panel, outer_frame, panel_letter, deg_box, fresh_version, assert_clear_of_frame
  basemap            load_coast, draw_basemap, land_raster, sea_links, rasterise_dense, load_rivers, draw_rivers, load_dams, mask_fraction, simplify_dp
  keys inside maps   legend_zones, zone_of, key_text, key_line, key_marker, key_mouth_entries, deg_colorbar (horizontal or vertical,
                     label above or on the left), draw_mouths, cut_lines, densify, outside_holes, letter_box_deg
  sea labels         SEA_LABELS, place_sea_labels (sea-only search, two-line and short forms, land fallback, halo option)
  layout checks      check_layout (legend boxes, panel letters, legend artists inside boxes, text overlaps), assert_layout_ok,
                     data_hits, seg_box_hit
  export             export_figure, inspect_png, inspect_pdf, live_texts, pdf_land_raster_check

Inputs (read only; paths from p2_config)
  land mask through p2_config.load_landmask (COASTMASK_GEBCO_NC, COASTMASK_EMODNET_TIF); P1_HYRIV_SHP, P1_REACHES_NPZ; P1_DAMS_BBOX
Outputs
  p2_config.OUTPUTS["COAST_CACHE_V1"] and ["RIVER_LINES_V1"] when they do not exist yet; figures through export_figure; a timestamped
  line in logs/p2_map_helpers.log when a cache is built or --selftest runs.
Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  import p2_figstyle as FS, p2_map_helpers as MH
  FS.apply_paper_style(); fig = FS.new_figure(FS.WIDTH_TWO_COL_CM, 6.4); ax = fig.add_axes([0.06, 0.09, 0.93, 0.90])
  coast = MH.load_coast(); MH.draw_basemap(ax, coast); rivers = MH.load_rivers(); MH.draw_rivers(ax, rivers, holes=boxes.values())
  MH.panel_letter(ax, "(a)"); boxes = {"key": MH.deg_box(ax, 40.3, 35.6, 44.9, 36.45)}; ... keys with MH.key_line / key_marker / deg_colorbar
  labels = MH.place_sea_labels(fig, ax, coast); checks = MH.check_layout(fig, ax, boxes, coast); MH.assert_layout_ok(checks)
  rec = MH.export_figure(fig, "fig01_study_area"); FS.write_notes(rec, drawn=[...], data_files=[...], colours=..., colormaps=[...], layout_checks=checks)
  python code/p2_map_helpers.py --selftest      # builds the two caches when missing and reports their counts

Created 11 September 2026 (figure style layer, before any figure is drawn; task of the D9 round).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys
import time

import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here if os.path.basename(_here) == "code" else _P2 + "/code")
import p2_config as C            # noqa: E402
import p2_figstyle as FS         # noqa: E402
from p2_figstyle import apply_paper_style, FS_LEGEND, FS_BASE, FS_LABEL, FS_TITLE, SPINE_LW, FRAME_LW, NEUTRALS, DPI   # noqa: E402,F401

# ------------------------------------------------------------------------------------------------ constants
BOX_DEFAULT = (25.0, 45.0, 35.3, 42.7)      # (W, E, S, N): holds the 77 set C mouths (25.15 to 41.77° E, 35.50 to 42.50° N) and the legend zones
REF_LAT = 39.0
ASPECT = 1.0 / np.cos(np.radians(REF_LAT))
LEGEND_ZONES_DEG = {                        # (lon0, lat0, lon1, lat1) land boxes that never touch Turkish territory (companion reconstruction constants)
    "syria_iraq_strip": (37.0, 35.3, 45.4, 36.55),
    "georgia_armenia_corner": (43.3, 41.3, 45.5, 42.7),
    "georgia_north_of_border": (41.95, 41.72, 45.5, 42.7),
    "greece_bulgaria_corner": (25.0, 41.0, 26.25, 42.7),
}
SEA_LABELS = {                              # master label -> text forms, preferred centre and search region (lon0, lat0, lon1, lat1) in the sea;
    "Black Sea": dict(text="Black Sea", prefer=(34.6, 42.35), region=(30.5, 41.9, 38.5, 42.68)),                         # land_* = fallback on land
    "Marmara": dict(text="Sea of Marmara", two_line="Sea of\nMarmara", prefer=(28.35, 40.70), region=(27.4, 40.4, 29.6, 41.0),
                    land_prefer=(27.2, 41.42), land_region=(26.1, 40.95, 28.4, 41.95)),                       # Thrace, north of the sea; no short form
    "Aegean": dict(text="Aegean Sea", two_line="Aegean\nSea", short="Aegean", prefer=(25.6, 38.9), region=(25.02, 35.35, 26.9, 40.6)),
    "Mediterranean": dict(text="Mediterranean Sea", two_line="Mediterranean\nSea", short="Mediterranean", prefer=(31.2, 35.85), region=(28.6, 35.32, 36.4, 36.4)),
}
GID_BASEMAP, GID_LEGEND, GID_LETTER = "p2_basemap", "p2_legend", "p2_letter"
RASTER_ZORDER = 1.9                         # artists below are rasterised (per artist, set_rasterized) at the export dpi inside the PDF
Z_LAND, Z_DENSE, Z_COAST, Z_RIVER, Z_SEALABEL, Z_DATA, Z_KEY, Z_LETTER = 0.5, 1.0, 2.0, 2.1, 2.2, 3.0, 5.0, 8.0
COAST_SIMPLIFY_DEG, COAST_MIN_KM, BOX_MARGIN_DEG = 0.0015, 15.0, 0.1
HOLE_MARGIN_DEG = 0.05
STRAIT_BOXES_DEG = {"Bosphorus": (28.95, 40.98, 29.20, 41.25), "Dardanelles": (26.15, 40.0, 26.75, 40.5)}   # (lon0, lat0, lon1, lat1)
STRAIT_SEEDS = {"Sea of Marmara": (28.0, 40.75), "Black Sea": (29.6, 41.5), "Aegean Sea": (25.5, 39.5)}      # sea pixels of the mask
STRAIT_LINKS = (("Bosphorus", "Sea of Marmara", "Black Sea"), ("Dardanelles", "Sea of Marmara", "Aegean Sea"))
STRAIT_DILATE_PX = 1           # water dilation inside the strait boxes (output pixels, 3 x 3 structure) after the minimum filter
SEA_ALPHA_MAX = 127            # a land raster pixel counts as sea when its alpha (land share) is at most this value
COAST_CACHE_DEFAULT = C.OUTPUTS.get("COAST_CACHE_V1", C.CACHE + "/p2_coast_box_v1.npz")
RIVER_CACHE_DEFAULT = C.OUTPUTS.get("RIVER_LINES_V1", C.CACHE + "/p2_river_lines_v1.npz")
LOGFILE = C.LOGS + "/p2_map_helpers.log"


def _log(log, msg):
    if log:
        log(msg)


# ------------------------------------------------------------------------------------------------ companion reconstruction helpers (copied)
def box_panel(ax, lw=SPINE_LW):
    """all four spines visible, black, at the shared width."""
    for s_ in ax.spines.values():
        s_.set_visible(True); s_.set_linewidth(lw); s_.set_color("black")


def outer_frame(fig, lw=FRAME_LW, zorder=10, edge_pt=0.4):
    """thick frame around the whole figure; the outer edge of the stroke stays edge_pt inside the figure edge at any figure size
    (companion reconstruction used a fixed 0.4 % offset, which at 8.3 cm put the stroke on the outermost pixel band)."""
    from matplotlib.patches import Rectangle
    w_in, h_in = fig.get_size_inches()
    dx = (0.5 * lw + edge_pt) / (w_in * 72.0); dy = (0.5 * lw + edge_pt) / (h_in * 72.0)
    fig.add_artist(Rectangle((dx, dy), 1.0 - 2 * dx, 1.0 - 2 * dy, transform=fig.transFigure, fill=False, edgecolor="black", linewidth=lw, zorder=zorder))


def panel_letter(ax, txt, x=0.012, y=0.972, zorder=Z_LETTER):
    """boxed panel letter in the upper left corner, earlier layout form '(a)'; tagged GID_LETTER for the layout check."""
    if not (len(txt) == 3 and txt[0] == "(" and txt[2] == ")" and txt[1].islower()):
        raise ValueError("panel letters are written (a), (b) ...: %r" % txt)
    return ax.text(x, y, txt, transform=ax.transAxes, ha="left", va="top", fontsize=FS_TITLE, fontweight="bold", zorder=zorder, gid=GID_LETTER,
                   bbox=dict(boxstyle="square,pad=0.25", facecolor="white", edgecolor="#333333", linewidth=0.6, alpha=0.95))


def deg_box(ax, lon0, lat0, lon1, lat1, zorder=Z_KEY - 1, alpha=0.94):
    """white legend box given in map degrees (data coordinates); tagged GID_LEGEND; returns the box tuple."""
    from matplotlib.patches import Rectangle
    ax.add_patch(Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0, facecolor="white", edgecolor="#333333", linewidth=0.6, alpha=alpha, zorder=zorder, gid=GID_LEGEND))
    return (lon0, lat0, lon1, lat1)


def fresh_version(stem, patterns=("%s_v%d.png", "%s_v%d.pdf", "%s_v%d_notes.md")):
    """smallest k >= 1 such that none of the pattern files exists (nothing is ever overwritten)."""
    k = 1
    while any(os.path.exists(p % (stem, k)) for p in patterns):
        k += 1
    return k


def densify(l, step=0.02):
    d = np.hypot(*np.diff(l, axis=0).T)
    if not (d > step).any():
        return l
    out = [l[:1]]
    for a, b, dd in zip(l[:-1], l[1:], d):
        k = int(np.ceil(dd / step))
        out.append(a + (b - a) * np.linspace(0, 1, k + 1)[1:, None])
    return np.vstack(out)


def outside_holes(xy, holes, m=HOLE_MARGIN_DEG):
    ok = np.ones(len(xy), bool)
    for (x0, y0, x1, y1) in holes:
        ok &= ~((xy[:, 0] >= x0 - m) & (xy[:, 0] <= x1 + m) & (xy[:, 1] >= y0 - m) & (xy[:, 1] <= y1 + m))
    return ok


def cut_lines(lns, holes, margin=HOLE_MARGIN_DEG):
    """companion reconstruction fix-round practice: lines are cut (vertices inside a hole removed, lines split), not only clipped, under legend boxes."""
    holes = list(holes or [])
    if not holes:
        return list(lns), 0
    ex = [(x0 - margin - 0.03, y0 - margin - 0.03, x1 + margin + 0.03, y1 + margin + 0.03) for x0, y0, x1, y1 in holes]
    out = []; n_cut = 0
    for l in lns:
        lx0, ly0 = l.min(0); lx1, ly1 = l.max(0)
        if not any(lx1 >= a and lx0 <= c and ly1 >= b and ly0 <= d for a, b, c, d in ex):
            out.append(l); continue
        l2 = densify(l); ok = outside_holes(l2, holes, margin)
        if ok.all():
            out.append(l); continue
        n_cut += 1
        idx = np.flatnonzero(ok)
        if idx.size < 2:
            continue
        for seg in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1):
            if seg.size >= 2:
                out.append(l2[seg])
    return out, n_cut


def letter_box_deg(fig, ax, t=None):
    """data-coordinate box of a panel letter (the last GID_LETTER text of ax by default)."""
    fig.canvas.draw()
    if t is None:
        t = [t_ for t_ in ax.texts if t_.get_gid() == GID_LETTER][-1]
    bb = t.get_bbox_patch().get_window_extent(fig.canvas.get_renderer())
    (x0, y0), (x1, y1) = ax.transData.inverted().transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
    return (float(x0), float(y0), float(x1), float(y1))


def seg_box_hit(A, B, bb, pad=0.0):
    """vectorised Liang-Barsky test: which display segments A->B (n x 2) meet the display box bb grown by pad pixels."""
    A = np.asarray(A, float); B = np.asarray(B, float)
    ok = np.all(np.isfinite(A), 1) & np.all(np.isfinite(B), 1)
    x0, y0, x1, y1 = bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad
    dx = B[:, 0] - A[:, 0]; dy = B[:, 1] - A[:, 1]
    P = (-dx, dx, -dy, dy); Q = (A[:, 0] - x0, x1 - A[:, 0], A[:, 1] - y0, y1 - A[:, 1])
    t0 = np.zeros(len(A)); t1 = np.ones(len(A))
    for p, q in zip(P, Q):
        par = (p == 0) | ~np.isfinite(p)
        ok &= ~(par & (q < 0))
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.where(par, 0.0, q / np.where(par, 1.0, p))
        t0 = np.where(~par & (p < 0), np.maximum(t0, r), t0)
        t1 = np.where(~par & (p > 0), np.minimum(t1, r), t1)
    return ok & (t0 <= t1)


def _is_data(a):
    return a.get_gid() not in (GID_BASEMAP, GID_LEGEND, GID_LETTER)


def data_hits(ax, bb, pad=1.0):
    """companion reconstruction geometric test: number of data artists of ax (lines and markers, scatter points, line and polygon collections,
    rectangles, data texts) that meet the display box bb grown by pad pixels; basemap, legend and letter artists are skipped."""
    from matplotlib.collections import PathCollection, LineCollection, PolyCollection
    from matplotlib.patches import Rectangle
    from matplotlib.path import Path as MPath
    px = ax.figure.dpi / 72.0; n = 0
    for ln in ax.lines:
        xy = np.asarray(ln.get_xydata(), float)
        if not ln.get_visible() or xy.size == 0 or not _is_data(ln):
            continue
        v = ln.get_transform().transform(xy)
        if ln.get_linestyle() not in ("None", "none", "", " ") and len(v) > 1 and seg_box_hit(v[:-1], v[1:], bb, pad + 0.5 * ln.get_linewidth() * px).any():
            n += 1; continue
        if ln.get_marker() not in (None, "None", "none", "", " "):
            r = pad + 0.5 * ln.get_markersize() * px
            if np.any((v[:, 0] >= bb.x0 - r) & (v[:, 0] <= bb.x1 + r) & (v[:, 1] >= bb.y0 - r) & (v[:, 1] <= bb.y1 + r)):
                n += 1
    for c in ax.collections:
        if not c.get_visible() or not _is_data(c):
            continue
        if isinstance(c, PathCollection):
            off = c.get_offset_transform().transform(np.asarray(c.get_offsets(), float))
            s = np.asarray(c.get_sizes(), float); r = pad + 0.5 * np.sqrt(s.max() if s.size else 20.0) * px
            n += int(np.sum((off[:, 0] >= bb.x0 - r) & (off[:, 0] <= bb.x1 + r) & (off[:, 1] >= bb.y0 - r) & (off[:, 1] <= bb.y1 + r)))
        elif isinstance(c, LineCollection):
            for p in c.get_paths():
                v = c.get_transform().transform(p.vertices)
                if len(v) > 1 and seg_box_hit(v[:-1], v[1:], bb, pad + 1.0).any():
                    n += 1
        elif isinstance(c, PolyCollection):
            gx, gy = np.meshgrid(np.linspace(bb.x0 - pad, bb.x1 + pad, 24), np.linspace(bb.y0 - pad, bb.y1 + pad, 8))
            grid = np.column_stack([gx.ravel(), gy.ravel()])
            for p in c.get_paths():
                v = c.get_transform().transform(p.vertices)
                v = v[np.all(np.isfinite(v), 1)]
                if len(v) < 3:
                    continue
                inside_v = np.any((v[:, 0] >= bb.x0 - pad) & (v[:, 0] <= bb.x1 + pad) & (v[:, 1] >= bb.y0 - pad) & (v[:, 1] <= bb.y1 + pad))
                if inside_v or MPath(v).contains_points(grid).any() or seg_box_hit(v[:-1], v[1:], bb, pad).any():
                    n += 1
    for p in ax.patches:
        if p.get_visible() and isinstance(p, Rectangle) and _is_data(p):
            e = p.get_window_extent()
            if e.x1 >= bb.x0 - pad and e.x0 <= bb.x1 + pad and e.y1 >= bb.y0 - pad and e.y0 <= bb.y1 + pad:
                n += 1
    ren = ax.figure.canvas.get_renderer()
    for t in ax.texts:
        if t.get_visible() and t.get_text().strip() and _is_data(t):
            e = t.get_window_extent(ren)
            if e.x1 >= bb.x0 - pad and e.x0 <= bb.x1 + pad and e.y1 >= bb.y0 - pad and e.y0 <= bb.y1 + pad:
                n += 1
    return n


# ------------------------------------------------------------------------------------------------ coastline cache
def simplify_dp(xy, tol):
    """Douglas-Peucker simplification of a polyline (n x 2) with tolerance tol in the coordinate units; end points kept."""
    xy = np.asarray(xy, dtype=np.float64); n = len(xy)
    if n < 3 or tol <= 0:
        return xy
    keep = np.zeros(n, bool); keep[0] = keep[-1] = True
    stack = [(0, n - 1)]
    while stack:
        a, b = stack.pop()
        if b - a < 2:
            continue
        p = xy[a + 1:b]; A = xy[a]; B = xy[b]; d = B - A; L2 = float(d @ d)
        if L2 == 0.0:
            dist = np.hypot(*(p - A).T)
        else:
            t = np.clip(((p - A) @ d) / L2, 0.0, 1.0); proj = A + t[:, None] * d; dist = np.hypot(*(p - proj).T)
        k = int(np.argmax(dist))
        if dist[k] > tol:
            keep[a + 1 + k] = True; stack.append((a, a + 1 + k)); stack.append((a + 1 + k, b))
    return xy[keep]


def _coast_key(box, simplify_deg, min_km):
    return "box_%.3f_%.3f_%.3f_%.3f_simplify_%.4f_minkm_%.1f" % (tuple(box) + (simplify_deg, min_km))


def load_coast(box=BOX_DEFAULT, cache_path=None, simplify_deg=COAST_SIMPLIFY_DEG, min_km=COAST_MIN_KM, log=None):
    """Land mask clipped to the box (plus a margin) and the coast segments as vector polylines, from the cache or built once.
    Returns dict(box, key, glat, glon, land[bool, lat x lon], segments[list of n x 2], meta)."""
    cache_path = cache_path or COAST_CACHE_DEFAULT
    key = _coast_key(box, simplify_deg, min_km)
    if os.path.exists(cache_path):
        z = np.load(cache_path, allow_pickle=False)
        if str(z["key"]) != key:
            raise ValueError("coast cache %s holds key %s, not %s (never overwritten; name another cache_path)" % (cache_path, str(z["key"]), key))
        off = z["seg_off"]; xy = z["seg_xy"].astype(np.float64)
        segs = [xy[off[i]:off[i + 1]] for i in range(len(off) - 1)]
        meta = {k: (z[k].item() if z[k].ndim == 0 else z[k].tolist()) for k in ("n_vertices_raw", "n_vertices", "n_segments", "n_land_px", "built")}
        return dict(box=tuple(box), key=key, glat=z["glat"], glon=z["glon"], land=z["land"], segments=segs, meta=meta, cache=cache_path)
    from p2_coastmask import coast_segments, check_straits
    t0 = time.time()
    _log(log, "coast cache: building %s for %s" % (cache_path, key))
    glat, glon, land = C.load_landmask()
    check_straits(land, glat, glon)
    W, E, S, N = box; m = BOX_MARGIN_DEG
    sl = (glat >= S - m) & (glat <= N + m); so = (glon >= W - m) & (glon <= E + m)
    glat_b, glon_b, land_b = glat[sl], glon[so], land[np.ix_(sl, so)]
    raw = coast_segments(land_b, glat_b, glon_b, min_km=min_km)
    n_raw = int(sum(len(s) for s in raw))
    segs = [simplify_dp(s, simplify_deg) for s in raw]
    n_simp = int(sum(len(s) for s in segs))
    off = np.cumsum([0] + [len(s) for s in segs]).astype(np.int64)
    xy = np.vstack(segs).astype(np.float64) if segs else np.zeros((0, 2))
    assert not os.path.exists(cache_path), "never overwrite %s" % cache_path
    os.makedirs(os.path.dirname(cache_path), exist_ok=True)
    built = time.strftime("%Y-%m-%d %H:%M:%S")
    np.savez_compressed(cache_path, key=key, box=np.asarray(box, dtype=np.float64), glat=glat_b, glon=glon_b, land=land_b, seg_xy=xy, seg_off=off,
                        n_vertices_raw=n_raw, n_vertices=n_simp, n_segments=len(segs), n_land_px=int(land_b.sum()), built=built,
                        source="p2_config.load_landmask (EMODnet DTM 230 m over GEBCO_2026, GEBCO 15 arcsec grid), p2_coastmask.coast_segments, simplify_dp")
    _log(log, "coast cache built in %.1f s: %d segments, %s vertices (raw %s), %s land pixels, straits open; %s" % (
        time.time() - t0, len(segs), FS.fmt_thousands(n_simp), FS.fmt_thousands(n_raw), FS.fmt_thousands(int(land_b.sum())), cache_path))
    meta = dict(n_vertices_raw=n_raw, n_vertices=n_simp, n_segments=len(segs), n_land_px=int(land_b.sum()), built=built)
    return dict(box=tuple(box), key=key, glat=glat_b, glon=glon_b, land=land_b, segments=segs, meta=meta, cache=cache_path)


def mask_fraction(coast, lon0, lat0, lon1, lat1, want="land"):
    """Fraction of mask pixels inside the degree box that are land (want='land') or sea (want='sea'); nan when the box holds no pixel."""
    glat, glon, land = coast["glat"], coast["glon"], coast["land"]
    j0, j1 = np.searchsorted(glat, [min(lat0, lat1), max(lat0, lat1)]); i0, i1 = np.searchsorted(glon, [min(lon0, lon1), max(lon0, lon1)])
    sub = land[j0:j1, i0:i1]
    if sub.size == 0:
        return float("nan")
    f = float(sub.mean())
    return f if want == "land" else 1.0 - f


# ------------------------------------------------------------------------------------------------ rivers and dams
def load_rivers(cache_path=None, box=BOX_DEFAULT, log=None):
    """Polylines of the HydroRIVERS reaches inside the box with hyriv, Strahler order and upland area, cached once.
    Returns dict(lines[list of n x 2], hyriv, ord, upland, meta)."""
    cache_path = cache_path or RIVER_CACHE_DEFAULT
    key = "box_%.3f_%.3f_%.3f_%.3f" % tuple(box)
    if os.path.exists(cache_path):
        z = np.load(cache_path, allow_pickle=False)
        if str(z["key"]) != key:
            raise ValueError("river cache %s holds key %s, not %s (never overwritten)" % (cache_path, str(z["key"]), key))
        off = z["off"]; xy = z["xy"].astype(np.float64)
        lines = [xy[off[i]:off[i + 1]] for i in range(len(off) - 1)]
        return dict(lines=lines, hyriv=z["hyriv"], ord=z["ord"], upland=z["upland"], meta=dict(built=str(z["built"]), n=len(lines)), cache=cache_path)
    import shapefile
    t0 = time.time()
    _log(log, "river cache: building %s for %s" % (cache_path, key))
    z = np.load(C.P1_REACHES_NPZ)
    attrs = {int(h): (int(o), float(u)) for h, o, u in zip(z["hyriv"], z["ord"], z["upland"])}
    W, E, S, N = box
    sf = shapefile.Reader(C.P1_HYRIV_SHP)
    ih = [f[0] for f in sf.fields[1:]].index("HYRIV_ID")
    lines, hy, od, up = [], [], [], []
    n_no_attr = 0
    for i, sh in enumerate(sf.iterShapes()):
        bx = sh.bbox
        if bx[2] < W or bx[0] > E or bx[3] < S or bx[1] > N:
            continue
        h = int(sf.record(i)[ih])
        a = attrs.get(h)
        if a is None:
            n_no_attr += 1; continue
        pts = np.asarray(sh.points, dtype=np.float64)
        if len(sh.parts) > 1:
            parts = list(sh.parts) + [len(pts)]
            pts = np.vstack([pts[a_:b_] for a_, b_ in zip(parts[:-1], parts[1:])])
        lines.append(pts); hy.append(h); od.append(a[0]); up.append(a[1])
    del sf
    off = np.cumsum([0] + [len(l) for l in lines]).astype(np.int64)
    xy = np.vstack(lines)
    assert not os.path.exists(cache_path), "never overwrite %s" % cache_path
    built = time.strftime("%Y-%m-%d %H:%M:%S")
    np.savez_compressed(cache_path, key=key, xy=xy, off=off, hyriv=np.asarray(hy, np.int64), ord=np.asarray(od, np.int32), upland=np.asarray(up, np.float64),
                        built=built, source="p2_config.P1_HYRIV_SHP polylines (HYRIV_ID join) with ord and upland from p2_config.P1_REACHES_NPZ")
    _log(log, "river cache built in %.1f s: %s reaches, %s vertices, %d in-box shapes without reach-table attributes skipped; %s" % (
        time.time() - t0, FS.fmt_thousands(len(lines)), FS.fmt_thousands(len(xy)), n_no_attr, cache_path))
    return dict(lines=lines, hyriv=np.asarray(hy, np.int64), ord=np.asarray(od, np.int32), upland=np.asarray(up, np.float64),
                meta=dict(built=built, n=len(lines)), cache=cache_path)


def draw_rivers(ax, rivers, min_upland_km2=1000.0, min_order=None, holes=(), colour=None, lw=0.4, zorder=Z_RIVER, alpha=1.0):
    """Vector river lines (reaches with upland >= min_upland_km2 and, if given, Strahler order >= min_order), cut under the legend
    boxes in holes; tagged GID_BASEMAP. Returns dict(reaches, vertices, cut)."""
    from matplotlib.collections import LineCollection
    m = rivers["upland"] >= float(min_upland_km2)
    if min_order is not None:
        m &= rivers["ord"] >= int(min_order)
    lines = [rivers["lines"][k] for k in np.flatnonzero(m)]
    lines, n_cut = cut_lines(lines, holes)
    lc = LineCollection(lines, colors=colour or NEUTRALS["river"], linewidths=lw, zorder=zorder, alpha=alpha, capstyle="round", joinstyle="round", gid=GID_BASEMAP)
    ax.add_collection(lc)
    return dict(reaches=int(m.sum()), vertices=int(sum(len(l) for l in lines)), cut=int(n_cut))


def load_dams(min_km3=0.3, box=BOX_DEFAULT):
    """Dams of p2_config.P1_DAMS_BBOX (GDW v1.0 plus supplement) with a capacity of at least min_km3 inside the box, sorted by capacity."""
    import csv
    W, E, S, N = box; out = []
    with open(C.P1_DAMS_BBOX, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            try:
                cap = float(r["capacity_km3"]); lon = float(r["lon"]); lat = float(r["lat"])
            except (ValueError, KeyError):
                continue
            if np.isfinite(cap) and cap >= min_km3 and W <= lon <= E and S <= lat <= N:
                out.append(dict(name=r.get("name", ""), cap_km3=cap, lon=lon, lat=lat, country=r.get("country", "")))
    out.sort(key=lambda d: -d["cap_km3"])
    return out


# ------------------------------------------------------------------------------------------------ basemap
def draw_basemap(ax, coast, box=None, land=None, sea=None, coast_colour=None, coast_lw=0.45, xtick_step=2, ytick_step=1, log=None):
    """Sea background, land raster from the mask (rasterised in the PDF), vector coastline, degree ticks '30° E', aspect at 39° N,
    boxed panel, rasterisation threshold. No border line of any kind. Returns counts for the notes."""
    from matplotlib.collections import LineCollection
    W, E, S, N = box or coast["box"]
    land_c = land or NEUTRALS["land"]; sea_c = sea or NEUTRALS["sea"]
    ax.set_facecolor(sea_c)
    glat, glon, mask = coast["glat"], coast["glon"], coast["land"]
    from matplotlib.colors import to_rgba
    lc_rgba = np.asarray(np.round(np.asarray(to_rgba(land_c)) * 255), dtype=np.uint8)
    fig = ax.figure
    ax.set_xlim(W, E); ax.set_ylim(S, N); ax.set_aspect(ASPECT); ax.apply_aspect()
    pos = ax.get_position()                               # aspect-adjusted axes box: the output pixel grid of the land raster
    wpx = max(int(round(pos.width * fig.get_figwidth() * fig.dpi)), 2); hpx = max(int(round(pos.height * fig.get_figheight() * fig.dpi)), 2)
    alpha, rrec = land_raster(coast, (W, E, S, N), (hpx, wpx))
    if not rrec["connectivity"]["ok"]:
        raise AssertionError("a strait is closed on the land raster of the axes: %s" % rrec["connectivity"])
    rgba = np.zeros((hpx, wpx, 4), dtype=np.uint8)
    rgba[..., :3] = lc_rgba[:3]; rgba[..., 3] = alpha
    im = ax.imshow(rgba, extent=(W, E, S, N), origin="lower", interpolation="nearest", aspect="auto", zorder=Z_LAND, gid=GID_BASEMAP)
    im.set_rasterized(True)
    ax._p2_land_raster = dict(box=(W, E, S, N), record=rrec)
    ax.add_collection(LineCollection(coast["segments"], colors=coast_colour or NEUTRALS["coast"], linewidths=coast_lw, zorder=Z_COAST,
                                     capstyle="round", joinstyle="round", gid=GID_BASEMAP))
    ax.set_xlim(W, E); ax.set_ylim(S, N); ax.set_aspect(ASPECT)
    ax.xaxis.set_major_formatter(FS.deg_formatter("x")); ax.yaxis.set_major_formatter(FS.deg_formatter("y"))
    ax.set_xticks(np.arange(np.ceil(W), E + 1e-9, xtick_step)); ax.set_yticks(np.arange(np.ceil(S), N + 1e-9, ytick_step))
    ax.tick_params(labelsize=FS_BASE, length=2.5, pad=1.5)
    box_panel(ax)
    n_v = int(sum(len(s) for s in coast["segments"]))
    _log(log, "basemap: mask %d x %d pixels drawn as a land raster of %d x %d output pixels (%s mask pixels per output pixel), straits %s, sea links %s; %d coast segments with %s vertices, box %s" % (
        mask.shape[1], mask.shape[0], wpx, hpx, rrec["mask_px_per_output_px"], rrec["straits"], rrec["connectivity"]["open"], len(coast["segments"]), FS.fmt_thousands(n_v), (W, E, S, N)))
    return dict(mask_px=(int(mask.shape[1]), int(mask.shape[0])), coast_segments=len(coast["segments"]), coast_vertices=n_v, box=(W, E, S, N),
                land_raster_px=(int(wpx), int(hpx)), land_raster=rrec)


def _bins(centres, lo, hi, n):
    """(selected indices, reduceat starts) of sorted mask pixel centres in n equal output bins of [lo, hi]; None when a bin is empty."""
    c = np.asarray(centres, dtype=np.float64)
    k = np.floor((c - lo) / (hi - lo) * n).astype(np.int64)
    sel = np.flatnonzero((k >= 0) & (k < n))
    ks = k[sel]
    if ks.size == 0 or np.any(np.diff(ks) < 0):
        return None
    starts = np.flatnonzero(np.r_[True, np.diff(ks) != 0])
    if len(starts) != n or not np.array_equal(ks[starts], np.arange(n)):
        return None
    return sel, starts


def sea_links(alpha, seed_rc):
    """4-neighbour sea components of a land alpha raster (sea: alpha at most SEA_ALPHA_MAX) and, for every strait of STRAIT_LINKS whose
    two seeds are given as (row, column), whether both seeds lie in the same sea component."""
    from scipy import ndimage
    lab, n = ndimage.label(np.asarray(alpha) <= SEA_ALPHA_MAX)
    h, w = lab.shape
    ids = {k: (int(lab[r, c]) if 0 <= r < h and 0 <= c < w else -1) for k, (r, c) in seed_rc.items()}
    links = {st: bool(ids[a] > 0 and ids[a] == ids[b]) for st, a, b in STRAIT_LINKS if a in ids and b in ids}
    return dict(components=int(n), seed_labels=ids, open=links, ok=bool(all(links.values())), tested=len(links))


def land_raster(coast, box, shape):
    """Land alpha of the mask on the output pixel grid of the box (shape = (rows south to north, columns west to east)): the land share
    of the mask pixels of each output pixel, except inside STRAIT_BOXES_DEG, where a pixel is water when any of its mask pixels is water
    (minimum filter) and the water is then dilated by STRAIT_DILATE_PX pixels. Returns (alpha uint8, record with the sea links)."""
    from scipy import ndimage
    W, E, S, N = box; hpx, wpx = shape
    bx = _bins(coast["glon"], W, E, wpx); by = _bins(coast["glat"], S, N, hpx)
    if bx is None or by is None:
        raise ValueError("output raster %s is finer than the land mask of the box %s" % (shape, box))
    (sx, stx), (sy, sty) = bx, by
    sub = coast["land"][np.ix_(sy, sx)].astype(np.float32)
    tot = np.add.reduceat(np.add.reduceat(sub, stx, axis=1), sty, axis=0)
    nx = np.diff(np.r_[stx, len(sx)]).astype(np.float32); ny = np.diff(np.r_[sty, len(sy)]).astype(np.float32)
    cnt = ny[:, None] * nx[None, :]
    frac = tot / cnt
    all_land = tot >= cnt - 0.5
    rec = dict(shape=(int(hpx), int(wpx)), mask_px_per_output_px=(round(float(nx.mean()), 2), round(float(ny.mean()), 2)), straits={})
    for name, (x0, y0, x1, y1) in STRAIT_BOXES_DEG.items():
        c0 = max(int(np.floor((x0 - W) / (E - W) * wpx)), 0); c1 = min(int(np.ceil((x1 - W) / (E - W) * wpx)), wpx)
        r0 = max(int(np.floor((y0 - S) / (N - S) * hpx)), 0); r1 = min(int(np.ceil((y1 - S) / (N - S) * hpx)), hpx)
        if c1 - c0 < 3 or r1 - r0 < 3:
            continue
        win = frac[r0:r1, c0:c1]
        water = ~all_land[r0:r1, c0:c1]
        n_min = int(np.sum(water & (win > SEA_ALPHA_MAX / 255.0)))
        if STRAIT_DILATE_PX > 0:
            water = ndimage.binary_dilation(water, structure=np.ones((3, 3), bool), iterations=STRAIT_DILATE_PX)
        n_tot = int(np.sum(water & (win > SEA_ALPHA_MAX / 255.0)))
        win[water] = 0.0
        rec["straits"][name] = dict(rows=(r0, r1), cols=(c0, c1), opened_by_min_filter=n_min, opened_total=n_tot)
    alpha = np.round(np.clip(frac, 0.0, 1.0) * 255.0).astype(np.uint8)
    seeds = {k: (int((lat - S) / (N - S) * hpx), int((lon - W) / (E - W) * wpx)) for k, (lon, lat) in STRAIT_SEEDS.items() if W < lon < E and S < lat < N}
    rec["connectivity"] = sea_links(alpha, seeds)
    return alpha, rec


def rasterise_dense(ax, zorder=RASTER_ZORDER):
    """set_rasterized(True) on every drawable artist of ax with zorder below the threshold (land raster, dense meshes, point clouds);
    the axis, spines and the axes patch are never touched. Returns the list of (artist type, zorder) rasterised, for the notes."""
    from matplotlib.spines import Spine
    from matplotlib.axis import Axis
    below = []
    for a in ax.get_children():
        if isinstance(a, (Spine, Axis)) or a is ax.patch or not hasattr(a, "set_rasterized"):
            continue
        if a.get_zorder() < zorder:
            a.set_rasterized(True)
            below.append((type(a).__name__, round(float(a.get_zorder()), 2)))
    return below


def legend_zones(box=None):
    """Legend zones clipped to the figure box; zones that vanish are dropped."""
    W, E, S, N = box or BOX_DEFAULT
    out = {}
    for k, (x0, y0, x1, y1) in LEGEND_ZONES_DEG.items():
        cx0, cy0, cx1, cy1 = max(x0, W), max(y0, S), min(x1, E), min(y1, N)
        if cx1 - cx0 > 0.3 and cy1 - cy0 > 0.3:
            out[k] = (cx0, cy0, cx1, cy1)
    return out


def zone_of(box_deg, zones):
    """Name of the zone that fully holds the degree box, or None."""
    x0, y0, x1, y1 = box_deg
    for k, (zx0, zy0, zx1, zy1) in zones.items():
        if x0 >= zx0 - 1e-9 and y0 >= zy0 - 1e-9 and x1 <= zx1 + 1e-9 and y1 <= zy1 + 1e-9:
            return k
    return None


# ------------------------------------------------------------------------------------------------ keys inside deg boxes
def key_text(ax, lon, lat, s, ha="left", va="center", fs=FS_LEGEND, zorder=Z_KEY + 1, **kw):
    return ax.text(lon, lat, s, ha=ha, va=va, fontsize=fs, zorder=zorder, gid=GID_LEGEND, **kw)


def key_line(ax, lon0, lon1, lat, colour, lw, ls="-", zorder=Z_KEY + 1):
    from matplotlib.lines import Line2D
    ln = Line2D([lon0, lon1], [lat, lat], color=colour, linewidth=lw, linestyle=ls, zorder=zorder, gid=GID_LEGEND)
    ax.add_line(ln)
    return ln


def key_marker(ax, lon, lat, style, zorder=Z_KEY + 1):
    """One marker of a scatter style dict (p2_figstyle.mouth_style / overlay_style) inside a key."""
    st = dict(style); st["zorder"] = zorder
    return ax.scatter([lon], [lat], gid=GID_LEGEND, **st)


def deg_colorbar(ax, cmap, vmin, vmax, lon0, lat0, lon1, lat1, ticks, label=None, fmt="%g", n=64, fs=FS_LEGEND, zorder=Z_KEY + 1,
                 orientation="horizontal", tick_len_deg=0.05, pad_deg=0.03, label_side="top"):
    """Colour bar as n vector rectangles inside the map (degrees): horizontal (ticks and labels below, label above) or vertical (ticks
    and labels to the right; label above, or rotated on the left with label_side='left', which fits the narrow Georgian corner at 12
    cm); tagged GID_LEGEND. Returns the degree box that the bar, its tick labels and its label occupy, measured from the rendered
    text extents (use it to size the deg_box)."""
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Rectangle
    cm_ = FS.cmap(cmap) if isinstance(cmap, str) else cmap
    if orientation == "horizontal":
        xs = np.linspace(lon0, lon1, n + 1)
        quads = [[(xs[i], lat0), (xs[i + 1], lat0), (xs[i + 1], lat1), (xs[i], lat1)] for i in range(n)]
    else:
        ys = np.linspace(lat0, lat1, n + 1)
        quads = [[(lon0, ys[i]), (lon1, ys[i]), (lon1, ys[i + 1]), (lon0, ys[i + 1])] for i in range(n)]
    cols = cm_((np.arange(n) + 0.5) / n)
    ax.add_collection(PolyCollection(quads, facecolors=cols, edgecolors=cols, linewidths=0.2, zorder=zorder, gid=GID_LEGEND, antialiased=False))
    ax.add_patch(Rectangle((lon0, lat0), lon1 - lon0, lat1 - lat0, fill=False, edgecolor="black", linewidth=0.5, zorder=zorder + 0.1, gid=GID_LEGEND))
    texts = []
    for v in ticks:
        f = (float(v) - vmin) / (vmax - vmin)
        if orientation == "horizontal":
            x = lon0 + f * (lon1 - lon0)
            ax.plot([x, x], [lat0 - tick_len_deg, lat0], color="black", linewidth=0.5, zorder=zorder + 0.1, gid=GID_LEGEND)
            texts.append(key_text(ax, x, lat0 - tick_len_deg - pad_deg, fmt % v, ha="center", va="top", fs=fs, zorder=zorder + 0.1))
        else:
            y = lat0 + f * (lat1 - lat0); tl = tick_len_deg * ASPECT
            ax.plot([lon1, lon1 + tl], [y, y], color="black", linewidth=0.5, zorder=zorder + 0.1, gid=GID_LEGEND)
            texts.append(key_text(ax, lon1 + tl + pad_deg * ASPECT, y, fmt % v, ha="left", va="center", fs=fs, zorder=zorder + 0.1))
    fig = ax.figure
    if label and orientation != "horizontal" and label_side == "left":
        texts.append(key_text(ax, lon0 - pad_deg * ASPECT, 0.5 * (lat0 + lat1), label, ha="right", va="center", fs=fs, zorder=zorder + 0.1, rotation=90))
    elif label and label_side == "left":                     # horizontal bar: label on the same line, left of the bar
        texts.append(key_text(ax, lon0 - 2 * pad_deg * ASPECT, 0.5 * (lat0 + lat1), label, ha="right", va="center", fs=fs, zorder=zorder + 0.1))
    elif label:
        y_lab = lat1 + pad_deg
        if orientation != "horizontal" and texts:            # clear the top tick label, which sits beside the bar top
            tb = _text_box_deg(fig, ax, texts[-1]); y_lab = max(y_lab, tb[3] + pad_deg)
        texts.append(key_text(ax, 0.5 * (lon0 + lon1), y_lab, label, ha="center", va="bottom", fs=fs, zorder=zorder + 0.1))
    bxs = [(lon0, lat0, lon1, lat1)] + [_text_box_deg(fig, ax, t) for t in texts]
    if orientation == "horizontal":
        bxs.append((lon0, lat0 - tick_len_deg, lon1, lat0))
    else:
        bxs.append((lon0, lat0, lon1 + tick_len_deg * ASPECT, lat1))
    return (min(b[0] for b in bxs) - 0.02, min(b[1] for b in bxs) - 0.02, max(b[2] for b in bxs) + 0.02, max(b[3] for b in bxs) + 0.02)


# ------------------------------------------------------------------------------------------------ mouths
def draw_mouths(ax, rows, s=None, size_by_upland=False, dam_overlay=True, zorder_shift=0.0):
    """Mouth markers of master table rows in the p2_figstyle convention: fill by membership, shape by the highest-priority flag
    (lagoon sensitivity diamond, distant pairing square, incomplete basin downward triangle, else circle), sea colour, and the
    dam-regulated glyph at the centre. Returns counts per membership class, per shape flag and dams."""
    counts = {}
    groups = {}
    for r in rows:
        cls = FS.mouth_class(r); shape_flag = FS.mouth_shape_flag(r)
        st = FS.mouth_style(r, s=FS.marker_size_upland(float(r["upland_km2"])) if size_by_upland else s)
        groups.setdefault((cls, st["marker"]), []).append((float(r["lon_mouth"]), float(r["lat_mouth"]), st))
        counts[cls] = counts.get(cls, 0) + 1
        if shape_flag:
            counts[shape_flag] = counts.get(shape_flag, 0) + 1
    for (cls, marker), items in groups.items():
        st0 = items[0][2]
        ax.scatter([i[0] for i in items], [i[1] for i in items], s=[i[2]["s"] for i in items], marker=marker,
                   c=[i[2]["facecolor"] for i in items], edgecolors=[i[2]["edgecolor"] for i in items], linewidths=st0["linewidth"], zorder=st0["zorder"] + zorder_shift)
    if dam_overlay:
        pts = [(float(r["lon_mouth"]), float(r["lat_mouth"])) for r in rows if "dam" in FS.mouth_flags(r)]
        if pts:
            st = FS.overlay_style("dam")
            ax.scatter([p[0] for p in pts], [p[1] for p in pts], marker=st["marker"], s=st["s"], c=st["facecolor"], edgecolors=st["edgecolor"],
                       linewidths=st["linewidth"], zorder=st["zorder"] + zorder_shift)
            counts["dam"] = len(pts)
    return counts


def key_mouth_entries(ax, lon, lat_rows, entries, dx_text=0.2, sea="Black Sea"):
    """Key rows (marker plus label) for p2_figstyle.key_entries() items at longitude lon and the latitudes lat_rows; tagged legend."""
    for (lab, style), la in zip(entries, lat_rows):
        st = dict(style)
        for k_ in ("facecolor", "edgecolor"):
            if st.get(k_) == "sea":
                st[k_] = FS.sea_colour(sea)
        key_marker(ax, lon, la, st); key_text(ax, lon + dx_text, la, lab)


# ------------------------------------------------------------------------------------------------ sea labels
def _text_box_deg(fig, ax, t):
    ax.apply_aspect()                                     # the aspect-adjusted axes position sets the data-to-pixel scale
    bb = t.get_window_extent(fig.canvas.get_renderer())
    (x0, y0), (x1, y1) = ax.transData.inverted().transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
    return float(x0), float(y0), float(x1), float(y1)


def place_sea_labels(fig, ax, coast, which=None, fs=FS_LEGEND, colour=None, avoid=None, avoid_margin_deg=0.15, step_deg=0.05, box=None, allow_land=True,
                     sea_min=0.995, halo=False, log=None):
    """Draw the sea names so that every rendered text box covers sea pixels of the mask (fraction at least sea_min; the default 0.995
    tolerates islets of a few pixels in the island-rich Aegean, and the fraction is recorded) and keeps avoid_margin_deg from every
    point in avoid (mouths, stations); the one-line name is tried first, then the two-line form, then the short form. When no
    position exists and the entry has a land_region (Sea of Marmara), the same search runs on land beside the sea (all land pixels)
    and the result records on_land. A label without any position is not drawn.
    Returns {master label: dict(placed, text, lon, lat, on_land, sea_fraction, box, moved)}."""
    W, E, S, N = box or coast["box"]
    avoid = np.asarray(avoid, dtype=np.float64).reshape(-1, 2) if avoid is not None and len(avoid) else None

    import matplotlib.patheffects as pe
    halo_fx = [pe.withStroke(linewidth=1.6, foreground="white")] if halo else None   # for labels over a dense field

    def try_place(text, prefer, region, want):
        px, py = prefer; rx0, ry0, rx1, ry1 = region
        t = ax.text(px, py, text, ha="center", va="center", fontsize=fs, color=colour or NEUTRALS["sea_text"], zorder=Z_SEALABEL, gid=GID_BASEMAP, linespacing=1.0,
                    path_effects=halo_fx)
        x0, y0, x1, y1 = _text_box_deg(fig, ax, t)
        hw, hh = 0.5 * (x1 - x0) + 0.04, 0.5 * (y1 - y0) + 0.03
        cx = np.arange(rx0 + hw, rx1 - hw + 1e-9, step_deg); cy = np.arange(ry0 + hh, ry1 - hh + 1e-9, step_deg)
        cands = [(px, py)] + [(float(a), float(b)) for a in cx for b in cy]
        cands = [(a, b) for a, b in cands if a - hw >= W and a + hw <= E and b - hh >= S and b + hh <= N]
        cands.sort(key=lambda c: (c[0] - px) ** 2 + ((c[1] - py) * ASPECT) ** 2)
        need = sea_min if want == "sea" else 1.0 - 1e-9
        for a, b in cands:
            if mask_fraction(coast, a - hw, b - hh, a + hw, b + hh, want) < need:
                continue
            if avoid is not None:
                dx = np.clip(np.abs(avoid[:, 0] - a) - hw, 0, None); dy = np.clip(np.abs(avoid[:, 1] - b) - hh, 0, None)
                if np.hypot(dx, dy).min() < avoid_margin_deg:
                    continue
            t.set_position((a, b))
            return dict(placed=True, text=text.replace("\n", " "), lon=a, lat=b, on_land=(want == "land"),
                        sea_fraction=mask_fraction(coast, a - hw, b - hh, a + hw, b + hh, "sea"), box=(a - hw, b - hh, a + hw, b + hh),
                        moved=bool(abs(a - px) > 1e-9 or abs(b - py) > 1e-9))
        t.remove()
        return None

    out = {}
    for key in (which or list(SEA_LABELS)):
        spec = SEA_LABELS[key]
        variants = [v for v in (spec.get("text"), spec.get("two_line"), spec.get("short")) if v]
        searches = [("sea", spec["prefer"], spec["region"])]
        if allow_land and spec.get("land_region"):
            searches.append(("land", spec["land_prefer"], spec["land_region"]))
        done = None
        for want, prefer, region in searches:
            for text in variants:
                done = try_place(text, prefer, region, want)
                if done:
                    break
            if done:
                break
        out[key] = done or dict(placed=False, text=None, on_land=False)
        _log(log, "sea label %s: %s" % (key, ("%s at %.2f E %.2f N (%s, sea fraction %.3f%s)" % (
            done["text"], done["lon"], done["lat"], "on land beside the sea" if done["on_land"] else "in the sea", done["sea_fraction"], ", moved" if done["moved"] else ""))
            if done else "not placed"))
    return out


# ------------------------------------------------------------------------------------------------ layout checks
def _classify(ax):
    from matplotlib.spines import Spine
    from matplotlib.axis import Axis
    basemap, legend, letter, data = [], [], [], []
    for a in ax.get_children():
        if isinstance(a, (Spine, Axis)) or a is ax.patch:
            continue
        g = a.get_gid()
        (basemap if g == GID_BASEMAP else legend if g == GID_LEGEND else letter if g == GID_LETTER else data).append(a)
    return basemap, legend, letter, data


def _render(fig):
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba(), dtype=np.uint8)[..., :3].copy()


def _px_region(fig, ax, box_deg, pad_px=0):
    H = fig.canvas.get_width_height()[1]
    (x0, y0), (x1, y1) = ax.transData.transform([[box_deg[0], box_deg[1]], [box_deg[2], box_deg[3]]])
    c0, c1 = int(np.floor(min(x0, x1))) - pad_px, int(np.ceil(max(x0, x1))) + pad_px
    r0, r1 = int(np.floor(H - max(y0, y1))) - pad_px, int(np.ceil(H - min(y0, y1))) + pad_px
    return slice(max(r0, 0), max(r1, 0)), slice(max(c0, 0), max(c1, 0))


def check_layout(fig, ax, boxes, coast, zones=None, require_zone=True, pad_px=1, sea_colour=None, log=None):
    """Pixel-level check of legend boxes (dict name -> degree box) and panel letters of ax; see the module docstring, item 6.
    Returns dict(legends={name: ...}, letters={text: ...}, ok=bool, renders=3, dpi=fig.dpi)."""
    from matplotlib.colors import to_rgb
    from matplotlib.transforms import Bbox
    zones = zones if zones is not None else legend_zones(coast["box"])
    basemap, legend, letter, data = _classify(ax)
    vis = {id(a): a.get_visible() for a in legend + letter + data}
    try:
        for a in legend + letter + data:
            a.set_visible(False)
        B = _render(fig)                                  # basemap only
        for a in data:
            a.set_visible(vis[id(a)])
        D = _render(fig)                                  # basemap plus data
    finally:
        for a in legend + letter + data:
            a.set_visible(vis[id(a)])
    fig.canvas.draw()                                     # everything, so that letter boxes and window extents are current
    ren = fig.canvas.get_renderer()
    sea_rgb = np.asarray(np.round(np.asarray(to_rgb(sea_colour or ax.get_facecolor())) * 255), dtype=np.int64)
    H = fig.canvas.get_width_height()[1]
    out = dict(legends={}, letters={}, dpi=float(fig.dpi), renders=3)
    ok_all = True
    for name, bd in boxes.items():
        rs, cs = _px_region(fig, ax, bd, pad_px)
        n_data = int(np.any(B[rs, cs] != D[rs, cs], axis=-1).sum())
        n_sea = int(np.all(np.abs(B[rs, cs].astype(np.int64) - sea_rgb) <= 8, axis=-1).sum())
        lf = mask_fraction(coast, *bd, want="land")
        zn = zone_of(bd, zones)
        (x0, y0), (x1, y1) = ax.transData.transform([[bd[0], bd[1]], [bd[2], bd[3]]])
        hits = data_hits(ax, Bbox([[min(x0, x1), min(y0, y1)], [max(x0, x1), max(y0, y1)]]), pad=float(pad_px))
        ok = (n_data == 0) and (n_sea == 0) and (lf >= 1.0 - 1e-9) and (hits == 0) and (zn is not None or not require_zone)
        ok_all &= ok
        out["legends"][name] = dict(box=tuple(float(v) for v in bd), zone=zn, land_fraction=lf, n_sea_px=n_sea, n_data_px=n_data, n_data_hits=hits, ok=bool(ok))
        _log(log, "legend %s %s: zone %s, land %.3f, sea px %d, data px %d, data hits %d -> %s" % (name, tuple(round(v, 2) for v in bd), zn, lf, n_sea, n_data, hits, "ok" if ok else "NOT OK"))
    for t in letter:
        if not hasattr(t, "get_bbox_patch") or t.get_bbox_patch() is None:
            continue
        bb = t.get_bbox_patch().get_window_extent(ren)
        rs = slice(max(int(np.floor(H - bb.y1)) - pad_px, 0), int(np.ceil(H - bb.y0)) + pad_px)
        cs = slice(max(int(np.floor(bb.x0)) - pad_px, 0), int(np.ceil(bb.x1)) + pad_px)
        n_data = int(np.any(B[rs, cs] != D[rs, cs], axis=-1).sum())
        hits = data_hits(ax, bb, pad=float(pad_px))
        ok = (n_data == 0) and (hits == 0)
        ok_all &= ok
        (x0, y0), (x1, y1) = ax.transData.inverted().transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
        out["letters"][t.get_text()] = dict(box=(float(x0), float(y0), float(x1), float(y1)), n_data_px=n_data, n_data_hits=hits, ok=bool(ok))
        _log(log, "panel letter %s: data px %d, data hits %d -> %s" % (t.get_text(), n_data, hits, "ok" if ok else "NOT OK"))
    # every legend artist inside one of the declared boxes; no two legend texts overlapping
    from matplotlib.text import Text
    from itertools import combinations
    box_px = []
    for name, bd in boxes.items():
        (x0, y0), (x1, y1) = ax.transData.transform([[bd[0], bd[1]], [bd[2], bd[3]]])
        box_px.append((name, Bbox([[min(x0, x1), min(y0, y1)], [max(x0, x1), max(y0, y1)]])))
    tol = 1.5; outside, texts = [], []
    for a in legend:
        try:
            e = a.get_window_extent(ren)
        except Exception:
            continue
        if e is None or not np.all(np.isfinite([e.x0, e.y0, e.x1, e.y1])) or e.width < 0:
            continue
        if isinstance(a, Text) and a.get_text().strip():
            texts.append((a.get_text(), e))
        if not any(e.x0 >= b.x0 - tol and e.x1 <= b.x1 + tol and e.y0 >= b.y0 - tol and e.y1 <= b.y1 + tol for _, b in box_px):
            outside.append("%s %r" % (type(a).__name__, a.get_text() if isinstance(a, Text) else ""))
    def _ink(e):                                          # text extents include the line spacing above and below the glyphs
        dy = 0.12 * e.height; dx = 0.5
        return Bbox([[e.x0 + dx, e.y0 + dy], [e.x1 - dx, e.y1 - dy]])
    overlaps = [(t1, t2) for (t1, e1), (t2, e2) in combinations(texts, 2) if _ink(e1).overlaps(_ink(e2))]
    ok = not outside and not overlaps
    ok_all &= ok
    out["legend_artists"] = dict(n=len(legend), n_outside=len(outside), outside=outside[:12], n_text_overlaps=len(overlaps), overlaps=overlaps[:12], ok=bool(ok))
    _log(log, "legend artists: %d, outside the declared boxes %d%s, text overlaps %d%s -> %s" % (
        len(legend), len(outside), (" (%s)" % "; ".join(outside[:6])) if outside else "", len(overlaps), (" (%s)" % "; ".join("%s / %s" % o for o in overlaps[:4])) if overlaps else "",
        "ok" if ok else "NOT OK"))
    out["ok"] = bool(ok_all)
    return out


def assert_layout_ok(checks):
    bad = [k for k, r in checks["legends"].items() if not r["ok"]] + ["letter " + k for k, r in checks["letters"].items() if not r["ok"]]
    if "legend_artists" in checks and not checks["legend_artists"]["ok"]:
        bad.append("legend artists outside %d, text overlaps %d" % (checks["legend_artists"]["n_outside"], checks["legend_artists"]["n_text_overlaps"]))
    if bad:
        raise AssertionError("layout check failed for %s" % bad)
    return True


# ------------------------------------------------------------------------------------------------ export
def _fitz():
    try:
        import pymupdf as fitz
    except ImportError:
        import fitz
    return fitz


def live_texts(fig):
    """Visible, non-empty Text artists that are drawn: tick labels count only for the ticks inside the view limits (stale tick
    objects outside the limits keep their last position and would look cut by the figure edge)."""
    from matplotlib.text import Text
    from matplotlib.axis import Axis
    live, tick_ids = [], set()
    for axis in fig.findobj(Axis):
        lo, hi = sorted(axis.get_view_interval()); tol = 1e-9 * (hi - lo)
        for tick in list(axis.get_major_ticks()) + list(axis.get_minor_ticks()):
            tick_ids.add(id(tick.label1)); tick_ids.add(id(tick.label2))
            if lo - tol <= tick.get_loc() <= hi + tol:              # ticks outside the view limits are not drawn
                live += [tick.label1, tick.label2]
    out = [t for t in fig.findobj(Text) if id(t) not in tick_ids] + live
    return [t for t in out if t.get_visible() and t.get_text().strip()]


def inspect_png(path):
    from PIL import Image
    with Image.open(path) as im:
        w, h = im.size; dpi = im.info.get("dpi")
    return dict(px=(int(w), int(h)), dpi=(float(dpi[0]), float(dpi[1])) if dpi else None, bytes=os.path.getsize(path))


def inspect_pdf(path, min_image_cm=0.5):
    fitz = _fitz()
    doc = fitz.open(path)
    try:
        pg = doc[0]
        wcm, hcm = pg.rect.width / 72 * 2.54, pg.rect.height / 72 * 2.54
        fonts, not_emb = [], []
        for pno in range(doc.page_count):
            for ft in doc[pno].get_fonts(full=True):
                fonts.append(ft[3])
                if ft[1] == "n/a" and ft[2] != "Type3":
                    not_emb.append(ft[3])
        fams = sorted(set(FS.font_family_key(f) for f in fonts))
        images = []
        for info in pg.get_image_info(xrefs=True):
            x0, y0, x1, y1 = info["bbox"]; wpt, hpt = abs(x1 - x0), abs(y1 - y0)
            if wpt / 72 * 2.54 < min_image_cm or hpt / 72 * 2.54 < min_image_cm:
                continue
            images.append(dict(px=(info["width"], info["height"]), dpi=(info["width"] / (wpt / 72.0), info["height"] / (hpt / 72.0))))
        sizes = []
        for b in pg.get_text("dict")["blocks"]:
            for l in b.get("lines", []):
                for s in l["spans"]:
                    if s["text"].strip():
                        sizes.append(float(s["size"]))
        text = "".join(doc[p].get_text() for p in range(doc.page_count))
        return dict(page_cm=(wcm, hcm), n_pages=doc.page_count, fonts=sorted(set(fonts)), font_families=fams, not_embedded=sorted(set(not_emb)),
                    images=images, span_sizes=(min(sizes), max(sizes)) if sizes else None, text=text, bytes=os.path.getsize(path))
    finally:
        doc.close()


def pdf_land_raster_check(fig, pdf_path):
    """For every axes whose land was drawn by draw_basemap: the PDF raster image that covers the axes is read with its soft mask (land
    alpha), the seeds of STRAIT_SEEDS are located through the axes transform, and sea_links tests the straits on the exported raster.
    Returns [dict(axes, image_px, components, open, ok, tested)]."""
    tagged = [a for a in fig.axes if getattr(a, "_p2_land_raster", None)]
    if not tagged:
        return []
    fitz = _fitz()
    fig.canvas.draw()
    k = 72.0 / fig.dpi
    out = []
    doc = fitz.open(pdf_path)
    try:
        pg = doc[0]; ph = pg.rect.height
        smask = {im[0]: im[1] for im in pg.get_images(full=True)}
        infos = pg.get_image_info(xrefs=True)
        for i_ax, ax in enumerate(tagged):
            e = ax.get_window_extent()
            a_pt = (e.x0 * k, ph - e.y1 * k, e.x1 * k, ph - e.y0 * k)
            area = (a_pt[2] - a_pt[0]) * (a_pt[3] - a_pt[1])
            best = None
            for inf in infos:
                x0, y0, x1, y1 = inf["bbox"]
                ov = max(0.0, min(x1, a_pt[2]) - max(x0, a_pt[0])) * max(0.0, min(y1, a_pt[3]) - max(y0, a_pt[1]))
                if ov >= 0.9 * area and (best is None or ov > best[0]):
                    best = (ov, inf)
            if best is None:
                out.append(dict(axes=i_ax, ok=False, open={}, tested=0, reason="no raster image covers the axes"))
                continue
            inf = best[1]; sm = smask.get(inf["xref"], 0)
            if not sm:
                out.append(dict(axes=i_ax, ok=False, open={}, tested=0, reason="raster image without a soft mask (land alpha unknown)"))
                continue
            pm = fitz.Pixmap(doc, sm)
            alpha = np.frombuffer(pm.samples, dtype=np.uint8).reshape(pm.height, pm.width, pm.n)[..., 0]
            h, w = alpha.shape; x0, y0, x1, y1 = inf["bbox"]
            W, E, S, N = ax._p2_land_raster["box"]
            rc = {}
            for name, (lon, lat) in STRAIT_SEEDS.items():
                if W < lon < E and S < lat < N:
                    px, py = ax.transData.transform((lon, lat))
                    rc[name] = (int((ph - py * k - y0) / (y1 - y0) * h), int((px * k - x0) / (x1 - x0) * w))
            con = sea_links(alpha, rc)
            out.append(dict(axes=i_ax, image_px=(int(w), int(h)), components=con["components"], open=con["open"], ok=con["ok"], tested=con["tested"]))
    finally:
        doc.close()
    return out


def assert_clear_of_frame(fig, log=None, edge_pt=0.4, gap_px=1.0):
    """Every drawn text (window extent) stays gap_px clear of the inner edge of the outer frame stroke of outer_frame (FRAME_LW wide,
    edge_pt inside the figure edge); export_figure tests only the figure edge. Returns dict(inset_px, n_texts, min_margin_px)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); Wpx, Hpx = fig.canvas.get_width_height()
    inset = (FRAME_LW + edge_pt) * fig.dpi / 72.0 + gap_px
    bad, margins = [], []
    for t in live_texts(fig):
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue
        m = min(e.x0, e.y0, Wpx - e.x1, Hpx - e.y1)
        margins.append(m)
        if m < inset:
            bad.append((t.get_text().replace("\n", " "), round(float(m), 1)))
    _log(log, "frame clearance: inset %.1f px (stroke inner edge plus %.1f px), %d texts, smallest margin %.1f px, %d inside the band%s" % (
        inset, gap_px, len(margins), min(margins) if margins else float("nan"), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("text inside the outer frame band (move it inward): %s" % bad[:8])
    return dict(inset_px=round(inset, 2), n_texts=len(margins), min_margin_px=round(float(min(margins)), 2) if margins else None)


def export_figure(fig, name, figures_dir=None, dpi=DPI, log=None, expect_width_cm=None, pdf_max=FS.PDF_MAX_BYTES, png_max=FS.OTHER_MAX_BYTES, metadata=None):
    """Write <figures_dir>/<name>_v<k>.png (dpi) and .pdf (raster layers at dpi, TrueType fonts embedded) at the first free k;
    assert the house and earlier layout rules that can be checked on the files; return the record for p2_figstyle.write_notes."""
    from matplotlib.text import Text
    figures_dir = figures_dir or C.FIGURES
    os.makedirs(figures_dir, exist_ok=True)
    stem = os.path.join(figures_dir, name)
    k = fresh_version(stem)
    png, pdf, notes = "%s_v%d.png" % (stem, k), "%s_v%d.pdf" % (stem, k), "%s_v%d_notes.md" % (stem, k)
    FS.assert_no_dashes(fig); FS.assert_font_sizes(fig)
    w_cm, h_cm = fig.get_size_inches()[0] * 2.54, fig.get_size_inches()[1] * 2.54
    if expect_width_cm is not None and abs(w_cm - expect_width_cm) > FS.WIDTH_TOL_CM:
        raise ValueError("figure width %.2f cm, expected %.2f cm" % (w_cm, expect_width_cm))
    if not any(abs(w_cm - w) <= FS.WIDTH_TOL_CM for w in FS.WIDTHS_CM):
        raise ValueError("figure width %.2f cm is not one of the template widths %s" % (w_cm, FS.WIDTHS_CM))
    sizes = [t.get_fontsize() for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); Wpx, Hpx = fig.canvas.get_width_height()
    clipped = []
    for t in live_texts(fig):
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue                                           # fully clipped by its axes: not drawn
        if e.x0 < -0.5 or e.y0 < -0.5 or e.x1 > Wpx + 0.5 or e.y1 > Hpx + 0.5:
            clipped.append(t.get_text())
    if clipped:
        raise ValueError("text cut by the figure edge (widen the margins): %s" % clipped[:8])
    md = dict(metadata or {}); md.setdefault("Title", name)
    t0 = time.time()
    fig.savefig(png, dpi=dpi, metadata={k_: v for k_, v in md.items() if k_ in ("Title", "Author", "Software")})
    fig.savefig(pdf, dpi=dpi, metadata=md)
    t_save = time.time() - t0
    ip = inspect_png(png); ipdf = inspect_pdf(pdf)
    problems = []
    from PIL import Image
    from matplotlib.colors import to_rgb
    with Image.open(png) as im_:
        arr = np.asarray(im_.convert("RGB"), dtype=np.int64)
    bg = np.asarray(np.round(np.asarray(to_rgb(fig.get_facecolor())) * 255), dtype=np.int64)
    band = np.concatenate([arr[0].reshape(-1, 3), arr[-1].reshape(-1, 3), arr[:, 0].reshape(-1, 3), arr[:, -1].reshape(-1, 3)])
    n_edge = int(np.any(np.abs(band - bg) > 8, axis=-1).sum())
    if n_edge:
        problems.append("%d rendered pixels on the outermost 1 px band of the PNG are not background (content cut by the figure edge)" % n_edge)
    if ip["dpi"] is None or min(ip["dpi"]) < dpi - 0.5:
        problems.append("PNG dpi %s" % (ip["dpi"],))
    if abs(ip["px"][0] / (ip["dpi"][0] if ip["dpi"] else dpi) * 2.54 - w_cm) > 0.03:
        problems.append("PNG width %.2f cm differs from the figure width %.2f cm" % (ip["px"][0] / dpi * 2.54, w_cm))
    if abs(ipdf["page_cm"][0] - w_cm) > 0.03:
        problems.append("PDF page width %.2f cm differs from the figure width %.2f cm" % (ipdf["page_cm"][0], w_cm))
    if ipdf["not_embedded"]:
        problems.append("fonts not embedded: %s" % ipdf["not_embedded"])
    if len(ipdf["font_families"]) > 1 or (ipdf["font_families"] and ipdf["font_families"][0] != FS.FONT_FAMILY_KEY):
        problems.append("PDF font families %s (expected one family: %s)" % (ipdf["font_families"], FS.FONT_FAMILY_KEY))
    low = [im for im in ipdf["images"] if min(im["dpi"]) < dpi - 0.5]
    if low:
        problems.append("PDF raster below %d dpi: %s" % (dpi, low))
    if ipdf["span_sizes"] and ipdf["span_sizes"][0] < FS.FS_MIN - 0.55:      # sub- and superscripts of mathtext are smaller than the base size
        problems.append("PDF text span of %.2f pt" % ipdf["span_sizes"][0])
    if FS.find_dashes(ipdf["text"]):
        problems.append("PDF text holds U+2013 or U+2014")
    if ipdf["bytes"] > pdf_max:
        problems.append("PDF %s bytes exceeds the limit %s (rasterise more layers, simplify lines)" % (FS.fmt_thousands(ipdf["bytes"]), FS.fmt_thousands(pdf_max)))
    if ip["bytes"] > png_max:
        problems.append("PNG %s bytes exceeds the limit %s" % (FS.fmt_thousands(ip["bytes"]), FS.fmt_thousands(png_max)))
    if ipdf["n_pages"] != 1:
        problems.append("PDF has %d pages" % ipdf["n_pages"])
    straits = pdf_land_raster_check(fig, pdf)
    for r_ in straits:
        if not r_["ok"]:
            problems.append("land raster of axes %d in the PDF: %s" % (r_["axes"], r_.get("reason") or "strait closed %s" % r_["open"]))
    rec = dict(name=name, version=k, png=png, pdf=pdf, notes=notes, width_cm=round(w_cm, 4), height_cm=round(h_cm, 4), dpi=float(dpi),
               png_px=ip["px"], png_dpi=ip["dpi"], png_bytes=ip["bytes"], pdf_page_cm=tuple(round(v, 4) for v in ipdf["page_cm"]), pdf_bytes=ipdf["bytes"],
               n_pages=ipdf["n_pages"], fonts=ipdf["fonts"], font_families=ipdf["font_families"], pdf_images=ipdf["images"], pdf_span_pt=ipdf["span_sizes"],
               fs_min_drawn=min(sizes) if sizes else None, fs_max_drawn=max(sizes) if sizes else None, seconds_save=round(t_save, 1), raster_straits=straits,
               rasterised="artists below zorder %.1f of every axes with a rasterisation threshold" % RASTER_ZORDER,
               created=time.strftime("%Y-%m-%d %H:%M:%S"), problems=problems)
    _log(log, "export %s v%d: PNG %d x %d px at %.0f dpi (%s bytes), PDF %.2f x %.2f cm (%s bytes), fonts %s, %.1f s%s" % (
        name, k, ip["px"][0], ip["px"][1], ip["dpi"][0] if ip["dpi"] else -1, FS.fmt_thousands(ip["bytes"]), ipdf["page_cm"][0], ipdf["page_cm"][1],
        FS.fmt_thousands(ipdf["bytes"]), ipdf["font_families"], t_save, ("; PROBLEMS: " + "; ".join(problems)) if problems else ""))
    if problems:
        raise AssertionError("export of %s v%d failed the file checks: %s (files kept for inspection)" % (name, k, "; ".join(problems)))
    return rec


# ------------------------------------------------------------------------------------------------ self-test
if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    log = C.logger(LOGFILE)
    log("=== p2_map_helpers --selftest (%s)" % " ".join(sys.argv[1:]))
    coast = load_coast(log=log)
    log("coast: %s, %d segments, %s vertices, land pixels %s, mask %d x %d" % (coast["cache"], coast["meta"]["n_segments"], FS.fmt_thousands(coast["meta"]["n_vertices"]),
                                                                            FS.fmt_thousands(coast["meta"]["n_land_px"]), coast["land"].shape[1], coast["land"].shape[0]))
    zones = legend_zones(coast["box"])
    for k, z in zones.items():
        log("legend zone %s %s: land fraction %.4f" % (k, z, mask_fraction(coast, *z, want="land")))
    if "--no-rivers" not in sys.argv:
        rivers = load_rivers(log=log)
        log("rivers: %s reaches, upland >= 1,000 km2: %d, order >= 5: %d" % (FS.fmt_thousands(len(rivers["lines"])), int((rivers["upland"] >= 1000).sum()), int((rivers["ord"] >= 5).sum())))
    log("=== done")
