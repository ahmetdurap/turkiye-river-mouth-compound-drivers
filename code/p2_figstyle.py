"""p2_figstyle.py  Figure style layer of this study (compound flood drivers at the river mouths of Türkiye): print widths, font
sizes, palettes, marker conventions, text helpers and the writer of the factual notes file of a figure.

Purpose
  One place for every style decision of the this study figures, so that each figure script draws at its final print width with the same
  fonts, the same colour maps and the same categorical colours, and writes the same kind of notes file. p2_map_helpers.py (maps,
  layout checks, export) and 83_p2_fig_checks.py (the folder checker) read their constants from here. Nothing here computes a
  statistic, and no figure is drawn on import.

Sources
  Journal rules: review/journal_author_rules_2026-09-11_r2.md, section D (300 dpi; width at least 8 cm; one sans-serif font family;
  vector PDF preferred, PDF figures at most 2 MB and other files at most 5 MB; panel labels (a), (b); coordinates written 30° N; a
  space between number and unit; colour schemes readable with colour vision deficiency; Scientific colour maps recommended and cited
  as Crameri et al. 2020; maps without drawn borders, United Nations naming, neutral labels).
  Widths: review/journal_word_template_notes_v2.md, section 6 (12 cm for two columns and 8.3 cm for one column from the Copernicus
  LaTeX template; 17.70 cm text width of the Word review file). Provisional until the author confirms them, as recorded in
  design_spec_paper2_2026-09-11_r7.md, section "companion reconstruction submission and D9".
  House rules: ../code/map_helpers.py (companion reconstruction typography, Arial with DejaVu Sans as the fallback, 6.5 / 7 / 8 / 9 pt, spine and
  frame widths) and the companion reconstruction practice in README.md (legends on empty land outside Türkiye, boxed panels, no U+2013 or U+2014,
  thousands separators, short labels, every version kept).
  Author instruction of 11 September 2026: this study may adapt the companion reconstruction figure designs with different colours. Not reused here:
  viridis, YlOrRd, RdBu, the blue/orange/purple regime set (#2A73A7, #D08A1E, #7A4EAB), the navy and orange-red member pair
  (#08306b, #d94801) and the Okabe-Ito flowchart fills.

Palettes (decisions of this module, 11 September 2026)
  Colour maps: Scientific colour maps (Crameri, F., Shephard, G. E. and Heron, P. J. (2020), The misuse of colour in science
  communication, Nature Communications 11, 5444, doi 10.1038/s41467-020-19160-7; pool key crameri2020), read from the Python package
  cmcrameri 1.8 (MIT licence, copyright 2020 Fabio Crameri for the colour map data and Callum Rollo for the packaging; found installed
  on 11 September 2026, nothing was installed by this module), which carries the data of Scientific colour maps version 8.0 (Crameri,
  F. (2023), Scientific colour maps, Zenodo, doi 10.5281/zenodo.8035877, 2023-06-14) as 256-row RGB text files in cmcrameri/cmaps
  (batlow.txt SHA-256 918dd393177e1266..., vik.txt 60c2abfbffdfd9e7..., roma.txt 3b71680d6ea001c6...). Defaults in CMAPS: batlow
  (sequential), lajolla (sequential, light low end for values on white), oslo (single-hue sequential, dark to light), vik
  (diverging), roma (diverging alternative), romaO (cyclic, months), grayC (grey). Excluded after the p2_cvd measurement of the
  minimum CIEDE2000 between neighbouring levels at 8 levels under the worst simulated deficiency: cork 2.99 and tofino 4.25 (house
  pass value 3.0, too close to it); measured values of the defaults are in CMAP_CVD_MIN_DE8.
  Categorical: Paul Tol's qualitative scheme "muted" (Tol, P. (2021), Colour schemes, SRON technical note SRON/EPS/TN/09-002, issue
  3.2, https://personal.sron.nl/~pault/), designed to stay distinct under the common forms of colour vision deficiency; it is not
  the Okabe-Ito set and holds neither the companion reconstruction regime set nor its member pair. Seas: Black Sea indigo #332288, Sea of Marmara
  sand #DDCC77, Aegean Sea cyan #88CCEE, Mediterranean Sea green #117733. Members: MERRA-2 teal #44AA99, ERA5 olive #999933,
  GloFAS v4 wine #882255. The two sets are disjoint so that seas and members can share a panel; members also differ by line style
  and marker. Measured with p2_cvd (Machado, Oliveira and Fernandes 2009 simulation, CIEDE2000): minimum pairwise distance under the
  worst deficiency 24.2 for the seas (tritanopia), 22.3 for the members (deuteranopia), 11.8 for all seven colours; house pass value
  10.0. Flags and neutrals use black, white and greys, so no further hue enters a figure.

Marker conventions for the mouth flags (MOUTH_MARKERS, FLAG_SHAPES, columns of tables/p2_outlets_master_v4.csv)
  One marker per mouth. Fill by membership: set A (set_a_pre_g1 = 1) filled in the sea colour with a black edge; set B only (set_b
  = 1, set_a_pre_g1 = 0) white face with the sea colour as edge; set C only (set_c = 1, set_b = 0) small grey face. Shape by the
  flag of highest priority (FLAG_PRIORITY), each a reason for leaving set A: lagoon (lagoon_flag_pre_g1 = 1, Köyceğiz 20680532, the
  one mouth excluded from set A as a lagoon at G1-1) diamond, distant pairing (distant_pairing_flag = 1) square, incomplete basin
  (incomplete_basin_flag = 1) downward triangle, otherwise circle. The lagoon sensitivity marker (lagoon_sens_excluded_from_set_a = 1,
  Seyhan and Gediz, both kept in set A) sets no shape; mouth_flags() still lists it as lagoon_sens for counts. Dam-regulated
  (dam_flag = 1, the most frequent flag, 15 of 77) is a small filled black upward triangle drawn at the centre of the marker, so it
  combines with any shape. Sizes in points squared are set for the 12 cm width; marker_size_upland() scales the marker by upland area
  when a figure asks for it; key_entries() lists the key rows.
  Revision of the figure fix round (11 September 2026; previous version code/_prev/p2_figstyle_pre_figfix_2026-09-11.py): the diamond
  took lagoon_sens_excluded_from_set_a (Seyhan, Gediz) and was keyed Lagoon sensitivity, while Köyceğiz, the mouth actually excluded
  as a lagoon, was a plain circle; the diamond now takes lagoon_flag_pre_g1 and is keyed Lagoon.

Notes file (write_notes)
  Captions are manuscript text written by the author (earlier layout AI policy, D14), so a figure script writes only a factual content note
  figures/<name>_v<k>_notes.md: files and their measured properties, what is drawn (short factual lines), data files with size,
  modification time and SHA-256, counts, categorical colours, colour map names, widths and fonts, layout check results, plus a
  fenced json block (p2_fig_notes) that 83_p2_fig_checks.py reads for the colour-vision check. No caption prose, no interpretation.

Inputs
  None on import. cmap() imports cmcrameri on demand.
Outputs
  None on import. write_notes writes one markdown file (never overwrites). Run as a script with --report it prints the palettes
  with their p2_cvd measurements and appends a timestamped log to logs/p2_figstyle.log.
Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  import p2_figstyle as FS
  FS.apply_paper_style(); fig = FS.new_figure(FS.WIDTH_TWO_COL_CM, 7.0)
  cm_ = FS.cmap("batlow"); FS.SEA_COLOURS["Black Sea"]; FS.mouth_style(row)
  python code/p2_figstyle.py --report

Created 11 September 2026 (figure style layer, before any figure is drawn; task of the D9 round).
"""
import os
import re
import sys
import json
import time
import hashlib

CM = 1.0 / 2.54

# ------------------------------------------------------------------------------------------------ widths, fonts, dpi, limits
WIDTH_TWO_COL_CM = 12.0        # Copernicus LaTeX template, two columns (template notes v2, section 6)
WIDTH_ONE_COL_CM = 8.3         # one column
WIDTH_MIN_CM = 8.0             # earlier layout minimum
WIDTH_TEXT_CM = 17.70          # Word review file text width; not a figure width
WIDTHS_CM = (WIDTH_ONE_COL_CM, WIDTH_TWO_COL_CM)
WIDTH_TOL_CM = 0.05
DPI = 300
FONT_FAMILY = ["Arial", "DejaVu Sans"]     # DejaVu Sans only as the fallback; export_figure asserts that the PDF holds one family
FONT_FAMILY_KEY = "arial"                  # family key as 83_p2_fig_checks.py and script 69 read it from the PDF base font names
FS_MIN, FS_LEGEND, FS_BASE, FS_LABEL, FS_TITLE = 6.5, 6.5, 7.0, 8.0, 9.0
SPINE_LW, FRAME_LW = 0.9, 1.8
LW_THIN, LW_LINE, LW_THICK = 0.5, 0.8, 1.2
PDF_MAX_BYTES, OTHER_MAX_BYTES, TOTAL_MAX_BYTES = 2_000_000, 5_000_000, 30_000_000   # MB read as 1,000,000 bytes (stricter)
DASHES = ("\u2013", "\u2014")

# ------------------------------------------------------------------------------------------------ colour maps
SCM_SOURCE = {
    "package": "cmcrameri", "package_version": "1.8", "licence": "MIT",
    "data": "Scientific colour maps version 8.0, 256-row RGB text files in cmcrameri/cmaps",
    "data_doi": "10.5281/zenodo.8035877", "data_reference": "Crameri (2023), Scientific colour maps, Zenodo",
    "citation": "Crameri, Shephard and Heron (2020), Nature Communications 11, 5444, doi 10.1038/s41467-020-19160-7 (pool key crameri2020)",
    "installed": "found installed on 11 September 2026; nothing installed by the figure style layer",
}
CMAPS = {"sequential": "batlow", "sequential_light": "lajolla", "sequential_single_hue": "oslo",
         "diverging": "vik", "diverging_alt": "roma", "cyclic": "romaO", "grey": "grayC"}
CMAP_USES = {          # default map per quantity of the figure list (spec r7, section 6); a figure script may choose another CMAPS entry
    "tide_p99": "batlow", "excess_ratio": "roma", "signed_trend": "vik", "month": "romaO", "return_period": "oslo",
    "share": "lajolla", "flagged": "grayC"}
CMAP_ALLOWED = sorted(set(CMAPS.values()) | {"batlowK", "batlowW", "davos", "lapaz", "broc", "bam", "berlin", "lisbon", "vikO", "brocO"})
CMAP_EXCLUDED = {"cork": 2.99, "tofino": 4.25, "imola": 4.12, "nuuk": 3.86}     # adjacent-level minimum at 8 levels, worst deficiency
CMAP_CVD_MIN_DE8 = {   # p2_cvd.colormap_report(name, n=8)["worst"], measured 11 September 2026
    "batlow": 6.54, "batlowK": 5.28, "batlowW": 6.71, "lajolla": 5.42, "oslo": 9.08, "davos": 6.65, "lapaz": 8.72,
    "vik": 13.28, "roma": 11.91, "broc": 11.79, "bam": 9.53, "berlin": 10.53, "lisbon": 15.91, "romaO": 9.29, "vikO": 9.38,
    "brocO": 11.44, "grayC": 9.41}


def cmap(name):
    """matplotlib Colormap of a Scientific colour map by name (batlow, vik, roma_r ...) from cmcrameri; refuses excluded maps."""
    base = name[:-2] if name.endswith("_r") else name
    if base in CMAP_EXCLUDED:
        raise ValueError("colour map %s is excluded (adjacent levels %.2f under simulated deficiency)" % (base, CMAP_EXCLUDED[base]))
    from cmcrameri import cm as _cm
    if not hasattr(_cm, name):
        raise KeyError("cmcrameri has no colour map %r" % name)
    return getattr(_cm, name)


def cmap_levels_hex(name, n=8):
    """n hex colours sampled at the centres of n equal bins (for the notes file)."""
    import numpy as np
    from matplotlib.colors import to_hex
    cm_ = cmap(name)
    return [to_hex(cm_(x)) for x in (np.arange(n) + 0.5) / n]


# ------------------------------------------------------------------------------------------------ categorical colours
CATEGORICAL_SOURCE = ("Paul Tol (2021), Colour schemes, SRON technical note SRON/EPS/TN/09-002, issue 3.2, qualitative scheme "
                      "'muted', https://personal.sron.nl/~pault/")
TOL_MUTED = {"indigo": "#332288", "cyan": "#88CCEE", "teal": "#44AA99", "green": "#117733", "olive": "#999933",
             "sand": "#DDCC77", "rose": "#CC6677", "wine": "#882255", "purple": "#AA4499", "grey": "#DDDDDD"}
SEA_DISPLAY = {"Black Sea": "Black Sea", "Marmara": "Sea of Marmara", "Aegean": "Aegean Sea", "Mediterranean": "Mediterranean Sea"}
SEA_ORDER = ("Black Sea", "Marmara", "Aegean", "Mediterranean")          # master table labels (p2_config.SEAS)
SEA_COLOURS = {"Black Sea": TOL_MUTED["indigo"], "Sea of Marmara": TOL_MUTED["sand"],
               "Aegean Sea": TOL_MUTED["cyan"], "Mediterranean Sea": TOL_MUTED["green"]}
MEMBER_ORDER = ("MERRA-2", "ERA5", "GloFAS v4")
MEMBER_COLOURS = {"MERRA-2": TOL_MUTED["teal"], "ERA5": TOL_MUTED["olive"], "GloFAS v4": TOL_MUTED["wine"]}
MEMBER_LINESTYLES = {"MERRA-2": "-", "ERA5": "--", "GloFAS v4": ":"}
MEMBER_MARKERS = {"MERRA-2": "o", "ERA5": "s", "GloFAS v4": "^"}
CATEGORICAL_CVD = {"seas_worst": 24.2, "members_worst": 22.3, "all_seven_worst": 11.8, "pass": 10.0,
                   "method": "p2_cvd (Machado et al. 2009 severity 1.0, CIEDE2000), measured 11 September 2026"}
NEUTRALS = {"land": "#f4f1ea", "sea": "#dde8f0", "coast": "#7f7f7f", "river": "#a6bdd3", "sea_text": "#3d4f63",
            "text": "#111111", "grid": "#c8c8c8", "flagged": "#b0b0b0", "band": "#d9d9d9", "band_dark": "#bfbfbf",
            "reference": "#555555", "white": "#ffffff", "black": "#000000"}


def sea_display(label):
    """Display name of a sea from the master table label ('Marmara' -> 'Sea of Marmara'); display names pass through."""
    if label in SEA_COLOURS:
        return label
    return SEA_DISPLAY[label]


def sea_colour(label):
    return SEA_COLOURS[sea_display(label)]


# ------------------------------------------------------------------------------------------------ marker conventions
MOUTH_MARKERS = {
    "set_a":       dict(marker="o", s=22.0, face="sea", edge="#000000", lw=0.45, zorder=3.4, label="Set A", overlay=False),
    "set_b_only":  dict(marker="o", s=22.0, face="#ffffff", edge="sea", lw=0.9, zorder=3.3, label="Set B only", overlay=False),
    "set_c_only":  dict(marker="o", s=12.0, face=NEUTRALS["flagged"], edge="#5a5a5a", lw=0.35, zorder=3.2, label="Set C only", overlay=False),
    "dam":         dict(marker="^", s=7.0, face="#000000", edge="#ffffff", lw=0.25, zorder=3.7, label="Dam-regulated", overlay=True),
}
FLAG_SHAPES = {"lagoon": ("D", "Lagoon"), "distant": ("s", "Distant pairing"), "incomplete": ("v", "Incomplete basin")}
FLAG_PRIORITY = ("lagoon", "distant", "incomplete")                 # the shape shows the first flag present; the dam glyph combines with any shape
FLAG_COLUMNS = {"dam": "dam_flag", "lagoon": "lagoon_flag_pre_g1", "lagoon_sens": "lagoon_sens_excluded_from_set_a",
                "distant": "distant_pairing_flag", "incomplete": "incomplete_basin_flag"}   # lagoon_sens: counted, sets no shape


def _flag(v):
    return str(v).strip() in ("1", "1.0", "True", "true")


def mouth_class(row):
    """'set_a', 'set_b_only' or 'set_c_only' from the membership columns of a master table row (dict or pandas row)."""
    if _flag(row["set_a_pre_g1"]):
        return "set_a"
    if _flag(row["set_b"]):
        return "set_b_only"
    if _flag(row["set_c"]):
        return "set_c_only"
    raise ValueError("row is in no set: %r" % dict(row))


def mouth_flags(row):
    """Flags of a master table row in the order of FLAG_COLUMNS: subset of ('dam', 'lagoon', 'lagoon_sens', 'distant', 'incomplete')."""
    return [k for k, col in FLAG_COLUMNS.items() if col in row and _flag(row[col])]


def mouth_shape_flag(row):
    """The flag that sets the marker shape (first of FLAG_PRIORITY present), or None for a circle."""
    flags = mouth_flags(row)
    for f in FLAG_PRIORITY:
        if f in flags:
            return f
    return None


def mouth_style(row, s=None):
    """Scatter keywords (marker, s, facecolor, edgecolor, linewidth, zorder) of the marker of one master table row: fill by
    membership, shape by the flag of highest priority, sea colour from sea_r2; the dam glyph is a separate overlay_style('dam')."""
    spec = MOUTH_MARKERS[mouth_class(row)]
    col = sea_colour(row["sea_r2"])
    f = mouth_shape_flag(row)
    marker = FLAG_SHAPES[f][0] if f else spec["marker"]
    size = spec["s"] if s is None else float(s)
    if marker in ("D", "v", "s"):
        size *= {"D": 0.85, "s": 0.8, "v": 1.15}[marker]           # near-equal visual area for the shapes
    return dict(marker=marker, s=size, facecolor=col if spec["face"] == "sea" else spec["face"], edgecolor=col if spec["edge"] == "sea" else spec["edge"],
                linewidth=spec["lw"], zorder=spec["zorder"])


def overlay_style(flag="dam"):
    spec = MOUTH_MARKERS[flag]
    assert spec["overlay"], flag
    return dict(marker=spec["marker"], s=spec["s"], facecolor=spec["face"], edgecolor=spec["edge"], linewidth=spec["lw"], zorder=spec["zorder"])


def key_entries(sea="Black Sea", s=None):
    """Key rows [(label, style)] of the convention: membership (three fills), shapes (three flags), dam glyph. 'sea' and 'sea' edge
    entries are resolved with the given sea; p2_map_helpers.key_mouth_entries draws them inside a deg_box."""
    out = []
    for cls in ("set_a", "set_b_only", "set_c_only"):
        sp = MOUTH_MARKERS[cls]
        out.append((sp["label"], dict(marker="o", s=sp["s"] if s is None else s, facecolor=sea_colour(sea) if sp["face"] == "sea" else sp["face"],
                                      edgecolor=sea_colour(sea) if sp["edge"] == "sea" else sp["edge"], linewidth=sp["lw"])))
    sp = MOUTH_MARKERS["set_a"]
    for f in FLAG_PRIORITY:
        m, lab = FLAG_SHAPES[f]
        out.append((lab, dict(marker=m, s=(sp["s"] if s is None else s) * {"D": 0.85, "s": 0.8, "v": 1.15}[m], facecolor=sea_colour(sea), edgecolor="#000000", linewidth=sp["lw"])))
    out.append((MOUTH_MARKERS["dam"]["label"], overlay_style("dam")))
    return out


def marker_size_upland(upland_km2, s_min=8.0, s_max=42.0, km2_min=500.0, km2_max=80000.0):
    """Membership circle size (points squared) rising with log10 of the upland area between km2_min and km2_max."""
    import numpy as np
    u = np.clip(np.asarray(upland_km2, dtype=np.float64), km2_min, km2_max)
    f = (np.log10(u) - np.log10(km2_min)) / (np.log10(km2_max) - np.log10(km2_min))
    return s_min + (s_max - s_min) * f


# ------------------------------------------------------------------------------------------------ matplotlib style
def apply_paper_style():
    """rcParams shared by every this study figure (call once, before the figure is created); adapted from companion reconstruction map_helpers."""
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    rc = {"font.family": FONT_FAMILY, "font.size": FS_BASE,
          "axes.titlesize": FS_TITLE, "axes.labelsize": FS_LABEL,
          "xtick.labelsize": FS_BASE, "ytick.labelsize": FS_BASE, "legend.fontsize": FS_LEGEND,
          "axes.linewidth": SPINE_LW, "axes.edgecolor": "black",
          "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
          "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "xtick.direction": "out", "ytick.direction": "out",
          "hatch.linewidth": 0.5, "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.facecolor": "white",
          "mathtext.default": "regular", "axes.unicode_minus": True, "legend.frameon": True, "legend.framealpha": 0.94,
          "legend.edgecolor": "#333333", "legend.handlelength": 1.6, "legend.borderpad": 0.35, "legend.labelspacing": 0.3,
          "figure.dpi": DPI, "savefig.dpi": DPI, "pdf.compression": 9, "path.simplify": True, "path.simplify_threshold": 0.1}
    try:                                       # sub- and superscripts in the same face as the text when Arial is installed
        font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
        rc.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
    except Exception:
        rc.update({"mathtext.fontset": "dejavusans"})
    plt.rcParams.update(rc)
    return rc


def new_figure(width_cm, height_cm, dpi=DPI):
    """Figure at its final print size (width one of WIDTHS_CM) and at the export dpi, so that layout checks see the print pixels."""
    import matplotlib.pyplot as plt
    if not any(abs(width_cm - w) <= WIDTH_TOL_CM for w in WIDTHS_CM):
        raise ValueError("figure width %.2f cm is not one of the template widths %s" % (width_cm, WIDTHS_CM))
    return plt.figure(figsize=(width_cm * CM, height_cm * CM), dpi=dpi)


# ------------------------------------------------------------------------------------------------ text helpers
def fmt_thousands(x, nd=0):
    """Thousands separators: 1234 -> '1,234'; nd decimals for floats."""
    if nd == 0:
        return format(int(round(float(x))), ",")
    return format(float(x), ",.%df" % nd)


def deg_label(v, axis="x"):
    """Coordinate label in the earlier layout form '30° E' / '40° N' (degree sign, then a space, then the direction)."""
    v = float(v)
    if axis == "x":
        d = "E" if v >= 0 else "W"
    else:
        d = "N" if v >= 0 else "S"
    v = abs(v)
    s = ("%d" % v) if float(v).is_integer() else ("%g" % v)
    return "%s° %s" % (s, d)


def deg_formatter(axis="x"):
    from matplotlib.ticker import FuncFormatter
    return FuncFormatter(lambda v, p: deg_label(v, axis))


def thousands_formatter(nd=0):
    from matplotlib.ticker import FuncFormatter
    return FuncFormatter(lambda v, p: fmt_thousands(v, nd))


def find_dashes(text):
    return [i for i, ch in enumerate(text) if ch in DASHES]


def assert_no_dashes(obj, where="text"):
    """Raise ValueError when a string, a list of strings or the Text artists of a figure hold U+2013 or U+2014."""
    if isinstance(obj, str):
        if find_dashes(obj):
            raise ValueError("%s holds a U+2013 or U+2014 character: %r" % (where, obj))
        return True
    if isinstance(obj, (list, tuple)):
        for k, s in enumerate(obj):
            assert_no_dashes(s, "%s[%d]" % (where, k))
        return True
    from matplotlib.text import Text
    for t in obj.findobj(Text):
        s = t.get_text()
        if s and find_dashes(s):
            raise ValueError("figure text holds a U+2013 or U+2014 character: %r" % s)
    return True


def assert_font_sizes(fig, fs_min=FS_MIN):
    """Raise ValueError when a visible, non-empty Text artist of the figure is smaller than fs_min points."""
    from matplotlib.text import Text
    small = [(t.get_text(), t.get_fontsize()) for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip() and t.get_fontsize() < fs_min - 1e-6]
    if small:
        raise ValueError("text below %.1f pt: %s" % (fs_min, small[:6]))
    return True


def font_family_key(basefont):
    """Family key of a PDF base font (ABCDEF+Arial-BoldMT -> arial); the rule of 69_p2_journal_checks.font_family."""
    b = re.sub(r"^[A-Z]{6}\+", "", basefont or "")
    b = re.split(r"[,\-]", b)[0]
    b = re.sub(r"\s+", "", b).lower()
    prev = None
    while prev != b:
        prev = b
        b = re.sub(r"(semibold|demibold|bold|italic|oblique|regular|light|medium|black|heavy|condensed|narrow|psmt|mt|ps)$", "", b)
    return b or (basefont or "").lower()


# ------------------------------------------------------------------------------------------------ notes file
def file_facts(path):
    """size, mtime and SHA-256 of a data file (for the notes)."""
    st = os.stat(path)
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return dict(path=path, bytes=st.st_size, mtime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(st.st_mtime)), sha256=h.hexdigest())


def _md_kv(d, indent="- "):
    out = []
    for k, v in d.items():
        if isinstance(v, float):
            v = "%.6g" % v
        out.append("%s%s: %s" % (indent, k, v))
    return out


def write_notes(record, drawn, data_files=(), counts=None, colours=None, colormaps=(), layout_checks=None, script=None, extra=None):
    """Write the factual notes file named in record['notes'] (from p2_map_helpers.export_figure); never overwrites.

    record         the export record (paths, measured width, height, dpi, sizes, fonts)
    drawn          list of short factual lines: what is drawn in which panel, with the source of every number
    data_files     paths of the this study result and cache files behind the figure (size, mtime and SHA-256 are recorded)
    counts         dict of counts drawn (mouths per panel, stations, years ...)
    colours        dict name -> hex of the categorical colours used (checked by 83_p2_fig_checks.py)
    colormaps      names of the Scientific colour maps used
    layout_checks  the result dict of p2_map_helpers.check_layout (legend zones, land pixels, data pixels)
    Raises ValueError for U+2013 or U+2014 in any text, and refuses keys named caption (captions are the author's text)."""
    path = record["notes"]
    if os.path.exists(path):
        raise FileExistsError("never overwrite: %s" % path)
    counts = dict(counts or {}); colours = dict(colours or {}); extra = dict(extra or {})
    for bad in ("caption", "Caption", "interpretation"):
        if bad in counts or bad in extra:
            raise ValueError("notes hold no caption or interpretation (key %r)" % bad)
    lines = ["# Figure notes: %s_v%d" % (record["name"], record["version"]), "",
             "Factual content record written by %s on %s. The caption is manuscript text written by the author; this file "
             "holds no caption and no interpretation." % (script or "the figure script", record.get("created", time.strftime("%Y-%m-%d %H:%M:%S"))), "",
             "## Files", ""]
    lines.append("- PNG: %s, %d x %d px, %.1f dpi, %.2f x %.2f cm, %s bytes" % (
        record["png"], record["png_px"][0], record["png_px"][1], record["dpi"], record["width_cm"], record["height_cm"], fmt_thousands(record["png_bytes"])))
    lines.append("- PDF: %s, page %.2f x %.2f cm, %s bytes, %d page(s), fonts %s (family %s), raster layers at %d dpi: %s" % (
        record["pdf"], record["pdf_page_cm"][0], record["pdf_page_cm"][1], fmt_thousands(record["pdf_bytes"]), record["n_pages"],
        ", ".join(record["fonts"]) if record["fonts"] else "none", ", ".join(record["font_families"]) if record["font_families"] else "none",
        record["dpi"], record.get("rasterised", "none")))
    lines += ["", "## What is drawn", ""] + ["- %s" % s for s in drawn]
    lines += ["", "## Data files", ""]
    facts = []
    for p in data_files:
        f = file_facts(p); facts.append(f)
        lines.append("- %s (%s bytes, modified %s, SHA-256 %s)" % (f["path"], fmt_thousands(f["bytes"]), f["mtime"], f["sha256"][:16]))
    if not data_files:
        lines.append("- none (synthetic or style test)")
    lines += ["", "## Counts", ""] + (_md_kv(counts) or ["- none"])
    lines += ["", "## Colours", ""]
    lines += ["- categorical (%s): %s" % (CATEGORICAL_SOURCE, ", ".join("%s %s" % (k, v) for k, v in colours.items()) if colours else "none")]
    lines += ["- colour maps: %s" % (", ".join(colormaps) if colormaps else "none")]
    if colormaps:
        lines += ["- colour map source: %s %s (%s), %s, doi %s; cite %s" % (SCM_SOURCE["package"], SCM_SOURCE["package_version"], SCM_SOURCE["licence"],
                                                                          SCM_SOURCE["data"], SCM_SOURCE["data_doi"], SCM_SOURCE["citation"])]
    lines += ["- neutrals: %s" % ", ".join("%s %s" % (k, v) for k, v in NEUTRALS.items())]
    lines += ["", "## Style", "",
              "- width %.2f cm (template widths %s cm), height %.2f cm, fonts %s, sizes %.1f to %.1f pt (minimum %.1f pt), %d dpi" % (
                  record["width_cm"], " and ".join("%g" % w for w in WIDTHS_CM), record["height_cm"], record["font_families"][0] if record["font_families"] else "none",
                  record.get("fs_min_drawn", FS_MIN), record.get("fs_max_drawn", FS_TITLE), FS_MIN, record["dpi"])]
    if layout_checks:
        lines += ["", "## Layout checks", ""]
        for k, r in layout_checks.get("legends", {}).items():
            lines.append("- legend %s: zone %s, land pixels %.3f, sea pixels rendered %d, data pixels %d, data hits %d: %s" % (
                k, r["zone"], r["land_fraction"], r["n_sea_px"], r["n_data_px"], r["n_data_hits"], "ok" if r["ok"] else "NOT OK"))
        for k, r in layout_checks.get("letters", {}).items():
            lines.append("- panel letter %s: data pixels %d, data hits %d: %s" % (k, r["n_data_px"], r["n_data_hits"], "ok" if r["ok"] else "NOT OK"))
        la = layout_checks.get("legend_artists")
        if la:
            lines.append("- legend artists %d: outside the declared boxes %d, text overlaps %d: %s" % (la["n"], la["n_outside"], la["n_text_overlaps"], "ok" if la["ok"] else "NOT OK"))
        for k, r in layout_checks.get("sea_labels", {}).items():
            lines.append("- sea label %s: %s at %.2f° E %.2f° N, %s, sea pixels %.3f" % (k, r["text"], r["lon"], r["lat"], "on land beside the sea" if r.get("on_land") else "in the sea", r["sea_fraction"])
                         if r.get("placed") else "- sea label %s: not placed" % k)
    if extra:
        lines += ["", "## Other", ""] + _md_kv(extra)
    block = {"name": record["name"], "version": record["version"], "width_cm": round(record["width_cm"], 3), "height_cm": round(record["height_cm"], 3),
             "dpi": record["dpi"], "categorical": colours, "colormaps": list(colormaps), "font_families": record["font_families"],
             "data_files": [{"path": f["path"], "sha256": f["sha256"]} for f in facts], "counts": counts}
    lines += ["", "```json p2_fig_notes", json.dumps(block, indent=1, ensure_ascii=False), "```", ""]
    text = "\n".join(lines)
    assert_no_dashes(text, "notes")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


def read_notes_block(path):
    """The p2_fig_notes json block of a notes file, or None."""
    txt = open(path, encoding="utf-8").read()
    m = re.search(r"```json p2_fig_notes\n(.*?)\n```", txt, re.S)
    return json.loads(m.group(1)) if m else None


# ------------------------------------------------------------------------------------------------ report
def palette_report(log=print):
    """Print (and return) the palettes with their p2_cvd measurements."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import p2_cvd
    out = {"seas": p2_cvd.categorical_report(SEA_COLOURS), "members": p2_cvd.categorical_report(MEMBER_COLOURS),
           "all": p2_cvd.categorical_report(dict(SEA_COLOURS, **MEMBER_COLOURS)), "cmaps": {}}
    log("categorical source: %s" % CATEGORICAL_SOURCE)
    for k in ("seas", "members", "all"):
        r = out[k]
        log("%-8s worst CIEDE2000 %.2f (%s): normal %.1f, protanopia %.1f, deuteranopia %.1f, tritanopia %.1f" % (
            k, r["worst"], r["verdict"], r["normal"]["min_de"], r["protanopia"]["min_de"], r["deuteranopia"]["min_de"], r["tritanopia"]["min_de"]))
    log("colour maps: %s %s (%s), %s, doi %s" % (SCM_SOURCE["package"], SCM_SOURCE["package_version"], SCM_SOURCE["licence"], SCM_SOURCE["data"], SCM_SOURCE["data_doi"]))
    for use, name in CMAPS.items():
        r = p2_cvd.colormap_report(cmap(name), n=8); out["cmaps"][name] = r
        log("  %-22s %-7s adjacent-level minimum at 8 levels %.2f (%s), recorded %.2f" % (use, name, r["worst"], r["verdict"], CMAP_CVD_MIN_DE8.get(name, float("nan"))))
    return out


if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import p2_config as C
    log = C.logger(C.LOGS + "/p2_figstyle.log")
    log("=== p2_figstyle --report (%s)" % " ".join(sys.argv[1:]))
    log("widths %s cm, fonts %s, sizes min %.1f base %.1f label %.1f title %.1f, %d dpi, PDF limit %s bytes" % (
        WIDTHS_CM, FONT_FAMILY, FS_MIN, FS_BASE, FS_LABEL, FS_TITLE, DPI, fmt_thousands(PDF_MAX_BYTES)))
    palette_report(log)
    log("marker conventions: fills %s; shapes %s; dam glyph %s at the centre" % (
        ", ".join("%s %s" % (k, v["marker"]) for k, v in MOUTH_MARKERS.items() if not v["overlay"]),
        ", ".join("%s %s (%s)" % (k, m, lab) for k, (m, lab) in FLAG_SHAPES.items()), MOUTH_MARKERS["dam"]["marker"]))
    log("=== done")
