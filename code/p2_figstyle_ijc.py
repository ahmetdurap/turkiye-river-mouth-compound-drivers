"""p2_figstyle_ijc.py  IJC figure style layer of this study (compound flood drivers at the river mouths of Türkiye): print widths, font
sizes, export, notes file and figure values table for the paper (journal layout).

Purpose
  The figures of this study are redrawn for the paper. This module is a thin layer over the batch 1 style layer: it imports
  code/p2_figstyle.py (palettes, marker conventions, text helpers, notes writer) and code/p2_map_helpers.py (basemap, keys, layout
  checks, export) and changes only what the journal changes: the print widths, the height limit, the smallest font size and the
  output folders. Neither batch 1 module is edited. Where a batch 1 helper reads a width or font constant of p2_figstyle at call
  time (p2_map_helpers.export_figure, p2_figstyle.new_figure, p2_figstyle.write_notes and the per-file checks of
  83_p2_fig_checks.py), the IJC values are set on the p2_figstyle module for the duration of that one call and restored afterwards
  (context manager ijc_constants). Nothing here computes a statistic, and no figure is drawn on import.

Widths (PROVISIONAL, pending the author)
  8.3 cm single column and 17.0 cm full width, plus 12.0 cm as an intermediate width for figures that read better smaller. Source:
  design_spec_paper2_2026-09-11_r9.md, section "Layout revision",
  consequence 2: the widths of batch 1 no longer apply and the new widths are "provisional: 8.3 cm single column and
  17.0 cm full width, to confirm". The author confirms them before submission; until then every notes file written here records
  them as provisional (WIDTHS_STATUS). Height at most MAX_HEIGHT_CM = 22.0 cm. Tolerance 0.05 cm (batch 1 value).

Fonts
  At least 7.0 pt at the final print width (IJC house value set by the author, raised from 6.5 pt), one sans-serif family: Arial,
  with DejaVu Sans only as the matplotlib fallback, which the checks refuse inside a PDF. The batch 1 sizes (minimum 6.5, legend
  6.5, base 7, label 8, title 9 pt) are scaled by 7.0 / 6.5 and rounded to half points: FS_MIN 7.0, FS_LEGEND 7.0, FS_BASE 7.5
  (tick labels, text), FS_LABEL 8.5 (axis labels), FS_TITLE 9.5 (panel letters). scaled_pt(x) converts an explicit batch 1 size.
  Exponents: C:/Windows/Fonts/arial.ttf holds the superscript digits (U+00B2, U+00B3, U+00B9, U+2070, U+2074 to U+2079) but neither
  the superscript minus U+207B nor the subscript digits U+2080 to U+2089 (charmap read on 24 September 2026), so a Unicode
  superscript minus pulls DejaVu Sans into the PDF and fails the one-family check. unit_label("m3 s-1") gives "m³ s$^{-1}$":
  positive exponents as Arial superscript glyphs at full text size, negative ones as mathtext (Arial through the custom mathtext
  font set of p2_figstyle). Mathtext scripts are drawn at 0.7 of the text size; the IJC checker reports a script span below 7 pt
  that sits beside text of at least 7 pt as WARN, never as FAIL, as long as the script is at least SCRIPT_MIN_PT (4.9 pt).

Unchanged from batch 1 (re-exported)
  Colours: Paul Tol muted sea colours (Black Sea #332288, Sea of Marmara #DDCC77, Aegean Sea #88CCEE, Mediterranean Sea #117733) and
  member colours (MERRA-2 #44AA99, ERA5 #999933, GloFAS v4 #882255), neutrals, Scientific colour maps through cmap() (batlow, vik,
  roma, lajolla, oslo, romaO, grayC; cite Crameri, Shephard and Heron 2020), marker conventions of the mouths, text helpers
  (fmt_thousands, deg_label, deg_formatter, thousands_formatter, assert_no_dashes), 300 dpi, TrueType fonts embedded, PDF at most
  2,000,000 bytes and PNG at most 5,000,000 bytes (house limits kept; no IJC limit found).

API (FI = p2_figstyle_ijc)
  constants    JOURNAL, WIDTH_ONE_COL_CM 8.3, WIDTH_MID_CM 12.0, WIDTH_TWO_COL_CM 17.0 (= WIDTH_FULL_CM), WIDTHS_CM, WIDTH_NAMES,
               WIDTH_TOL_CM, MAX_HEIGHT_CM 22.0, MIN_FONT_PT 7.0, FS_MIN, FS_LEGEND, FS_BASE, FS_LABEL, FS_TITLE, SCRIPT_MIN_PT, DPI,
               FIGURES_IJC, TABLES_IJC, FIGVALUES_IJC, WIDTHS_STATUS, plus every palette and marker name of p2_figstyle
  style        apply_paper_style(), new_figure(width, height_cm), add_axes_cm(fig, x0, y0, w, h), scaled_pt(pt), unit_label(s),
               resolve_width(width), ijc_constants(**override)
  map wrappers panel_letter, key_text, key_mouth_entries, deg_colorbar, place_sea_labels, draw_basemap (IJC sizes instead of the
               6.5 pt defaults of p2_map_helpers), box_panel, outer_frame, rasterise_dense (p2_map_helpers as is)
  checks       check_live(fig), assert_text_rules(obj), assert_allowed_inputs(paths), check_files(paths, ...) (the file checker of
               code/88_p2_ijc_fig_checks.py)
  export       next_version(name), save_figure(fig, name, ...), write_notes(record, drawn, ...), write_values(table, name, version, ...),
               logger(stem)

Inputs
  None on import. p2_map_helpers and 88_p2_ijc_fig_checks.py are imported on first use.
Outputs
  None on import. save_figure writes figures/IJC/<name>_v<k>.png and .pdf (never overwrites), write_notes writes
  figures/IJC/<name>_v<k>_notes.md, write_values writes tables/IJC/figvalues/p2_<name>_values_v<k>.csv and _meta.json. Run as a
  script with --report it prints the IJC constants and appends a timestamped log to logs/p2_figstyle_ijc.log.
Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  import p2_figstyle_ijc as FI
  FI.apply_paper_style(); fig = FI.new_figure("full", 9.0); ax = FI.add_axes_cm(fig, 1.2, 1.0, 7.0, 7.6)
  k = FI.next_version("ijc_fig03_example"); vals = FI.write_values(df, "ijc_fig03_example", k, SCRIPT, scope, definitions, inputs)
  rec = FI.save_figure(fig, "ijc_fig03_example", log=log); assert rec["version"] == k
  FI.write_notes(rec, drawn=[...], data_files=[...], counts={...}, colours={...}, colormaps=["batlow"], script=SCRIPT)
  python code/p2_figstyle_ijc.py --report

Created 24 September 2026 (IJC retarget, style layer before the batch 2 figures). Python 3.14, matplotlib 3.11, numpy, pandas,
Pillow, PyMuPDF; the this study modules p2_config, p2_figstyle, p2_map_helpers, p2_cvd and 83_p2_fig_checks.py.
"""
import os
import re
import sys
import json
import time
import hashlib
import importlib
import contextlib

_here = os.path.dirname(os.path.abspath(__file__))
if _here not in sys.path:
    sys.path.insert(0, _here)
import p2_config as C            # noqa: E402
import p2_figstyle as FS         # noqa: E402
from p2_figstyle import (        # noqa: E402,F401  re-exports for the figure scripts
    CM, DPI, FONT_FAMILY, FONT_FAMILY_KEY, SPINE_LW, FRAME_LW, LW_THIN, LW_LINE, LW_THICK, DASHES,
    PDF_MAX_BYTES, OTHER_MAX_BYTES, TOTAL_MAX_BYTES,
    SCM_SOURCE, CMAPS, CMAP_USES, CMAP_ALLOWED, CMAP_EXCLUDED, CMAP_CVD_MIN_DE8, cmap, cmap_levels_hex,
    CATEGORICAL_SOURCE, TOL_MUTED, SEA_DISPLAY, SEA_ORDER, SEA_COLOURS, MEMBER_ORDER, MEMBER_COLOURS, MEMBER_LINESTYLES,
    MEMBER_MARKERS, CATEGORICAL_CVD, NEUTRALS, sea_display, sea_colour,
    MOUTH_MARKERS, FLAG_SHAPES, FLAG_PRIORITY, FLAG_COLUMNS, mouth_class, mouth_flags, mouth_shape_flag, mouth_style,
    overlay_style, key_entries, marker_size_upland,
    fmt_thousands, deg_label, deg_formatter, thousands_formatter, find_dashes, assert_no_dashes, font_family_key,
    file_facts, read_notes_block)

# ------------------------------------------------------------------------------------------------ journal, widths, heights, fonts
JOURNAL = "journal (journal layout)"
JOURNAL_SHORT = "IJC"
WIDTH_ONE_COL_CM = 8.3          # single column (provisional)
WIDTH_MID_CM = 12.0             # intermediate width for figures that read better smaller
WIDTH_TWO_COL_CM = 17.0         # full width (provisional)
WIDTH_FULL_CM = WIDTH_TWO_COL_CM
WIDTHS_CM = (WIDTH_ONE_COL_CM, WIDTH_MID_CM, WIDTH_TWO_COL_CM)
WIDTH_NAMES = {"one": WIDTH_ONE_COL_CM, "single": WIDTH_ONE_COL_CM, "column": WIDTH_ONE_COL_CM,
               "mid": WIDTH_MID_CM, "intermediate": WIDTH_MID_CM,
               "two": WIDTH_TWO_COL_CM, "full": WIDTH_TWO_COL_CM, "page": WIDTH_TWO_COL_CM}
WIDTH_LABELS = {WIDTH_ONE_COL_CM: "single column", WIDTH_MID_CM: "intermediate", WIDTH_TWO_COL_CM: "full width"}
WIDTH_TOL_CM = FS.WIDTH_TOL_CM  # 0.05 cm
MAX_HEIGHT_CM = 22.0
WIDTHS_STATUS = ("provisional pending the author: 8.3 cm single column and 17.0 cm full width (design_spec_paper2_2026-09-11_r9.md, "
                 "section Layout revision, consequence 2), 12.0 cm intermediate width allowed")
MIN_FONT_PT = 7.0
FS_SCALE = MIN_FONT_PT / FS.FS_MIN                   # 7.0 / 6.5


def scaled_pt(pt):
    """A batch 1 font size in points scaled to the IJC minimum (x 7.0 / 6.5), rounded to half points, never below 7.0 pt."""
    return max(MIN_FONT_PT, round(float(pt) * FS_SCALE * 2.0) / 2.0)


FS_MIN = scaled_pt(FS.FS_MIN)          # 7.0
FS_LEGEND = scaled_pt(FS.FS_LEGEND)    # 7.0
FS_BASE = scaled_pt(FS.FS_BASE)        # 7.5
FS_LABEL = scaled_pt(FS.FS_LABEL)      # 8.5
FS_TITLE = scaled_pt(FS.FS_TITLE)      # 9.5
MATHTEXT_SCRIPT_RATIO = 0.7            # matplotlib mathtext SHRINK_FACTOR (sub- and superscripts)
SCRIPT_MIN_PT = round(MATHTEXT_SCRIPT_RATIO * MIN_FONT_PT, 2)    # 4.9: a script on 7 pt text; smaller scripts fail

# ------------------------------------------------------------------------------------------------ folders and input guard
FIGURES_IJC = C.FIGURES + "/IJC"
TABLES_IJC = C.TABLES + "/IJC"
FIGVALUES_IJC = TABLES_IJC + "/figvalues"
FORBIDDEN_PREFIXES = ("p2_p2_", "p2_p3_", "realrun_")                      # P2 and P3 outputs, logs of the running computation
FORBIDDEN_WORDS = ("dependence", "copula", "jrp", "return_period", "null")  # gate G2: no dependence, null, copula or return period


def ensure_dirs():
    for d in (FIGURES_IJC, TABLES_IJC, FIGVALUES_IJC):
        os.makedirs(d, exist_ok=True)
    return FIGURES_IJC, TABLES_IJC, FIGVALUES_IJC


def assert_allowed_inputs(paths):
    """Raise ValueError for an input whose file name starts with p2_p2_, p2_p3_ or realrun_, or names a dependence, null, copula or
    return-period output (hard rule 3: no P2 or P3 result before gate G2). Returns the list of paths."""
    out = []
    for p in ([paths] if isinstance(paths, str) else list(paths)):
        b = os.path.basename(str(p)).lower()
        if b.startswith(FORBIDDEN_PREFIXES) or any(w in b for w in FORBIDDEN_WORDS):
            raise ValueError("input not allowed before gate G2 (P2 or P3 result, or a running computation's log): %s" % p)
        out.append(str(p))
    return out


# ------------------------------------------------------------------------------------------------ batch 1 constants set to IJC values
@contextlib.contextmanager
def ijc_constants(**override):
    """Set the IJC widths and font sizes on the p2_figstyle module for the duration of a call to a batch 1 helper that reads them at
    call time, then restore the batch 1 values. override replaces single values (export uses FS_MIN for its PDF span floor)."""
    vals = dict(WIDTHS_CM=WIDTHS_CM, FS_MIN=FS_MIN, FS_LEGEND=FS_LEGEND, FS_BASE=FS_BASE, FS_LABEL=FS_LABEL, FS_TITLE=FS_TITLE)
    vals.update(override)
    saved = {k: getattr(FS, k) for k in vals}
    try:
        for k, v in vals.items():
            setattr(FS, k, v)
        yield vals
    finally:
        for k, v in saved.items():
            setattr(FS, k, v)


def _mh():
    import p2_map_helpers as MH
    return MH


def _checker():
    return importlib.import_module("88_p2_ijc_fig_checks")


# ------------------------------------------------------------------------------------------------ matplotlib style and figure
def apply_paper_style():
    """The batch 1 rcParams (Arial, TrueType embedding, 300 dpi, spines, ticks, mathtext in Arial) with the IJC font sizes."""
    import matplotlib.pyplot as plt
    rc = FS.apply_paper_style()
    upd = {"font.size": FS_BASE, "axes.titlesize": FS_TITLE, "axes.labelsize": FS_LABEL, "xtick.labelsize": FS_BASE,
           "ytick.labelsize": FS_BASE, "legend.fontsize": FS_LEGEND, "legend.title_fontsize": FS_LEGEND,
           "figure.titlesize": FS_TITLE, "figure.labelsize": FS_LABEL}
    plt.rcParams.update(upd)
    rc.update(upd)
    return rc


def resolve_width(width):
    """Width in cm from a name ('one', 'single', 'mid', 'full', 'two' ...) or a number; ValueError unless it is an IJC width."""
    if isinstance(width, str):
        if width.lower() not in WIDTH_NAMES:
            raise ValueError("width name %r is not one of %s" % (width, sorted(WIDTH_NAMES)))
        return WIDTH_NAMES[width.lower()]
    w = float(width)
    for a in WIDTHS_CM:
        if abs(w - a) <= WIDTH_TOL_CM:
            return a
    raise ValueError("figure width %.2f cm is not one of the IJC widths %s cm (provisional)" % (w, ", ".join("%g" % x for x in WIDTHS_CM)))


def width_label(w_cm):
    for a in WIDTHS_CM:
        if abs(float(w_cm) - a) <= WIDTH_TOL_CM:
            return WIDTH_LABELS[a]
    return None


def new_figure(width, height_cm, dpi=DPI):
    """Figure at its final print size: width one of 8.3, 12.0 or 17.0 cm (or a name), height at most 22.0 cm, at the export dpi
    (p2_figstyle.new_figure under the IJC widths)."""
    w = resolve_width(width)
    if float(height_cm) > MAX_HEIGHT_CM + 1e-9:
        raise ValueError("figure height %.2f cm exceeds %.1f cm" % (float(height_cm), MAX_HEIGHT_CM))
    with ijc_constants():
        fig = FS.new_figure(w, float(height_cm), dpi=dpi)
    fig._p2_ijc = dict(width_cm=w, height_cm=float(height_cm))
    return fig


def add_axes_cm(fig, x0_cm, y0_cm, w_cm, h_cm, **kw):
    """Axes placed in centimetres from the lower left corner of the figure."""
    W, H = fig.get_size_inches() * 2.54
    return fig.add_axes([x0_cm / W, y0_cm / H, w_cm / W, h_cm / H], **kw)


_SUP = {"0": "\u2070", "1": "\u00b9", "2": "\u00b2", "3": "\u00b3", "4": "\u2074", "5": "\u2075", "6": "\u2076", "7": "\u2077",
        "8": "\u2078", "9": "\u2079"}


def unit_label(s):
    """Unit text with exponents in the one Arial family: 'm3 s-1' -> 'm³ s$^{-1}$', 'km2' -> 'km²', 'mm d-1' -> 'mm d$^{-1}$'.
    Positive exponents use the Arial superscript glyphs, negative ones mathtext (Arial has no superscript minus). Pass the unit
    only ('ERA5' or 'CO2' would be read as a unit with an exponent)."""
    def rep(m):
        base, sign, digits = m.group(1), m.group(2), m.group(3)
        if sign:
            return "%s$^{-%s}$" % (base, digits)
        return base + "".join(_SUP[d] for d in digits)
    return re.sub(r"(?<![\w$^{])([A-Za-z]+)(-?)(\d+)(?![\w}])", rep, s)


# ------------------------------------------------------------------------------------------------ map wrappers with IJC sizes
def panel_letter(ax, txt, **kw):
    """Boxed panel letter (a), (b) ... of p2_map_helpers at FS_TITLE (9.5 pt)."""
    t = _mh().panel_letter(ax, txt, **kw)
    t.set_fontsize(FS_TITLE)
    return t


def key_text(ax, lon, lat, s, fs=None, **kw):
    return _mh().key_text(ax, lon, lat, s, fs=FS_LEGEND if fs is None else fs, **kw)


def key_mouth_entries(ax, lon, lat_rows, entries, dx_text=0.2, sea="Black Sea", fs=None):
    """p2_map_helpers.key_mouth_entries with the key texts at FS_LEGEND (7.0 pt)."""
    MH = _mh()
    for (lab, style), la in zip(entries, lat_rows):
        st = dict(style)
        for k_ in ("facecolor", "edgecolor"):
            if st.get(k_) == "sea":
                st[k_] = sea_colour(sea)
        MH.key_marker(ax, lon, la, st)
        key_text(ax, lon + dx_text, la, lab, fs=fs)


def deg_colorbar(ax, *a, fs=None, **kw):
    return _mh().deg_colorbar(ax, *a, fs=FS_LEGEND if fs is None else fs, **kw)


def place_sea_labels(fig, ax, coast, fs=None, **kw):
    return _mh().place_sea_labels(fig, ax, coast, fs=FS_LEGEND if fs is None else fs, **kw)


def draw_basemap(ax, coast, **kw):
    """p2_map_helpers.draw_basemap with the degree tick labels at FS_BASE (7.5 pt instead of 7.0 pt)."""
    out = _mh().draw_basemap(ax, coast, **kw)
    ax.tick_params(labelsize=FS_BASE)
    return out


def box_panel(ax, **kw):
    return _mh().box_panel(ax, **kw)


def outer_frame(fig, **kw):
    return _mh().outer_frame(fig, **kw)


def rasterise_dense(ax, **kw):
    return _mh().rasterise_dense(ax, **kw)


# ------------------------------------------------------------------------------------------------ text rules and live checks
DOUBLE_HYPHEN_RE = re.compile(r"(?<![\w-])--(?![\w-])|\w--\w|\s--\s")      # "--" used as a dash (options such as --figures pass)
TURKEY_RE = re.compile(r"\bTurkey\b")
PATH_RE = re.compile(r"\S*[/\\]\S*")                                          # file paths (the scratch folder name holds 'C--Users')


def strip_paths(s):
    """The string with every whitespace-delimited token that holds / or a backslash removed (for the '--' and 'Turkey' tests)."""
    return PATH_RE.sub(" ", s)


def text_rule_problems(s, allow_turkey=False):
    """Problems of one string against the text rules: U+2013 or U+2014 anywhere, '--' as a dash and 'Turkey' instead of 'Türkiye'
    outside file paths. allow_turkey for notes and metas, which may quote a reference title (Haltas et al. 2021, '... Turkey case
    study'); figure text never."""
    out = []
    if find_dashes(s):
        out.append("U+2013 or U+2014 in %r" % s[:80])
    s2 = strip_paths(s)
    if DOUBLE_HYPHEN_RE.search(s2):
        out.append("'--' used as a dash in %r" % s[:80])
    if not allow_turkey and TURKEY_RE.search(s2):
        out.append("'Turkey' instead of 'Türkiye' in %r" % s[:80])
    return out


def assert_text_rules(obj, where="text", allow_turkey=False):
    """Raise ValueError when a string, a list of strings or any Text artist of a figure breaks the text rules."""
    if isinstance(obj, str):
        texts = [obj]
    elif isinstance(obj, (list, tuple)):
        texts = [str(s) for s in obj]
    else:
        from matplotlib.text import Text
        texts = [t.get_text() for t in obj.findobj(Text) if t.get_text()]
    bad = [p for s in texts for p in text_rule_problems(s, allow_turkey=allow_turkey)]
    if bad:
        raise ValueError("%s: %s" % (where, "; ".join(bad[:6])))
    return True


def check_live(fig, min_pt=MIN_FONT_PT):
    """Check a drawn figure before export: width one of the IJC widths, height at most 22 cm, every drawn text at least min_pt,
    no U+2013 or U+2014, no '--' dash and no 'Turkey' in any Text artist. Returns dict(ok, problems, ...)."""
    from matplotlib.text import Text
    MH = _mh()
    w_cm, h_cm = (float(v) * 2.54 for v in fig.get_size_inches())
    problems = []
    if width_label(w_cm) is None:
        problems.append("width %.2f cm is not one of %s cm" % (w_cm, ", ".join("%g" % x for x in WIDTHS_CM)))
    if h_cm > MAX_HEIGHT_CM + 1e-6:
        problems.append("height %.2f cm exceeds %.1f cm" % (h_cm, MAX_HEIGHT_CM))
    live = MH.live_texts(fig)
    sizes = [float(t.get_fontsize()) for t in live]
    small = [(t.get_text().replace("\n", " ")[:40], round(float(t.get_fontsize()), 2)) for t in live if float(t.get_fontsize()) < min_pt - 1e-6]
    if small:
        problems.append("text below %.1f pt: %s" % (min_pt, small[:6]))
    for t in fig.findobj(Text):
        s = t.get_text()
        if s:
            problems += text_rule_problems(s)
    return dict(ok=not problems, problems=problems, width_cm=round(w_cm, 4), height_cm=round(h_cm, 4), width_label=width_label(w_cm),
                n_texts=len(live), fs_min=min(sizes) if sizes else None, fs_max=max(sizes) if sizes else None)


def check_files(paths, out=None, write=False, log=None):
    """File checks of code/88_p2_ijc_fig_checks.py on figure files or folders: returns (Results, report path or None, summary)."""
    return _checker().check_files(paths, out=out, write=write, log=log)


# ------------------------------------------------------------------------------------------------ export, notes, values
def logger(stem):
    """log(msg) writing to logs/<stem>.log (print plus append, timestamped); refuses the logs of the running computation."""
    if os.path.basename(stem).startswith("realrun_"):
        raise ValueError("logs/realrun_* belong to the running computation")
    os.makedirs(C.LOGS, exist_ok=True)
    return C.logger(C.LOGS + "/%s.log" % os.path.basename(stem))


def next_version(name, figures_dir=None):
    """Version k that save_figure will use for <name> (first k with no PNG, PDF or notes file), so that the values table can carry
    the same k; save_figure asserts nothing about it, the figure script compares rec['version'] with k."""
    return _mh().fresh_version(os.path.join(figures_dir or FIGURES_IJC, name))


def save_figure(fig, name, figures_dir=None, log=None, expect_width_cm=None, metadata=None, check=True):
    """Write <figures_dir>/<name>_v<k>.png (300 dpi) and .pdf (layers below zorder 1.9 rasterised at 300 dpi where the script called
    rasterise_dense; TrueType Arial embedded) at the first free k, through p2_map_helpers.export_figure under the IJC widths, then run
    the IJC file checks on the two files. Raises before writing when check_live fails, and after writing (files kept for inspection,
    as in batch 1) when a file check fails. Returns the export record with the IJC fields added (for write_notes)."""
    figures_dir = figures_dir or FIGURES_IJC
    os.makedirs(figures_dir, exist_ok=True)
    live = check_live(fig)
    if not live["ok"]:
        raise ValueError("figure %s breaks the IJC rules before export: %s" % (name, "; ".join(live["problems"][:8])))
    if expect_width_cm is not None and abs(live["width_cm"] - resolve_width(expect_width_cm)) > WIDTH_TOL_CM:
        raise ValueError("figure width %.2f cm, expected %.2f cm" % (live["width_cm"], resolve_width(expect_width_cm)))
    md = dict(metadata or {})
    md.setdefault("Subject", "this study figure for the %s" % JOURNAL)
    # export_figure refuses a PDF text span below FS.FS_MIN - 0.55 pt; the floor is set to the script size here, and the IJC file
    # check below applies 7.0 pt to every span that is not a sub- or superscript beside text of at least 7.0 pt
    with ijc_constants(FS_MIN=SCRIPT_MIN_PT + 0.55):
        rec = _mh().export_figure(fig, name, figures_dir=figures_dir, dpi=DPI, log=log, metadata=md)
    rec.update(journal=JOURNAL, widths_allowed_cm=list(WIDTHS_CM), widths_status=WIDTHS_STATUS, width_label=width_label(rec["width_cm"]),
               max_height_cm=MAX_HEIGHT_CM, min_font_pt=MIN_FONT_PT, live_check=live)
    if check:
        R, _, summ = check_files([rec["png"], rec["pdf"]], write=False)
        notes_warn = [w for w in summ["warn_rows"] if " NOTE: " in w]          # the notes file is written after the export
        summ["warn_rows"] = [w for w in summ["warn_rows"] if w not in notes_warn]
        summ["warn"] -= len(notes_warn)
        rec["ijc_checks"] = summ
        if log:
            log("IJC file checks of %s v%d: %d fail, %d warn, %d pass, %d info; PDF %s bytes" % (
                name, rec["version"], summ["fail"], summ["warn"], summ["pass"], summ["info"], fmt_thousands(rec["pdf_bytes"])))
        if summ["fail"]:
            raise AssertionError("IJC file checks failed for %s v%d (files kept for inspection): %s" % (name, rec["version"], summ["fail_rows"][:6]))
    return rec


def write_notes(record, drawn, data_files=(), counts=None, colours=None, colormaps=(), layout_checks=None, script=None, extra=None,
                values=None):
    """The batch 1 notes file (p2_figstyle.write_notes: files, what is drawn, data files with SHA-256, counts, colours, style, layout
    checks, json block p2_fig_notes; no caption, no interpretation) under the IJC widths and minimum font size, with the journal, the
    provisional widths and the IJC file check summary added under Other. values: the dict returned by write_values (its csv is added
    to the data files). Never overwrites."""
    data_files = list(data_files)
    if values:
        data_files.append(values["csv"])
    assert_allowed_inputs(data_files)
    assert_text_rules(list(drawn), "notes (what is drawn)", allow_turkey=True)
    ex = dict(journal=JOURNAL, widths_ijc_cm="8.3 single column, 12.0 intermediate, 17.0 full width", widths_status=WIDTHS_STATUS,
              width_this_figure="%.2f cm (%s)" % (record["width_cm"], record.get("width_label") or width_label(record["width_cm"])),
              max_height_cm=MAX_HEIGHT_CM, min_font_pt=MIN_FONT_PT,
              font_sizes_pt="minimum %.1f, legend %.1f, base %.1f, label %.1f, panel letter %.1f; mathtext scripts at 0.7 of the text size" % (
                  FS_MIN, FS_LEGEND, FS_BASE, FS_LABEL, FS_TITLE))
    s = record.get("ijc_checks")
    if s:
        ex["ijc_file_checks"] = "%d fail, %d warn, %d pass, %d info (code/88_p2_ijc_fig_checks.py)%s" % (
            s["fail"], s["warn"], s["pass"], s["info"], ("; warnings: %s" % "; ".join(s["warn_rows"][:4])) if s["warn_rows"] else "")
    if values:
        ex["values_table"] = "%s (%s rows, SHA-256 %s) with meta %s" % (values["csv"], fmt_thousands(values["n_rows"]), values["sha256"][:16], values["meta"])
    ex.update(dict(extra or {}))
    assert_text_rules([str(v) for v in ex.values()], "notes (other)", allow_turkey=True)
    with ijc_constants():
        return FS.write_notes(record, drawn, data_files=data_files, counts=counts, colours=colours, colormaps=colormaps,
                              layout_checks=layout_checks, script=script, extra=ex)


def write_values(table, name, version, script, scope, definitions, inputs, tables_dir=None, extra=None, float_format="%.6f"):
    """Figure values table of the batch 1 practice: every plotted number in <tables_dir>/p2_<name>_values_v<version>.csv (long table
    preferred: panel, quantity, sea_r2, ... value, unit, n) and a meta json with created, script, figure, version, journal, scope,
    definitions, inputs (path, bytes, mtime, SHA-256), row count, columns and the SHA-256 of the csv. A name already taken gets _r2,
    _r3 ... (never overwrites). table: pandas DataFrame or list of dicts. inputs: dict key -> path, or list of paths.
    Returns dict(csv, meta, sha256, n_rows)."""
    import pandas as pd
    tables_dir = tables_dir or FIGVALUES_IJC
    os.makedirs(tables_dir, exist_ok=True)
    df = table if isinstance(table, pd.DataFrame) else pd.DataFrame(list(table))
    inp = dict(inputs) if isinstance(inputs, dict) else {os.path.basename(p): p for p in inputs}
    assert_allowed_inputs(list(inp.values()))
    stem = "%s/p2_%s_values_v%d" % (tables_dir, name, int(version))
    p_csv, p_meta, n = stem + ".csv", stem + "_meta.json", 2
    while os.path.exists(p_csv) or os.path.exists(p_meta):
        p_csv, p_meta = "%s_r%d.csv" % (stem, n), "%s_r%d_meta.json" % (stem, n)
        n += 1
    text = df.to_csv(index=False, float_format=float_format, lineterminator="\n")
    assert_text_rules([text], "values table %s" % os.path.basename(p_csv), allow_turkey=True)
    data = text.encode("utf-8")
    sha = hashlib.sha256(data).hexdigest()
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=script, figure=name, version=int(version), journal=JOURNAL,
                scope=scope, gate="descriptive statistics of the inputs and P4 validation tables only; no P2 or P3 result (gate G2)",
                definitions=definitions, inputs={k: file_facts(v) for k, v in inp.items()}, n_rows=int(len(df)), columns=list(df.columns),
                csv_bytes=len(data), csv_sha256=sha)
    meta.update(dict(extra or {}))
    mtxt = json.dumps(meta, indent=1, ensure_ascii=False)
    assert_text_rules([mtxt], "values meta %s" % os.path.basename(p_meta), allow_turkey=True)
    with open(p_csv, "xb") as f:
        f.write(data)
    with open(p_meta, "x", encoding="utf-8") as f:
        f.write(mtxt)
    return dict(csv=p_csv.replace("\\", "/"), meta=p_meta.replace("\\", "/"), sha256=sha, n_rows=int(len(df)))


# ------------------------------------------------------------------------------------------------ report
if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    log = logger("p2_figstyle_ijc")
    log("=== p2_figstyle_ijc --report (%s)" % " ".join(sys.argv[1:]))
    log("journal %s; widths %s cm (%s); height at most %.1f cm; tolerance %.2f cm" % (
        JOURNAL, ", ".join("%g" % w for w in WIDTHS_CM), WIDTHS_STATUS, MAX_HEIGHT_CM, WIDTH_TOL_CM))
    log("fonts %s, minimum %.1f pt; sizes legend %.1f, base %.1f, label %.1f, title %.1f pt (batch 1 x %.4f, half points); scripts at least %.2f pt" % (
        FONT_FAMILY, MIN_FONT_PT, FS_LEGEND, FS_BASE, FS_LABEL, FS_TITLE, FS_SCALE, SCRIPT_MIN_PT))
    log("folders: figures %s, tables %s, figure values %s" % (FIGURES_IJC, TABLES_IJC, FIGVALUES_IJC))
    log("sea colours %s; member colours %s" % (SEA_COLOURS, MEMBER_COLOURS))
    log("unit_label examples: %s" % [unit_label(s) for s in ("m3 s-1", "km2", "mm d-1", "W m-2")])
    log("=== done")
