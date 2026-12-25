"""83_p2_fig_checks.py  Figure folder checker of this study: earlier layout figure rules, house rules and colour-vision distances, csv report.

Purpose
  Check every figure file of a folder (PNG, PDF, TIF, JPG, EPS, PS; the *_notes.md files written by p2_figstyle.write_notes are read
  as companions, not checked as figures) against the machine-checkable figure rules of review/journal_author_rules_2026-09-11_r2.md
  (section D), the widths of review/journal_word_template_notes_v2.md and the house rules of the this study figure style layer
  (code/p2_figstyle.py), and write one csv report. It extends the figure part of code/69_p2_journal_checks.py (rules F1 to F7 and D1
  of that script), which is not edited; the two scripts can run on the same folder. This script reads no this study result and never
  changes an input file.

Checks (id, severity, source)
  FMT   FAIL  figure format PDF, PS, EPS, JPG, PNG or TIF (rules D, Figure format); other files are listed as info and skipped
  WID   FAIL  width at least 8 cm (rules D); WARN when the width is not one of the template widths 8.3 or 12 cm (tolerance 0.05 cm)
  DPI   FAIL  raster figures at 300 dpi or more (tolerance 0.5 dpi; PNG stores dots per metre); raster images inside a PDF of at
              least 0.5 cm at 300 dpi or more (rules D)
  SIZE  FAIL  PDF at most 2 MB, other files at most 5 MB, all files together at most 30 MB; MB read as 1,000,000 bytes (rules D,
              stricter reading of the conflicting paragraphs)
  FONT  FAIL  fonts embedded in the PDF and exactly one family (rules D, one font family); WARN when the family is not the house
              family (p2_figstyle.FONT_FAMILY_KEY, Arial) or is a serif family
  FSZ   FAIL  no text span in the PDF below 6.5 pt (house minimum at print width); a lone character below 6.5 pt (sub- or superscript
              of mathtext) gives WARN, not FAIL
  PAN   FAIL  panel labels in the form (a), (b) (rules D): a text span that is a lone letter a to h with any bracketing or a bold
              lone letter must read (a); "A", "(A)", "a)", "a." fail
  COORD FAIL  coordinate labels in the form 30° N (rules D): a span of a number plus N, S, E or W must carry a degree sign and one
              space; "30E", "30 E", "30°E" fail
  UNIT  WARN  a space between number and unit (rules D): "10km", "5m", "3h" in the PDF text warn
  DASH  FAIL  no U+2013 or U+2014 in the PDF text or in the notes file (house rule)
  PAGE  WARN  one page per PDF figure (rules D, one file per figure)
  PAIR  WARN  every figure stem has both a PNG and a PDF with the same width (house rule: 300 dpi PNG plus vector PDF)
  NOTE  WARN  a notes file <stem>_notes.md with a p2_fig_notes json block exists for the stem (house rule)
  CVD   FAIL  colour vision: minimum pairwise CIEDE2000 among the categorical colours of the notes block under protanopia,
              deuteranopia and tritanopia (Machado, Oliveira and Fernandes 2009 simulation, code/p2_cvd.py) at or above the house
              pass value 10.0 (WARN from 5.0); minimum CIEDE2000 between neighbouring levels of every colour map named in the notes
              block sampled at 8 levels at or above 3.0. Without a notes block the p2_figstyle default sets are measured and the row
              carries status info. With --simulate the three simulated PNGs of every PNG figure are written next to the report.
  earlier layout rules that need the manuscript (captions in the text file, legend inside the figure, base map credits, neutral labels) and
  the house rules that need the figure script (legends on land outside Türkiye, letters clear of data) are not checked here; the
  latter are checked at draw time by p2_map_helpers.check_layout and recorded in the notes.

Inputs
  --figures DIR   folder (no recursion) or files; default p2_config.FIGURES
  --out PATH      csv report; default review/p2_fig_checks_<folder name>_v1.csv (never overwritten: _r2, _r3 ...)
  --widths LIST   accepted widths in cm, comma separated (default 8.3,12)
  --simulate      write the colour-vision simulations of every PNG figure into <report stem>_cvd/
  --selftest      build synthetic good and bad figures in a new folder under the scratch folder, check the expectations, exit 0
                  only when every expectation holds
Outputs
  the csv report (columns file, check, status, value, limit, detail), a summary line per status, a timestamped line in
  logs/83_p2_fig_checks.log; exit code 0 when no check fails, 1 otherwise, 2 for input errors.
Usage
  python code/83_p2_fig_checks.py --figures figures
  python code/83_p2_fig_checks.py --figures <scratch>/figures_smoke --out <scratch>/fig_checks.csv --simulate
  python code/83_p2_fig_checks.py --selftest

Created 11 September 2026 (figure style layer, before any figure is drawn; task of the D9 round). Needs Pillow, PyMuPDF, numpy,
matplotlib (self-test only) and the this study modules p2_config, p2_figstyle, p2_cvd.
"""
import os
import re
import sys
import csv
import json
import time
import argparse

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here)
import p2_config as C            # noqa: E402
import p2_figstyle as FS         # noqa: E402
import p2_cvd                    # noqa: E402

FIG_EXT = {".pdf", ".ps", ".eps", ".jpg", ".jpeg", ".png", ".tif", ".tiff"}
RASTER_EXT = {".png", ".jpg", ".jpeg", ".tif", ".tiff"}
SERIF_PREFIX = ("times", "georgia", "cambria", "garamond", "palatino", "bookantiqua", "century", "minion", "computermodern", "cmr", "nimbusroman", "liberationserif")
DPI_TOL = 0.5
LOGFILE = C.LOGS + "/83_p2_fig_checks.log"
PANEL_RE = re.compile(r"^[\(\[]?([a-hA-H])[\)\]\.]?$")
PANEL_OK_RE = re.compile(r"^\([a-h]\)$")
COORD_RE = re.compile(r"^(\d+(?:\.\d+)?)\s*(°)?\s*([NSEW])$")
COORD_OK_RE = re.compile(r"^\d+(?:\.\d+)?° [NSEW]$")
UNIT_RE = re.compile(r"(?<![A-Za-z0-9.,])\d+(?:\.\d+)?(km|mm|cm|m|h|d|kPa|hPa|Pa|%)(?![A-Za-z])")


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    print(line, flush=True)
    os.makedirs(os.path.dirname(LOGFILE), exist_ok=True)
    with open(LOGFILE, "a", encoding="utf-8") as f:
        f.write(line + "\n")


class Results:
    ORDER = {"fail": 0, "warn": 1, "pass": 2, "info": 3}

    def __init__(self):
        self.rows = []

    def add(self, file, check, severity, ok, value, limit, detail, status=None):
        st = status or ("pass" if ok else severity.lower())
        self.rows.append(dict(file=file, check=check, status=st, value=value, limit=limit, detail=detail))

    def counts(self):
        out = {"fail": 0, "warn": 0, "pass": 0, "info": 0}
        for r in self.rows:
            out[r["status"]] = out.get(r["status"], 0) + 1
        return out


def _fitz():
    try:
        import pymupdf as fitz
    except ImportError:
        import fitz
    return fitz


def figure_files(paths):
    files = []
    for p in paths:
        if os.path.isdir(p):
            files += sorted(os.path.join(p, q) for q in os.listdir(p) if os.path.isfile(os.path.join(p, q)) and not q.startswith("."))
        elif os.path.isfile(p):
            files.append(p)
        else:
            raise FileNotFoundError(p)
    return files


def stem_of(path):
    base = os.path.basename(path)
    if base.endswith("_notes.md"):
        return base[:-len("_notes.md")]
    return os.path.splitext(base)[0]


def check_raster(f, R, widths):
    from PIL import Image
    name = os.path.basename(f)
    with Image.open(f) as im:
        w, h = im.size; dpi = im.info.get("dpi")
        if not dpi and hasattr(im, "tag_v2"):
            xres, yres, unit = im.tag_v2.get(282), im.tag_v2.get(283), im.tag_v2.get(296, 2)
            if xres and yres:
                fx, fy = float(xres), float(yres)
                dpi = (fx * 2.54, fy * 2.54) if unit == 3 else ((fx, fy) if unit == 2 else None)
    if not dpi or float(dpi[0]) <= 0:
        R.add(name, "DPI", "FAIL", False, "", "%d dpi" % FS.DPI, "%d x %d px, no resolution metadata" % (w, h))
        R.add(name, "WID", "FAIL", False, "", ">= %g cm" % FS.WIDTH_MIN_CM, "width unknown without resolution metadata")
        return None
    dx, dy = float(dpi[0]), float(dpi[1])
    R.add(name, "DPI", "FAIL", min(dx, dy) >= FS.DPI - DPI_TOL, "%.1f x %.1f" % (dx, dy), ">= %d dpi" % FS.DPI, "%d x %d px" % (w, h))
    wcm = w / dx * 2.54
    _width_rows(name, wcm, R, widths)
    return wcm


def _width_rows(name, wcm, R, widths):
    if wcm < FS.WIDTH_MIN_CM - 0.005:
        R.add(name, "WID", "FAIL", False, "%.2f cm" % wcm, ">= %g cm" % FS.WIDTH_MIN_CM, "narrower than the earlier layout minimum")
    elif not any(abs(wcm - w) <= FS.WIDTH_TOL_CM for w in widths):
        R.add(name, "WID", "WARN", False, "%.2f cm" % wcm, "one of %s cm" % ", ".join("%g" % w for w in widths), "not a template width")
    else:
        R.add(name, "WID", "FAIL", True, "%.2f cm" % wcm, "one of %s cm" % ", ".join("%g" % w for w in widths), "template width")


def check_pdf(f, R, widths):
    fitz = _fitz()
    name = os.path.basename(f)
    doc = fitz.open(f)
    try:
        npages = doc.page_count
        R.add(name, "PAGE", "WARN", npages == 1, "%d" % npages, "1 page", "one page per figure")
        pg = doc[0]
        wcm, hcm = pg.rect.width / 72 * 2.54, pg.rect.height / 72 * 2.54
        _width_rows(name, wcm, R, widths)
        low, n_img, fams, not_emb, serif, spans = [], 0, {}, [], [], []
        text = ""
        for pno in range(npages):
            p = doc[pno]
            for info in p.get_image_info(xrefs=True):
                x0, y0, x1, y1 = info["bbox"]; wpt, hpt = abs(x1 - x0), abs(y1 - y0)
                if wpt / 72 * 2.54 < 0.5 or hpt / 72 * 2.54 < 0.5:
                    continue
                n_img += 1
                dx, dy = info["width"] / (wpt / 72.0), info["height"] / (hpt / 72.0)
                if min(dx, dy) < FS.DPI - DPI_TOL:
                    low.append("%d x %d px at %.0f x %.0f dpi" % (info["width"], info["height"], dx, dy))
            for ft in p.get_fonts(full=True):
                ext, ftype, basefont = ft[1], ft[2], ft[3]
                fam = FS.font_family_key(basefont)
                fams.setdefault(fam, set()).add(basefont)
                if ext == "n/a" and ftype != "Type3":
                    not_emb.append(basefont)
                if fam.startswith(SERIF_PREFIX):
                    serif.append(basefont)
            for b in p.get_text("dict")["blocks"]:
                for l in b.get("lines", []):
                    for s in l["spans"]:
                        if s["text"].strip():
                            spans.append((s["text"].strip(), float(s["size"]), int(s["flags"])))
            text += p.get_text() + "\n"
        if n_img:
            R.add(name, "DPI", "FAIL", not low, "%d image(s)" % n_img, ">= %d dpi" % FS.DPI, ("below 300 dpi: " + "; ".join(low[:4])) if low else "embedded raster at 300 dpi or more")
        else:
            R.add(name, "DPI", "FAIL", True, "no image", ">= %d dpi" % FS.DPI, "vector content only (no raster of 0.5 cm or more)")
        det = "families: %s; fonts: %s" % (", ".join(sorted(fams)) if fams else "none", ", ".join(sorted(set().union(*fams.values()))) if fams else "none")
        ok = (not not_emb) and len(fams) <= 1
        R.add(name, "FONT", "FAIL", ok, ", ".join(sorted(fams)) or "none", "one family, embedded", det + ("; not embedded: %s" % ", ".join(sorted(set(not_emb))) if not_emb else ""))
        if fams and (serif or sorted(fams)[0] != FS.FONT_FAMILY_KEY):
            R.add(name, "FONT", "WARN", False, ", ".join(sorted(fams)), FS.FONT_FAMILY_KEY, "serif font: %s" % ", ".join(sorted(set(serif))) if serif else "not the house family")
        # font sizes
        if spans:
            small = [(t, sz) for t, sz, fl in spans if sz < FS.FS_MIN - 0.05]
            small_long = [(t, sz) for t, sz in small if len(t) > 1]
            small_one = [(t, sz) for t, sz in small if len(t) == 1]
            R.add(name, "FSZ", "FAIL", not small_long, "%.2f pt min" % min(s[1] for s in spans), ">= %g pt" % FS.FS_MIN,
                  ("spans below the minimum: %s" % small_long[:5]) if small_long else "%d spans, %.2f to %.2f pt" % (len(spans), min(s[1] for s in spans), max(s[1] for s in spans)))
            if small_one:
                R.add(name, "FSZ", "WARN", False, "%.2f pt" % min(s[1] for s in small_one), ">= %g pt" % FS.FS_MIN, "lone characters below the minimum (sub- or superscripts): %s" % small_one[:6])
        else:
            R.add(name, "FSZ", "FAIL", True, "no text", ">= %g pt" % FS.FS_MIN, "no text spans", status="info")
        # panel labels
        cands = [(t, fl) for t, sz, fl in spans if PANEL_RE.match(t) and (t[0] in "([" or t[-1] in ")].") or (PANEL_RE.match(t) and (fl & 16))]
        bad = [t for t, fl in cands if not PANEL_OK_RE.match(t)]
        if cands:
            R.add(name, "PAN", "FAIL", not bad, ", ".join(sorted(set(t for t, _ in cands))), "(a), (b) ...", ("not in the form (a): %s" % sorted(set(bad))) if bad else "%d panel label(s)" % len(cands))
        else:
            R.add(name, "PAN", "FAIL", True, "none", "(a), (b) ...", "no panel label found", status="info")
        # coordinates
        coords = [t for t, sz, fl in spans if COORD_RE.match(t)]
        badc = [t for t in coords if not COORD_OK_RE.match(t)]
        if coords:
            R.add(name, "COORD", "FAIL", not badc, "%d label(s)" % len(coords), "30° N", ("not in the form 30° N: %s" % sorted(set(badc))[:6]) if badc else "coordinate labels %s" % sorted(set(coords))[:4])
        else:
            R.add(name, "COORD", "FAIL", True, "none", "30° N", "no coordinate label found", status="info")
        # units
        hits = sorted(set(m.group(0) for m in UNIT_RE.finditer(text)))
        R.add(name, "UNIT", "WARN", not hits, "%d" % len(hits), "number, space, unit", ("number and unit without a space: %s" % hits[:8]) if hits else "no number joined to a unit")
        # dashes
        nd = len(FS.find_dashes(text))
        R.add(name, "DASH", "FAIL", nd == 0, "%d" % nd, "0", "U+2013 or U+2014 in the PDF text" if nd else "no U+2013 or U+2014 in the PDF text")
        return wcm
    finally:
        doc.close()


def check_eps(f, R, widths):
    name = os.path.basename(f)
    head = open(f, "rb").read(65536).decode("latin-1", "replace")
    m = re.search(r"%%(?:HiRes)?BoundingBox:\s*([-+\d.]+)\s+([-+\d.]+)\s+([-+\d.]+)\s+([-+\d.]+)", head)
    if not m:
        R.add(name, "WID", "FAIL", False, "", ">= %g cm" % FS.WIDTH_MIN_CM, "no BoundingBox comment")
        return None
    llx, lly, urx, ury = map(float, m.groups())
    wcm = (urx - llx) / 72 * 2.54
    _width_rows(name, wcm, R, widths)
    R.add(name, "FONT", "FAIL", True, "", "", "PostScript: fonts and text not analysed", status="info")
    return wcm


def check_notes(stem, notes_path, R):
    name = os.path.basename(notes_path) if notes_path else stem
    if not notes_path:
        R.add(stem, "NOTE", "WARN", False, "missing", "<stem>_notes.md", "no notes file for this figure stem")
        return None
    txt = open(notes_path, encoding="utf-8").read()
    nd = len(FS.find_dashes(txt))
    R.add(name, "DASH", "FAIL", nd == 0, "%d" % nd, "0", "U+2013 or U+2014 in the notes" if nd else "no U+2013 or U+2014 in the notes")
    block = FS.read_notes_block(notes_path)
    R.add(name, "NOTE", "WARN", block is not None, "present" if block else "no json block", "p2_fig_notes block", "notes file with a p2_fig_notes block" if block else "notes file without the p2_fig_notes block")
    return block


def check_cvd(stem, block, R):
    src = "notes block" if block else "p2_figstyle defaults (no notes block)"
    cat = (block or {}).get("categorical") or None
    maps = (block or {}).get("colormaps") or None
    if not block:
        cat = dict(FS.SEA_COLOURS, **FS.MEMBER_COLOURS); maps = list(FS.CMAPS.values())
    status_override = None if block else "info"
    if cat and len(cat) >= 2:
        r = p2_cvd.categorical_report(cat)
        det = "; ".join("%s %.1f (%s vs %s)" % (k, r[k]["min_de"], r[k]["pair"][0], r[k]["pair"][1]) for k in p2_cvd.KINDS)
        ok = r["worst"] >= p2_cvd.CATEGORICAL_PASS
        sev = "WARN" if r["worst"] >= p2_cvd.CATEGORICAL_WARN else "FAIL"
        R.add(stem, "CVD", sev, ok, "%.2f" % r["worst"], ">= %g" % p2_cvd.CATEGORICAL_PASS, "%s, %d categorical colours, CIEDE2000 minimum under simulated deficiency: %s" % (src, len(cat), det), status=status_override)
    elif cat is not None:
        R.add(stem, "CVD", "FAIL", True, "%d colour(s)" % len(cat), ">= %g" % p2_cvd.CATEGORICAL_PASS, "%s: fewer than two categorical colours" % src, status="info")
    for m in (maps or []):
        try:
            r = p2_cvd.colormap_report(FS.cmap(m), n=8)
        except Exception as e:
            R.add(stem, "CVD", "FAIL", False, m, ">= %g" % p2_cvd.LEVELS_PASS, "colour map %s cannot be checked: %s" % (m, e), status=status_override)
            continue
        det = "; ".join("%s %.1f (levels %d and %d of 8)" % (k, r[k]["min_de"], r[k]["pair"][0] + 1, r[k]["pair"][1] + 1) for k in p2_cvd.KINDS)
        R.add(stem, "CVD", "FAIL", r["worst"] >= p2_cvd.LEVELS_PASS, "%.2f" % r["worst"], ">= %g" % p2_cvd.LEVELS_PASS, "%s, colour map %s, adjacent-level CIEDE2000 minimum: %s" % (src, m, det), status=status_override)


def run(figures, out, widths, simulate=False):
    R = Results()
    files = figure_files(figures)
    if not files:
        raise FileNotFoundError("no files in %s" % figures)
    notes = {stem_of(f): f for f in files if f.endswith("_notes.md")}
    figs = [f for f in files if not f.endswith("_notes.md")]
    total = 0
    widths_by_stem = {}
    for f in figs:
        name = os.path.basename(f); ext = os.path.splitext(f)[1].lower(); size = os.path.getsize(f)
        if ext not in FIG_EXT:
            R.add(name, "FMT", "FAIL", True, ext or "none", "PDF, PS, EPS, JPG, PNG, TIF", "not a figure file, skipped", status="info")
            continue
        total += size
        R.add(name, "FMT", "FAIL", True, ext[1:].upper(), "PDF, PS, EPS, JPG, PNG, TIF", "allowed format")
        lim = FS.PDF_MAX_BYTES if ext == ".pdf" else FS.OTHER_MAX_BYTES
        R.add(name, "SIZE", "FAIL", size <= lim, "%s bytes" % FS.fmt_thousands(size), "<= %s bytes" % FS.fmt_thousands(lim), "%.2f MB" % (size / 1e6))
        try:
            if ext in RASTER_EXT:
                w = check_raster(f, R, widths)
            elif ext == ".pdf":
                w = check_pdf(f, R, widths)
            else:
                w = check_eps(f, R, widths)
        except Exception as e:
            R.add(name, "FMT", "FAIL", False, ext[1:].upper(), "", "file could not be analysed: %s" % e); w = None
        widths_by_stem.setdefault(stem_of(f), {})[ext] = w
    R.add("all figure files", "SIZE", "FAIL", total <= FS.TOTAL_MAX_BYTES, "%s bytes" % FS.fmt_thousands(total), "<= %s bytes" % FS.fmt_thousands(FS.TOTAL_MAX_BYTES), "%d figure file(s), %.2f MB in total" % (len(figs), total / 1e6))
    for stem, exts in sorted(widths_by_stem.items()):
        has_png, has_pdf = ".png" in exts, ".pdf" in exts
        same = has_png and has_pdf and exts[".png"] is not None and exts[".pdf"] is not None and abs(exts[".png"] - exts[".pdf"]) <= 0.03
        R.add(stem, "PAIR", "WARN", has_png and has_pdf and same, "+".join(sorted(e[1:] for e in exts)), "png and pdf, same width",
              "PNG %.2f cm and PDF %.2f cm" % (exts[".png"], exts[".pdf"]) if (has_png and has_pdf and exts[".png"] and exts[".pdf"]) else "PNG and PDF are not both present")
        block = check_notes(stem, notes.get(stem), R)
        check_cvd(stem, block, R)
        if simulate and has_png:
            sim_dir = os.path.splitext(out)[0] + "_cvd"
            png = os.path.join(os.path.dirname(figures[0]) if os.path.isfile(figures[0]) else figures[0], stem + ".png")
            if os.path.isfile(png):
                paths = p2_cvd.simulate_png(png, sim_dir)
                R.add(stem, "CVD", "FAIL", True, "3 files", "", "simulated PNGs: %s" % "; ".join(os.path.basename(p) for p in paths.values()), status="info")
    for stem in notes:
        if stem not in widths_by_stem:
            R.add(stem, "NOTE", "WARN", False, "orphan", "", "notes file without a figure file")
    R.rows.sort(key=lambda r: (r["file"], Results.ORDER.get(r["status"], 9), r["check"]))
    out = C.fresh(out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["file", "check", "status", "value", "limit", "detail"]); w.writeheader()
        for r in R.rows:
            w.writerow(r)
    return R, out


def selftest(scratch):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    d = C.fresh(os.path.join(scratch, "fig_checks_selftest"))
    os.makedirs(d)
    FS.apply_paper_style()
    # good: 12 cm wide, Arial, (a), 30° N, 1,000 km, notes with the default palettes
    fig = FS.new_figure(FS.WIDTH_TWO_COL_CM, 5.0); ax = fig.add_axes([0.1, 0.15, 0.85, 0.8])
    ax.plot([0, 1], [0, 1], color=FS.SEA_COLOURS["Black Sea"]); ax.text(0.05, 0.9, "(a)", fontweight="bold", fontsize=FS.FS_TITLE)
    ax.text(0.3, 0.5, "30° N"); ax.text(0.3, 0.3, "1,000 km"); ax.set_xlabel("Upland area (km²)")
    fig.savefig(os.path.join(d, "good_v1.png"), dpi=300); fig.savefig(os.path.join(d, "good_v1.pdf"), dpi=300); plt.close(fig)
    rec = dict(name="good", version=1, notes=os.path.join(d, "good_v1_notes.md"), png=os.path.join(d, "good_v1.png"), pdf=os.path.join(d, "good_v1.pdf"),
               png_px=(1417, 591), dpi=300.0, width_cm=12.0, height_cm=5.0, png_bytes=1, pdf_page_cm=(12.0, 5.0), pdf_bytes=1, n_pages=1, fonts=["ArialMT"], font_families=["arial"])
    FS.write_notes(rec, ["synthetic line"], colours=dict(FS.SEA_COLOURS, **FS.MEMBER_COLOURS), colormaps=["batlow", "vik"], script="83 selftest")
    # bad: 6 cm wide, 150 dpi PNG, DejaVu Sans, "A" and "a)", "30E", "10km", an en dash, 5 pt text, and a close colour pair in the notes
    fig = plt.figure(figsize=(6 / 2.54, 4 / 2.54), dpi=150); ax = fig.add_axes([0.1, 0.15, 0.85, 0.8])
    ax.plot([0, 1], [0, 1]); ax.text(0.05, 0.9, "A", fontweight="bold", fontsize=9, family="DejaVu Sans"); ax.text(0.5, 0.9, "a)", fontweight="bold", fontsize=9)
    ax.text(0.3, 0.5, "30E"); ax.text(0.3, 0.3, "10km"); ax.text(0.6, 0.3, "1981" + chr(0x2013) + "2024", fontsize=5.0)    # en dash built from its code point (house rule: no dash character in any file)
    fig.savefig(os.path.join(d, "bad_v1.png"), dpi=150); fig.savefig(os.path.join(d, "bad_v1.pdf"), dpi=150); plt.close(fig)
    rec2 = dict(rec, name="bad", notes=os.path.join(d, "bad_v1_notes.md"), png=os.path.join(d, "bad_v1.png"), pdf=os.path.join(d, "bad_v1.pdf"), width_cm=6.0, font_families=["dejavusans"])
    FS.write_notes(rec2, ["synthetic line"], colours={"x": "#332288", "y": "#342289", "z": "#117733"}, colormaps=["batlow"], script="83 selftest")
    # a PNG-only stem without notes
    fig = FS.new_figure(FS.WIDTH_ONE_COL_CM, 4.0); fig.savefig(os.path.join(d, "lonely_v1.png"), dpi=300); plt.close(fig)
    R, out = run([d], os.path.join(d, "report.csv"), list(FS.WIDTHS_CM))
    E = [  # (file, check, expected status)
        ("good_v1.png", "DPI", "pass"), ("good_v1.png", "WID", "pass"), ("good_v1.pdf", "WID", "pass"), ("good_v1.pdf", "FONT", "pass"), ("good_v1.pdf", "FSZ", "pass"),
        ("good_v1.pdf", "PAN", "pass"), ("good_v1.pdf", "COORD", "pass"), ("good_v1.pdf", "UNIT", "pass"), ("good_v1.pdf", "DASH", "pass"), ("good_v1.pdf", "SIZE", "pass"),
        ("good_v1.pdf", "PAGE", "pass"), ("good_v1", "PAIR", "pass"), ("good_v1_notes.md", "NOTE", "pass"), ("good_v1", "CVD", "pass"),
        ("bad_v1.png", "DPI", "fail"), ("bad_v1.png", "WID", "fail"), ("bad_v1.pdf", "WID", "fail"), ("bad_v1.pdf", "FONT", "fail"), ("bad_v1.pdf", "FSZ", "fail"),
        ("bad_v1.pdf", "PAN", "fail"), ("bad_v1.pdf", "COORD", "fail"), ("bad_v1.pdf", "UNIT", "warn"), ("bad_v1.pdf", "DASH", "fail"), ("bad_v1", "CVD", "fail"),
        ("lonely_v1", "PAIR", "warn"), ("lonely_v1", "NOTE", "warn"), ("lonely_v1", "CVD", "info"), ("all figure files", "SIZE", "pass")]   # per-stem rows carry the full stem (name_v1)
    n_ok = 0; missed = []
    for file, check, exp in E:
        rows = [r for r in R.rows if r["file"] == file and r["check"] == check]
        got = sorted(set(r["status"] for r in rows), key=lambda s: Results.ORDER.get(s, 9))
        hit = bool(rows) and got[0] == exp
        n_ok += int(hit)
        if not hit:
            missed.append("%s %s expected %s got %s" % (file, check, exp, got or "no row"))
    log("selftest: %d of %d expectations met; report %s" % (n_ok, len(E), out))
    for m in missed:
        log("  missed: %s" % m)
    return n_ok == len(E)


def main(argv=None):
    ap = argparse.ArgumentParser(description="this study figure folder checks (earlier layout rules, house rules, colour vision)")
    ap.add_argument("--figures", nargs="*", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--widths", default=",".join("%g" % w for w in FS.WIDTHS_CM))
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--scratch", default=C.SCRATCH)
    a = ap.parse_args(argv)
    log("=== 83_p2_fig_checks %s" % " ".join(sys.argv[1:]))
    if a.selftest:
        ok = selftest(a.scratch)
        log("=== selftest %s" % ("passed" if ok else "FAILED"))
        return 0 if ok else 1
    figures = a.figures or [C.FIGURES]
    widths = [float(x) for x in a.widths.split(",") if x.strip()]
    folder = os.path.basename(os.path.normpath(figures[0])) if os.path.isdir(figures[0]) else "files"
    out = a.out or os.path.join(C.REVIEW, "p2_fig_checks_%s_v1.csv" % folder)
    try:
        R, out = run(figures, out, widths, simulate=a.simulate)
    except FileNotFoundError as e:
        log("input error: %s" % e)
        return 2
    c = R.counts()
    for r in R.rows:
        if r["status"] in ("fail", "warn"):
            log("%-5s %-5s %-28s %s" % (r["status"].upper(), r["check"], r["file"], r["detail"]))
    log("=== %d rows: %d fail, %d warn, %d pass, %d info; report %s" % (len(R.rows), c["fail"], c["warn"], c["pass"], c["info"], out))
    return 1 if c["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
