"""88_p2_ijc_fig_checks.py  Figure checker of this study for the paper: print widths,
height, dpi, fonts, text rules and colour vision, csv report.

Purpose
  Check figure files (PNG, PDF; the *_notes.md files written by p2_figstyle_ijc.write_notes are read as companions) against the IJC
  rules of the style layer code/p2_figstyle_ijc.py and the house rules of this study. The per-file checks of code/83_p2_fig_checks.py
  (earlier layout batch 1 checker, not edited) are imported and run with the IJC widths and the 7.0 pt minimum set on p2_figstyle for the
  duration of the call (p2_figstyle_ijc.ijc_constants); the width and font size rows of script 83 are replaced by the IJC rows below,
  every other row of script 83 is kept. This script reads no this study result and never changes an input file.

Checks (id, severity; rows of script 83 marked 83)
  FMT    FAIL  figure format (83)
  SIZE   FAIL  PDF at most 2,000,000 bytes, other files at most 5,000,000 bytes, all files at most 30,000,000 bytes (83, house limits);
               the PDF size is reported in bytes and MB on every PDF row
  WID    FAIL  page width (PDF) or pixel width over dpi (PNG) equal to 8.3, 12.0 or 17.0 cm within 0.05 cm (IJC, provisional widths)
  HGT    FAIL  height at most 22.0 cm (IJC)
  DPI    FAIL  PNG at 300 dpi or more; raster images inside a PDF at 300 dpi or more (83)
  FONT   FAIL  fonts embedded in the PDF and exactly one family (83); FAIL when that family is a serif family (IJC: one sans-serif
               family); WARN when it is not Arial (83)
  FSZ    FAIL  no text span of the PDF below 7.0 pt (tolerance 0.05 pt), lone characters included (IJC). A span below 7.0 pt counts as
               a sub- or superscript, and gives WARN instead, when it has at most 4 characters, is at least 4.9 pt (0.7 x 7.0), lies
               beside a span of at least 7.0 pt (boxes within half that span's size) and measures 0.62 to 0.78 of that span's size
               (matplotlib mathtext draws scripts at 0.7 of the text size)
  PAN    FAIL  panel labels in the form (a), (b) (83)
  COORD  FAIL  coordinate labels in the form 30° N (83)
  UNIT   WARN  a space between number and unit (83)
  DASH   FAIL  no U+2013 or U+2014 in the PDF text or in the notes file (83)
  TXT    FAIL  no '--' used as a dash and no 'Turkey' in the PDF text; WARN for American spellings (color, gray, center, meter, liter,
               modeled, labeled, behavior, analyze, catalog, neighbor, favor) and for integers of five or more digits without
               thousands separators (IDs may be meant; an identifier labelled "HYRIV <digits>" is exempt and listed in an INFO
               row, 26 September 2026); in the notes '--' as a dash fails and 'Turkey' warns (a quoted reference
               title such as Haltas et al. 2021 may hold it); file paths are left out of the '--' and 'Turkey' tests (the scratch
               folder name holds 'C--Users') (IJC text rules of the author)
  PAGE   WARN  one page per PDF (83)
  PAIR   FAIL  every figure stem has a PNG and a PDF of the same width and height within 0.03 cm (IJC house practice)
  NOTE   WARN  a notes file with a p2_fig_notes json block exists for the stem (83)
  JRN    WARN  the notes file names the journal (written by p2_figstyle_ijc.write_notes)
  CVD    FAIL  colour-vision distances of the categorical colours and colour maps named in the notes block (83)
  Not checked here: legends on land outside Türkiye, letters clear of data, no national borders (checked at draw time by
  p2_map_helpers.check_layout and recorded in the notes), British spelling beyond the word list, captions (the author's text).

Inputs
  --figures PATHS  folders (no recursion) or files; default figures/IJC
  --out PATH       csv report; default review/p2_ijc_fig_checks_<folder name>_v1.csv (never overwritten: _r2, _r3 ...)
  --selftest       draw synthetic figures in a new folder under the scratch folder (--scratch, default p2_config.SCRATCH), check
                   the expectations, exit 0 only when every expectation holds; nothing is written to figures/ or tables/
Outputs
  the csv report (columns file, check, status, value, limit, detail), one summary line, a timestamped log in
  logs/88_p2_ijc_fig_checks.log; exit code 0 when no check fails, 1 otherwise, 2 for input errors.
Usage
  python -B code/88_p2_ijc_fig_checks.py --figures figures/IJC
  python -B code/88_p2_ijc_fig_checks.py --selftest
  from a figure script: FI.check_files([png, pdf, notes]) -> (Results, report or None, summary)

Created 24 September 2026 (IJC retarget, with code/p2_figstyle_ijc.py). Needs Pillow, PyMuPDF, numpy, matplotlib, pandas (self-test)
and the this study modules p2_config, p2_figstyle, p2_figstyle_ijc, p2_map_helpers, p2_cvd and 83_p2_fig_checks.py.
"""
import os
import re
import sys
import csv
import time
import argparse
import importlib

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
_here = os.path.dirname(os.path.abspath(__file__))
if _here not in sys.path:
    sys.path.insert(0, _here)
import p2_config as C              # noqa: E402
import p2_figstyle as FS           # noqa: E402
import p2_figstyle_ijc as FI       # noqa: E402
M83 = importlib.import_module("83_p2_fig_checks")

LOGFILE = C.LOGS + "/88_p2_ijc_fig_checks.log"
SIZE_TOL_PT = 0.05
PAIR_TOL_CM = 0.03
REPLACED_83 = ("WID", "FSZ")          # rows of script 83 replaced by the IJC rows
AMERICAN_RE = re.compile(r"\b(colors?|colored|gray|centers?|centered|meters?|liters?|modeled|modeling|labeled|labeling|"
                         r"behaviors?|analyzed?|catalogs?|neighbors?|favor)\b", re.I)
BIGINT_RE = re.compile(r"(?<![\d,.])\d{5,}(?![\d,.])")
# 26 September 2026: a HydroRIVERS identifier written "HYRIV <digits>" is an identifier, not a number, and is exempt from the
# thousands-separator rule (same pattern as IDENT_RE of code/107_p2_ijc_table04_jrp_headline.py v4); a bare identifier still warns.
# State before this change: code/_prev/88_p2_ijc_fig_checks_pre_hyrivexempt_2026-09-26.py
IDENT_RE = re.compile(r"\bHYRIV[  ](\d+)(?![\d,.])")


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    print(line, flush=True)
    os.makedirs(os.path.dirname(LOGFILE), exist_ok=True)
    with open(LOGFILE, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def _quiet(msg):
    pass


# ------------------------------------------------------------------------------------------------ measurements
def png_size_cm(path):
    info = FI._mh().inspect_png(path)
    if not info["dpi"]:
        return None
    return (info["px"][0] / info["dpi"][0] * 2.54, info["px"][1] / info["dpi"][1] * 2.54, info["dpi"])


def pdf_facts(path):
    """Page size (cm), spans (text, size, bbox, font), fonts and text of a PDF (PyMuPDF)."""
    fitz = M83._fitz()
    doc = fitz.open(path)
    try:
        pg = doc[0]
        spans = []
        for pno in range(doc.page_count):
            for b in doc[pno].get_text("dict")["blocks"]:
                for ln in b.get("lines", []):
                    for s in ln["spans"]:
                        t = s["text"].strip()
                        if t:
                            spans.append(dict(text=t, size=float(s["size"]), bbox=tuple(float(v) for v in s["bbox"]), font=s["font"], page=pno))
        text = "\n".join(doc[p].get_text() for p in range(doc.page_count))
        return dict(page_cm=(pg.rect.width / 72 * 2.54, pg.rect.height / 72 * 2.54), spans=spans, text=text, bytes=os.path.getsize(path))
    finally:
        doc.close()


def _near(a, b, pad):
    return a[0] <= b[2] + pad and b[0] <= a[2] + pad and a[1] <= b[3] + pad and b[1] <= a[3] + pad


def classify_small_spans(spans, min_pt=FI.MIN_FONT_PT):
    """(scripts, small): spans below min_pt split into mathtext sub- or superscripts beside text of at least min_pt, and the rest."""
    scripts, small = [], []
    big = [s for s in spans if s["size"] >= min_pt - SIZE_TOL_PT]
    for s in spans:
        if s["size"] >= min_pt - SIZE_TOL_PT:
            continue
        is_script = False
        if len(s["text"]) <= 4 and s["size"] >= FI.SCRIPT_MIN_PT - SIZE_TOL_PT:
            for b in big:
                if b["page"] == s["page"] and 0.62 <= s["size"] / b["size"] <= 0.78 and _near(s["bbox"], b["bbox"], 0.5 * b["size"]):
                    is_script = True
                    break
        (scripts if is_script else small).append(s)
    return scripts, small


# ------------------------------------------------------------------------------------------------ IJC rows
def _width_row(name, wcm, R):
    lab = FI.width_label(wcm)
    R.add(name, "WID", "FAIL", lab is not None, "%.2f cm" % wcm, "one of %s cm (+/- %.2f)" % (", ".join("%g" % w for w in FI.WIDTHS_CM), FI.WIDTH_TOL_CM),
          ("IJC %s width (provisional)" % lab) if lab else "not an IJC width")


def _height_row(name, hcm, R):
    R.add(name, "HGT", "FAIL", hcm <= FI.MAX_HEIGHT_CM + 0.005, "%.2f cm" % hcm, "<= %.1f cm" % FI.MAX_HEIGHT_CM, "page height" if hcm <= FI.MAX_HEIGHT_CM + 0.005 else "taller than the IJC limit")


def _fsz_rows(name, spans, R):
    if not spans:
        R.add(name, "FSZ", "FAIL", True, "no text", ">= %g pt" % FI.MIN_FONT_PT, "no text spans", status="info")
        return
    scripts, small = classify_small_spans(spans)
    lo, hi = min(s["size"] for s in spans), max(s["size"] for s in spans)
    body = [s["size"] for s in spans if s not in scripts]
    R.add(name, "FSZ", "FAIL", not small, "%.2f pt min" % (min(body) if body else lo), ">= %g pt" % FI.MIN_FONT_PT,
          ("spans below %.1f pt: %s" % (FI.MIN_FONT_PT, [(s["text"][:30], round(s["size"], 2)) for s in small[:6]])) if small
          else "%d spans, %.2f to %.2f pt (scripts excluded: %d)" % (len(spans), lo, hi, len(scripts)))
    if scripts:
        R.add(name, "FSZ", "WARN", False, "%.2f pt" % min(s["size"] for s in scripts), ">= %g pt" % FI.MIN_FONT_PT,
              "sub- or superscripts below %.1f pt beside text of at least %.1f pt (mathtext at 0.7 of the text size, at least %.2f pt): %s" % (
                  FI.MIN_FONT_PT, FI.MIN_FONT_PT, FI.SCRIPT_MIN_PT, sorted(set((s["text"], round(s["size"], 2)) for s in scripts))[:6]))


def _txt_rows(name, text, R):
    bad = []
    t2 = FI.strip_paths(text)
    if FI.DOUBLE_HYPHEN_RE.search(t2):
        bad.append("'--' used as a dash")
    if FI.TURKEY_RE.search(t2):
        bad.append("'Turkey' (write 'Türkiye')")
    R.add(name, "TXT", "FAIL", not bad, "%d" % len(bad), "no '--' dash, 'Türkiye'", "; ".join(bad) if bad else "no '--' dash, no 'Turkey'")
    am = sorted(set(m.group(0) for m in AMERICAN_RE.finditer(text)))
    ids = sorted(set(m.group(1) for m in IDENT_RE.finditer(text)))
    big = sorted(set(m.group(0) for m in BIGINT_RE.finditer(IDENT_RE.sub("HYRIV", text))))
    if am:
        R.add(name, "TXT", "WARN", False, ", ".join(am[:6]), "British spelling", "American spelling in the figure text: %s" % am[:8])
    if big:
        R.add(name, "TXT", "WARN", False, "%d" % len(big), "15,706", "integers of five or more digits without thousands separators (fine for IDs): %s" % big[:8])
    if ids:
        R.add(name, "TXT", "INFO", True, "%d" % len(ids), "HYRIV <id>", "HydroRIVERS identifiers labelled 'HYRIV <id>', exempt from the "
              "thousands-separator rule: %s" % ids[:8], status="info")


def _font_serif_row(name, R, start):
    """IJC: the one family of the PDF must be sans-serif (script 83 only warns for a serif family)."""
    for r in R.rows[start:]:
        if r["file"] == name and r["check"] == "FONT" and r["status"] == "warn" and r["detail"].startswith("serif font"):
            R.add(name, "FONT", "FAIL", False, r["value"], "one sans-serif family", "IJC: " + r["detail"])
            return


def _drop_rows(R, start, name, checks):
    R.rows[start:] = [r for r in R.rows[start:] if not (r["file"] == name and r["check"] in checks)]


# ------------------------------------------------------------------------------------------------ run
def check_files(paths, out=None, write=True, log=None):
    """Check figure files and folders against the IJC rules. Returns (Results, report path or None, summary dict with the status
    counts, fail_rows, warn_rows, pdf_bytes per PDF and ok)."""
    log = log or _quiet
    R = M83.Results()
    files = M83.figure_files([paths] if isinstance(paths, str) else list(paths))
    if not files:
        raise FileNotFoundError("no files in %s" % (paths,))
    notes = {M83.stem_of(f): f for f in files if f.endswith("_notes.md")}
    figs = [f for f in files if not f.endswith("_notes.md")]
    total, dims, pdf_bytes = 0, {}, {}
    widths = list(FI.WIDTHS_CM)
    with FI.ijc_constants():
        for f in figs:
            name = os.path.basename(f); ext = os.path.splitext(f)[1].lower(); size = os.path.getsize(f)
            if ext not in M83.FIG_EXT:
                R.add(name, "FMT", "FAIL", True, ext or "none", "PDF, PS, EPS, JPG, PNG, TIF", "not a figure file, skipped", status="info")
                continue
            total += size
            R.add(name, "FMT", "FAIL", True, ext[1:].upper(), "PDF, PS, EPS, JPG, PNG, TIF", "allowed format")
            lim = FS.PDF_MAX_BYTES if ext == ".pdf" else FS.OTHER_MAX_BYTES
            R.add(name, "SIZE", "FAIL", size <= lim, "%s bytes" % FS.fmt_thousands(size), "<= %s bytes" % FS.fmt_thousands(lim), "%.2f MB" % (size / 1e6))
            start = len(R.rows)
            wh = None
            try:
                if ext in M83.RASTER_EXT:
                    M83.check_raster(f, R, widths)
                    s = png_size_cm(f)
                    if s:
                        wh = (s[0], s[1])
                elif ext == ".pdf":
                    M83.check_pdf(f, R, widths)
                    pf = pdf_facts(f)
                    wh = pf["page_cm"]; pdf_bytes[name] = pf["bytes"]
                    _drop_rows(R, start, name, REPLACED_83)
                    _fsz_rows(name, pf["spans"], R)
                    _txt_rows(name, pf["text"], R)
                    _font_serif_row(name, R, start)
                else:
                    M83.check_eps(f, R, widths)
            except Exception as e:
                R.add(name, "FMT", "FAIL", False, ext[1:].upper(), "", "file could not be analysed: %s" % e)
            _drop_rows(R, start, name, ("WID",))
            if wh:
                _width_row(name, wh[0], R); _height_row(name, wh[1], R)
            elif ext in (".png", ".pdf"):
                R.add(name, "WID", "FAIL", False, "", "", "size unknown (no resolution metadata or unreadable)")
            dims.setdefault(M83.stem_of(f), {})[ext] = wh
        R.add("all figure files", "SIZE", "FAIL", total <= FS.TOTAL_MAX_BYTES, "%s bytes" % FS.fmt_thousands(total), "<= %s bytes" % FS.fmt_thousands(FS.TOTAL_MAX_BYTES),
              "%d figure file(s), %.2f MB in total" % (len(figs), total / 1e6))
        for stem, exts in sorted(dims.items()):
            png, pdf = exts.get(".png"), exts.get(".pdf")
            ok = png is not None and pdf is not None and abs(png[0] - pdf[0]) <= PAIR_TOL_CM and abs(png[1] - pdf[1]) <= PAIR_TOL_CM
            R.add(stem, "PAIR", "FAIL", ok, "+".join(sorted(e[1:] for e in exts)), "png and pdf, same size",
                  ("PNG %.2f x %.2f cm, PDF %.2f x %.2f cm" % (png[0], png[1], pdf[0], pdf[1])) if (png and pdf) else "PNG and PDF are not both present")
            block = M83.check_notes(stem, notes.get(stem), R)
            if notes.get(stem):
                txt = open(notes[stem], encoding="utf-8").read()
                R.add(os.path.basename(notes[stem]), "JRN", "WARN", FI.JOURNAL in txt, "present" if FI.JOURNAL in txt else "missing", FI.JOURNAL,
                      "notes name the journal" if FI.JOURNAL in txt else "notes not written by p2_figstyle_ijc.write_notes")
                body = FI.strip_paths(re.sub(r"```json p2_fig_notes.*?```", "", txt, flags=re.S))
                bad = FI.DOUBLE_HYPHEN_RE.search(body)
                R.add(os.path.basename(notes[stem]), "TXT", "FAIL", not bad, "0" if not bad else "1", "no '--' dash",
                      "'--' used as a dash in the notes" if bad else "no '--' dash in the notes")
                if FI.TURKEY_RE.search(body):
                    R.add(os.path.basename(notes[stem]), "TXT", "WARN", False, "Turkey", "Türkiye",
                          "'Turkey' in the notes (allowed only inside a quoted reference title): %s" % sorted(set(
                              body[max(0, m.start() - 30):m.end() + 10].replace("\n", " ") for m in FI.TURKEY_RE.finditer(body)))[:3])
            M83.check_cvd(stem, block, R)
        for stem in notes:
            if stem not in dims:
                R.add(stem, "NOTE", "WARN", False, "orphan", "", "notes file without a figure file")
    for name, b in pdf_bytes.items():
        R.add(name, "SIZE", "INFO", True, "%s bytes" % FS.fmt_thousands(b), "report", "PDF size %.3f MB" % (b / 1e6), status="info")
    R.rows.sort(key=lambda r: (r["file"], M83.Results.ORDER.get(r["status"], 9), r["check"]))
    c = R.counts()
    summ = dict(c, fail_rows=["%s %s: %s" % (r["file"], r["check"], r["detail"]) for r in R.rows if r["status"] == "fail"],
                warn_rows=["%s %s: %s" % (r["file"], r["check"], r["detail"]) for r in R.rows if r["status"] == "warn"],
                pdf_bytes=pdf_bytes, ok=c["fail"] == 0, n_rows=len(R.rows))
    path = None
    if write:
        if not out:
            first = paths if isinstance(paths, str) else list(paths)[0]
            folder = os.path.basename(os.path.normpath(first)) if os.path.isdir(first) else "files"
            out = os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v1.csv" % folder)
        path = C.fresh(out)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=["file", "check", "status", "value", "limit", "detail"]); w.writeheader()
            for r in R.rows:
                w.writerow(r)
    log("IJC checks: %d rows, %d fail, %d warn, %d pass, %d info%s" % (len(R.rows), c["fail"], c["warn"], c["pass"], c["info"], ("; report %s" % path) if path else ""))
    return R, path, summ


# ------------------------------------------------------------------------------------------------ self-test
def selftest(scratch):
    import numpy as np
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = C.fresh(os.path.join(scratch, "ijc_fig_checks_selftest")).replace("\\", "/")
    for bad_root in (C.FIGURES, C.TABLES):
        assert not os.path.normcase(os.path.abspath(d)).startswith(os.path.normcase(os.path.abspath(bad_root))), d
    os.makedirs(d)
    log("selftest folder %s" % d)
    FI.apply_paper_style()
    rng = np.random.default_rng(20260924)
    years = np.arange(1981, 2024)

    def two_panel(width="full", height=6.5, extra=None, ylabel="Discharge (m³/s)"):
        fig = FI.new_figure(width, height) if extra != "raw_width" else plt.figure(figsize=(16.0 / 2.54, height / 2.54), dpi=FI.DPI)
        W = fig.get_size_inches()[0] * 2.54
        a = FI.add_axes_cm(fig, 1.35, 1.05, 0.46 * W - 1.6, height - 1.45)
        b = FI.add_axes_cm(fig, 0.53 * W, 1.05, 0.34 * W, height - 1.45)
        cax = FI.add_axes_cm(fig, 0.53 * W + 0.34 * W + 0.3, 1.05, 0.28, height - 1.45)
        for i, (sea, col) in enumerate(FI.SEA_COLOURS.items()):
            a.plot(years, 100 + 30 * i + 10 * rng.standard_normal(years.size), color=col, lw=FI.LW_LINE, label=sea)
        a.set_xlim(1980, 2024); a.set_ylim(60, 260)
        a.set_xlabel("Water year"); a.set_ylabel(ylabel)
        a.legend(loc="upper left", ncol=2, bbox_to_anchor=(0.12, 0.995), borderaxespad=0.2)
        FI.panel_letter(a, "(a)"); FI.box_panel(a)
        x = np.linspace(0, 1, 60); X, Y = np.meshgrid(x, x)
        m = b.pcolormesh(X, Y, np.sin(6 * X) * np.cos(4 * Y), cmap=FI.cmap("batlow"), shading="auto", zorder=1.0)
        FI.rasterise_dense(b)
        b.set_xlabel("Upland area (km²)"); b.set_ylabel("Share (%)")
        FI.panel_letter(b, "(b)"); FI.box_panel(b)
        cb = fig.colorbar(m, cax=cax); cb.set_label("Index (1)")
        if extra == "small6":
            b.text(0.5, 0.08, "Label at 6 pt", fontsize=6.0, ha="center", transform=b.transAxes)
        elif extra == "dash":
            b.text(0.5, 0.08, "1981" + chr(0x2013) + "2023", ha="center", transform=b.transAxes)
        elif extra == "txt":
            b.text(0.5, 0.08, "1981" + "-" * 2 + "2023 Turkey color", ha="center", transform=b.transAxes)   # double hyphen built, not typed
        elif extra == "family":
            b.text(0.5, 0.08, "s" + chr(0x207B) + chr(0x00B9), ha="center", transform=b.transAxes)
        FI.outer_frame(fig)
        return fig

    def raw_save(fig, stem, dpi=FI.DPI):
        fig.savefig(os.path.join(d, stem + ".png"), dpi=dpi)
        fig.savefig(os.path.join(d, stem + ".pdf"), dpi=FI.DPI)
        plt.close(fig)

    results = {}
    # 1. good two-panel figure at 17.0 cm through the full IJC path: save_figure (export and file checks) and write_notes
    fig = two_panel()
    rec = FI.save_figure(fig, "ijc_good", figures_dir=d, log=log)
    plt.close(fig)
    FI.write_notes(rec, drawn=["(a) four synthetic lines in the sea colours; (b) synthetic field in batlow, rasterised"],
                   colours=dict(FI.SEA_COLOURS), colormaps=["batlow"], script="88_p2_ijc_fig_checks.py --selftest",
                   extra=dict(purpose="self-test of the IJC style layer, synthetic numbers"))
    results["save_good"] = (rec["width_cm"], rec["height_cm"], rec["ijc_checks"]["fail"], rec["pdf_bytes"])
    log("good figure: %.2f x %.2f cm, PDF %s bytes, fonts %s, IJC checks %d fail, %d warn" % (
        rec["width_cm"], rec["height_cm"], FS.fmt_thousands(rec["pdf_bytes"]), rec["font_families"], rec["ijc_checks"]["fail"], rec["ijc_checks"]["warn"]))
    # 2. the same figure with mathtext exponents (unit_label): scripts at 0.7 of 8.5 pt give WARN, not FAIL
    fig = two_panel(ylabel="Discharge (%s)" % FI.unit_label("m3 s-1"))
    rec_s = FI.save_figure(fig, "ijc_scripts", figures_dir=d, log=log)
    plt.close(fig)
    FI.write_notes(rec_s, drawn=["as ijc_good with the y label unit written by unit_label('m3 s-1')"], colours=dict(FI.SEA_COLOURS),
                   colormaps=["batlow"], script="88_p2_ijc_fig_checks.py --selftest")
    # 3. a 6 pt text: save_figure must refuse it; written directly, the file check must fail it
    fig = two_panel(extra="small6")
    try:
        FI.save_figure(fig, "ijc_bad6pt_refused", figures_dir=d, log=log)
        results["refuse_6pt"] = False
    except ValueError as e:
        results["refuse_6pt"] = True
        log("save_figure refused the 6 pt figure: %s" % str(e)[:160])
    raw_save(fig, "ijc_bad6pt_v1")
    # 4. other failures written directly: width 16.0 cm, height 23.0 cm, en dash, '--' and 'Turkey', a second font family, 150 dpi PNG
    try:
        FI.new_figure(16.0, 6.5); results["refuse_width"] = False
    except ValueError:
        results["refuse_width"] = True
    try:
        FI.new_figure("full", 23.0); results["refuse_height"] = False
    except ValueError:
        results["refuse_height"] = True
    raw_save(two_panel(extra="raw_width"), "ijc_badwidth_v1")
    fig = plt.figure(figsize=(17.0 / 2.54, 23.0 / 2.54), dpi=FI.DPI); ax = fig.add_axes([0.15, 0.1, 0.8, 0.85]); ax.plot([0, 1], [0, 1]); ax.set_xlabel("Water year")
    raw_save(fig, "ijc_badheight_v1")
    raw_save(two_panel(extra="dash"), "ijc_baddash_v1")
    raw_save(two_panel(extra="txt"), "ijc_badtxt_v1")
    raw_save(two_panel(extra="family"), "ijc_badfamily_v1")
    raw_save(two_panel(), "ijc_baddpi_v1", dpi=150)
    live = FI.check_live(two_panel(extra="dash")); plt.close("all")
    results["live_dash"] = (not live["ok"]) and any("U+2013" in p for p in live["problems"])
    R, out, summ = check_files([d], out=os.path.join(d, "report.csv"), write=True, log=log)
    E = [  # (file, check, expected worst status)
        ("ijc_good_v1.png", "DPI", "pass"), ("ijc_good_v1.png", "WID", "pass"), ("ijc_good_v1.png", "HGT", "pass"),
        ("ijc_good_v1.pdf", "WID", "pass"), ("ijc_good_v1.pdf", "HGT", "pass"), ("ijc_good_v1.pdf", "DPI", "pass"),
        ("ijc_good_v1.pdf", "FONT", "pass"), ("ijc_good_v1.pdf", "FSZ", "pass"), ("ijc_good_v1.pdf", "DASH", "pass"),
        ("ijc_good_v1.pdf", "TXT", "pass"), ("ijc_good_v1.pdf", "PAN", "pass"), ("ijc_good_v1.pdf", "SIZE", "pass"),
        ("ijc_good_v1", "PAIR", "pass"), ("ijc_good_v1_notes.md", "NOTE", "pass"), ("ijc_good_v1_notes.md", "JRN", "pass"),
        ("ijc_good_v1_notes.md", "DASH", "pass"), ("ijc_good_v1", "CVD", "pass"),
        ("ijc_scripts_v1.pdf", "FSZ", "warn"), ("ijc_scripts_v1.pdf", "FONT", "pass"),
        ("ijc_bad6pt_v1.pdf", "FSZ", "fail"), ("ijc_bad6pt_v1.pdf", "WID", "pass"),
        ("ijc_badwidth_v1.pdf", "WID", "fail"), ("ijc_badwidth_v1.png", "WID", "fail"),
        ("ijc_badheight_v1.pdf", "HGT", "fail"), ("ijc_badheight_v1.png", "HGT", "fail"),
        ("ijc_baddash_v1.pdf", "DASH", "fail"), ("ijc_badtxt_v1.pdf", "TXT", "fail"),
        ("ijc_badfamily_v1.pdf", "FONT", "fail"), ("ijc_baddpi_v1.png", "DPI", "fail"), ("ijc_baddpi_v1", "PAIR", "pass"),
        ("ijc_bad6pt_v1", "NOTE", "warn")]
    n_ok, missed = 0, []
    for file, check, exp in E:
        rows = [r for r in R.rows if r["file"] == file and r["check"] == check]
        got = sorted(set(r["status"] for r in rows), key=lambda s: M83.Results.ORDER.get(s, 9))
        hit = bool(rows) and got[0] == exp
        n_ok += int(hit)
        if not hit:
            missed.append("%s %s expected %s got %s" % (file, check, exp, got or "no row"))
    good_fail = [r for r in R.rows if r["file"].startswith("ijc_good") and r["status"] == "fail"]
    flags = dict(refuse_6pt=results["refuse_6pt"], refuse_width=results["refuse_width"], refuse_height=results["refuse_height"],
                 live_dash=results["live_dash"], good_no_fail=not good_fail, save_good_no_fail=results["save_good"][2] == 0)
    log("selftest: %d of %d file expectations met; flags %s; good figure %.2f x %.2f cm, PDF %s bytes; report %s" % (
        n_ok, len(E), flags, results["save_good"][0], results["save_good"][1], FS.fmt_thousands(results["save_good"][3]), out))
    for m in missed:
        log("  missed: %s" % m)
    for r in good_fail:
        log("  good figure row failed: %s" % r)
    return n_ok == len(E) and all(flags.values())


def main(argv=None):
    ap = argparse.ArgumentParser(description="this study figure checks for the paper")
    ap.add_argument("--figures", nargs="*", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--scratch", default=C.SCRATCH)
    a = ap.parse_args(argv)
    log("=== 88_p2_ijc_fig_checks %s" % " ".join(sys.argv[1:]))
    if a.selftest:
        ok = selftest(a.scratch)
        log("=== selftest %s" % ("passed" if ok else "FAILED"))
        return 0 if ok else 1
    figures = a.figures or [FI.FIGURES_IJC]
    try:
        R, out, summ = check_files(figures, out=a.out, write=True, log=log)
    except FileNotFoundError as e:
        log("input error: %s" % e)
        return 2
    for r in R.rows:
        if r["status"] in ("fail", "warn"):
            log("%-5s %-5s %-34s %s" % (r["status"].upper(), r["check"], r["file"], r["detail"]))
    for name, b in sorted(summ["pdf_bytes"].items()):
        log("PDF %s: %s bytes (%.3f MB)" % (name, FS.fmt_thousands(b), b / 1e6))
    log("=== %d rows: %d fail, %d warn, %d pass, %d info; report %s" % (len(R.rows), summ["fail"], summ["warn"], summ["pass"], summ["info"], out))
    return 1 if summ["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
