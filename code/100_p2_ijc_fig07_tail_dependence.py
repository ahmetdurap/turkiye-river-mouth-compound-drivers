"""100_p2_ijc_fig07_tail_dependence.py  Figure 7 (provisional number) of this study for the paper (IJC,
journal layout): tail dependence of river discharge and coastal water level by sea, chi(u) and chi-bar(u) against u, raw and
seasonally adjusted, with bootstrap bands (primary configuration S00).

Version
  v1 (25 September 2026). First version, batch 2 of the IJC figures (P2 figures prepared while the real P2 run is in progress).

Purpose
  Draw the tail dependence panels of the figure plan (figures/IJC/README_IJC_figures_v4.md, section 3, slot 7; spec section 6,
  Figure 6 of the earlier layout list) at the full IJC width of 17.0 cm (provisional) and about 11 cm high: one column per sea (Black Sea,
  Sea of Marmara, Aegean Sea, Mediterranean Sea; table labels Black Sea, Marmara, Aegean, Mediterranean mapped to the house names and
  colours) and one row per measure (row 1 chi(u), row 2 chi-bar(u)), eight boxed panels (a) to (h). Every panel shows the thresholds
  u = 0.90, 0.95 and 0.98 of spec 4.2 item 5 on a linear u axis, raw (left of each u) and seasonally adjusted (right of each u):
    - marker and line: the median over the sea's mouths of the mouth estimates (chi_<u>_<raw|adj>, chibar_<u>_<raw|adj>), unweighted,
      which is the form driver 79 uses for the sea table columns chi_095_raw_median, chi_095_adj_median and chibar_095_adj_median
      (sea_rows: nanmedian over the mouths of the scope); asserted equal to those three columns at u = 0.95;
    - whisker: from the median over the sea's mouths of the mouth lower bounds (_lo) to the median of the upper bounds (_hi) of the
      mouth-level 90 % water-year bootstrap percentile intervals (spec 4.2, Bands). This is a summary of the mouth intervals, NOT a
      bootstrap interval of the sea median: the P2 tables hold no sea-level bootstrap of chi or chi-bar (gap recorded in
      review/p2_p3_table_schema_map_v1.md and in the notes);
    - small grey dots: the single mouth estimates.
  Reference lines: chi = 0 and chi-bar = 0 (dotted); chi-bar = 1 only when it lies inside the axis range.

Definitions (spec 4.2 item 5, as coded in p2lib/events.py chi_chibar)
  On 3-day block maxima aligned at the centroid lag l_c of the mouth, U and V are mid-ranks / (n + 1) over the valid block pairs,
  C_n(u, u) = mean(U <= u and V <= u), chi(u) = 2 - log C_n(u, u) / log u and chi-bar(u) = 2 log(1 - u) / log(1 - 2u + C_n(u, u)) - 1
  (Coles et al. 1999). Raw: on Q and H; seasonally adjusted: on the day-of-year PIT a(t) of spec 4.1. Bands: 90 % percentile
  intervals of the water-year bootstrap; under plan K1 (lever p2_secondary_b199, G1-5) chi and chi-bar are computed only in the
  replicates at full depth, the first B_secondary of the B_boot replicates, and driver 79 takes the percentiles over those
  (nanpercentile). Sea labels: r2 rule; mouths of set A; mouths with a non-empty dropped_reason are left out.

Modes and inputs (read only)
  Real mode (default; used later by the orchestrator, not during the preparation of this batch):
    --root tables (default)  <root>/p2_dependence_mouth_v1.csv and <root>/p2_dependence_sea_v1.csv with their _meta.json (driver 79
                             code/79_p2_run_dependence.py, schema p2lib/runner.py TABLE_SCHEMAS). Where the driver wrote a later
                             copy (_r2, _r3 ... through p2_config.fresh) the highest copy with a meta is taken, and the mouth and sea
                             tables must come from the same run (same arguments, master seed and series path in the metas).
    The script refuses to run, writes nothing and exits with code 3 when any of the four files is missing, and refuses tables whose
    meta says synthetic_input true.
  Synthetic mode (--synthetic): the same two tables of the synthetic bench bench/bench_20260911_20260914_170347/p2 (driver 79 v4 of
  14 September 2026, the current schema; 15 mouths in S00: Black Sea 5, Marmara 1, Aegean 3, Mediterranean 6). The meta must say
  synthetic_input true. Every panel carries the diagonal watermark "SYNTHETIC TEST DATA: LAYOUT PREVIEW".

Outputs (never overwritten; k is the first free version of the figure stem)
  Real mode:      figures/IJC/fig07_tail_dependence_ijc_v<k>.png, .pdf, _notes.md
                  tables/IJC/figvalues/p2_fig07_tail_dependence_ijc_values_v<k>.csv and _meta.json
                  review/p2_ijc_fig_checks_fig07_tail_dependence_ijc_v<k>.csv (script 88 on the PNG, PDF and notes)
                  logs/100_p2_ijc_fig07_tail_dependence.log
  Synthetic mode: ONLY figures/IJC/_synthetic_previews/: fig07_tail_dependence_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md,
                  p2_fig07_tail_dependence_ijc_SYNTHETIC_values_v<k>.csv and _meta.json,
                  p2_ijc_fig_checks_fig07_tail_dependence_ijc_SYNTHETIC_v<k>.csv, 100_p2_ijc_fig07_tail_dependence_SYNTHETIC.log;
                  nothing is written to figures/IJC/ proper, tables/IJC/ or logs/ (asserted for every output path).
  --scratch (synthetic only): the synthetic outputs go to <session scratch>/ijc_fig07_dev instead (development runs).

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  Layout revision; Author decision on the page budget (12 figures, 1.5 spacing);
  2.3 (set A), 2.4 (r2 sea labels); 4.1 (seasonal adjustment by day-of-year PIT, thresholds); 4.2 item 5 (chi, chi-bar, raw and
  adjusted, u in 0.90, 0.95, 0.98) and Bands (90 % water-year bootstrap percentile intervals); 4.8 (S00 primary: MERRA-2, W1, water
  years, P1 station, S for dependence); 4.9 (plan K1, secondary statistics at B = 199); 6 (Figure 6 of the earlier layout list, Table 3).

Where the spec and the code disagree (the figure follows the code; reported in the notes)
  1. Spec 6 asks for chi(u) and chi-bar(u) by sea with bootstrap bands; the code writes bootstrap bands only per mouth and sea
     medians only at u = 0.95 (no sea band). The whisker is the median of the mouth bounds, named as such.
  2. Spec 4.3 pools the sea summaries of E and tau with block weights w_i = 1 / (mouths in the block of i); the code summarises chi
     and chi-bar by sea with the unweighted median over the mouths (sea_rows). The figure uses the unweighted median.
  3. The sea table has no raw chi-bar median (Table 3 lists chi-bar); the figure computes it from the mouth rows by the same rule.

Usage
  cd Paper2_RiverMouths
  set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1
  python -B code/100_p2_ijc_fig07_tail_dependence.py --synthetic
  python -B code/100_p2_ijc_fig07_tail_dependence.py [--root tables]
  Needs numpy, pandas, matplotlib 3.11, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle, p2_figstyle_ijc,
  p2_map_helpers and 88_p2_ijc_fig_checks.py.

Rules applied
  Hard rules of the IJC batch 2: no driver 79 to 82 is run; no file of cache/, no logs/realrun_* and no real P2 or P3 table is opened
  during the preparation (the real mode only checks that the files exist before it refuses); outputs get new names; the style
  modules and scripts 83 to 88 are imported, not edited. The batch 1 input guard of p2_figstyle_ijc (no file name with
  'dependence') is replaced for the duration of write_values and write_notes by a batch 2 guard that admits exactly the two input
  tables and their metas and this figure's values table, and still refuses cache/p2_p2_*, cache/p2_p3_* and realrun_* files.
  Captions are the author's text: the notes file holds facts only. Text: no en or em dashes, no double hyphen, British spelling,
  'Türkiye', italic statistical symbols (chi, u), fonts at least 7 pt.
"""
import os
import re
import sys
import json
import time
import argparse
import tempfile
import contextlib

sys.dont_write_bytecode = True
_here = os.path.dirname(os.path.abspath(__file__))
if _here not in sys.path:
    sys.path.insert(0, _here)

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

SCRIPT = "code/100_p2_ijc_fig07_tail_dependence.py"
VERSION = "v1 (25 September 2026)"
WS = os.path.dirname(_here).replace("\\", "/")
NAME_REAL = "fig07_tail_dependence_ijc"
NAME_SYN = "fig07_tail_dependence_ijc_SYNTHETIC"
BENCH_NAME = "bench_20260911_20260914_170347"
BENCH_P2 = WS + "/bench/" + BENCH_NAME + "/p2"
REAL_ROOT = WS + "/tables"
PREVIEW_DIR = WS + "/figures/IJC/_synthetic_previews"
LOG_REAL = "100_p2_ijc_fig07_tail_dependence"
LOG_SYN = "100_p2_ijc_fig07_tail_dependence_SYNTHETIC.log"
STEMS = ("p2_dependence_mouth_v1", "p2_dependence_sea_v1")
CONFIG = "S00"
PRIMARY_PREFIX = dict(member="merra2", window="W1", mouth_set="set_a", resampling_unit="water", station="p1", level_var="S")
US = (("090", 0.90), ("095", 0.95), ("098", 0.98))
MEASURES = ("chi", "chibar")
KINDS = ("raw", "adj")
KIND_WORD = {"raw": "raw", "adj": "seasonally adjusted"}
SEA_TABLE_CHECK = (("chi", "raw", "chi_095_raw_median"), ("chi", "adj", "chi_095_adj_median"), ("chibar", "adj", "chibar_095_adj_median"))
WM_TEXT = "SYNTHETIC TEST DATA:\nLAYOUT PREVIEW"
EXIT_REFUSED = 3
BACKSLASH = chr(92)


# ------------------------------------------------------------------------------------------------ inputs (existence only before refusal)
def _candidates(root, stem):
    """(rank, csv path) of <stem>.csv (rank 1) and <stem>_r<k>.csv (rank k) under root, by existence only (no file is opened)."""
    out = []
    p = os.path.join(root, stem + ".csv")
    if os.path.isfile(p):
        out.append((1, p))
    if os.path.isdir(root):
        for f in os.listdir(root):
            m = re.fullmatch(re.escape(stem) + r"_r(\d+)\.csv", f)
            if m:
                out.append((int(m.group(1)), os.path.join(root, f)))
    return sorted(out)


def resolve_inputs(root):
    """For each table stem the highest copy whose _meta.json exists; returns (found, missing). Existence checks only."""
    found, missing = {}, []
    for stem in STEMS:
        c = [(k, p) for k, p in _candidates(root, stem) if os.path.isfile(p[:-4] + "_meta.json")]
        if not c:
            missing.append("%s/%s.csv with %s_meta.json" % (root.replace("\\", "/"), stem, stem))
            continue
        k, p = c[-1]
        found[stem] = dict(csv=p.replace("\\", "/"), meta=(p[:-4] + "_meta.json").replace("\\", "/"), rank=k, n_copies=len(c))
    return found, missing


# ------------------------------------------------------------------------------------------------ output guard
def _norm(p):
    return os.path.normcase(os.path.abspath(p))


def assert_out(path, out_dir, synthetic):
    """Every output lies directly in out_dir; in synthetic mode its name holds SYNTHETIC and it lies neither in figures/IJC proper,
    nor under tables/IJC, nor under logs/."""
    p, d = _norm(path), _norm(out_dir)
    if os.path.dirname(p) != d:
        raise AssertionError("output %s is not in the output folder %s" % (path, out_dir))
    if synthetic:
        if "SYNTHETIC" not in os.path.basename(path):
            raise AssertionError("synthetic output without SYNTHETIC in its name: %s" % path)
        if os.path.dirname(p) == _norm(WS + "/figures/IJC"):
            raise AssertionError("synthetic output in figures/IJC proper: %s" % path)
        for bad in (WS + "/tables", WS + "/logs", WS + "/review", WS + "/cache"):
            if p.startswith(_norm(bad) + os.sep):
                raise AssertionError("synthetic output under %s: %s" % (bad, path))
    return path


def parse(argv):
    ap = argparse.ArgumentParser(description="IJC figure 7 (tail dependence by sea) of this study")
    ap.add_argument("--root", default=None, help="folder of the P2 tables (default tables/; with --synthetic the bench folder %s)" % BENCH_P2)
    ap.add_argument("--synthetic", action="store_true", help="read the synthetic bench tables and write only to figures/IJC/_synthetic_previews")
    ap.add_argument("--scratch", action="store_true", help="synthetic development run: outputs to <session scratch>/ijc_fig07_dev")
    ap.add_argument("--no-checker", action="store_true", help="skip the script 88 run on the delivered files")
    return ap.parse_args(argv)


# ------------------------------------------------------------------------------------------------ main (refusal before any import or write)
def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    if a.scratch and not a.synthetic:
        print("REFUSED: --scratch is for synthetic development runs only; nothing written", file=sys.stderr)
        return EXIT_REFUSED
    root = (a.root or (BENCH_P2 if a.synthetic else REAL_ROOT)).replace("\\", "/")
    found, missing = resolve_inputs(root)
    if missing:
        print("REFUSED (%s mode): input tables missing: %s. The real P2 tables are written by driver 79 at the end of the real run; "
              "nothing was written." % ("synthetic" if a.synthetic else "real", "; ".join(missing)), file=sys.stderr)
        return EXIT_REFUSED
    metas = {}
    for stem, f in found.items():
        with open(f["meta"], encoding="utf-8") as fh:
            metas[stem] = json.load(fh)
    flags = {stem: bool(m.get("synthetic_input")) for stem, m in metas.items()}
    if a.synthetic and not all(flags.values()):
        print("REFUSED (synthetic mode): the tables under %s are not synthetic (meta synthetic_input %s); nothing written" % (root, flags), file=sys.stderr)
        return EXIT_REFUSED
    if not a.synthetic and any(flags.values()):
        print("REFUSED (real mode): the tables under %s are synthetic (meta synthetic_input %s); use --synthetic; nothing written" % (root, flags), file=sys.stderr)
        return EXIT_REFUSED
    mm, ms = metas[STEMS[0]], metas[STEMS[1]]
    same = {k: mm.get(k) == ms.get(k) for k in ("arguments", "master_seed")}
    same["series_path"] = (mm.get("gate") or {}).get("series_path") == (ms.get("gate") or {}).get("series_path")
    if not all(same.values()):
        print("REFUSED: the mouth and sea tables come from different runs (%s); nothing written" % same, file=sys.stderr)
        return EXIT_REFUSED
    if not a.synthetic and not (mm.get("gate") or {}).get("real"):
        print("REFUSED (real mode): the mouth table meta does not record a real-data gate; nothing written", file=sys.stderr)
        return EXIT_REFUSED
    return run(a, root, found, metas)


# ================================================================================================ everything below runs after the checks
def run(a, root, found, metas):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import p2_config as C
    import p2_figstyle_ijc as FI
    import p2_map_helpers as MH
    G = dict(np=np, pd=pd, plt=plt, C=C, FI=FI, MH=MH, matplotlib=matplotlib)

    synthetic = bool(a.synthetic)
    if synthetic:
        out_fig = (C.SCRATCH + "/ijc_fig07_dev") if a.scratch else PREVIEW_DIR
        out_val = out_fig
        name = NAME_SYN
        logpath = out_fig + "/" + LOG_SYN
    else:
        out_fig, out_val = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        name = NAME_REAL
        logpath = C.LOGS + "/" + LOG_REAL + ".log"
    out_fig, out_val = out_fig.replace("\\", "/"), out_val.replace("\\", "/")
    if synthetic and not a.scratch:
        assert _norm(out_fig) == _norm(PREVIEW_DIR)
    assert_out(logpath, os.path.dirname(logpath), synthetic)
    os.makedirs(out_fig, exist_ok=True)
    os.makedirs(out_val, exist_ok=True)
    log = C.logger(logpath)
    log("=== %s %s start: mode %s, root %s, figures %s, values %s" % (SCRIPT, VERSION, "SYNTHETIC" if synthetic else "real", root, out_fig, out_val))
    for stem, f in found.items():
        log("input %s: %s (copy rank %d of %d), meta %s, created %s, driver %s" % (
            stem, f["csv"], f["rank"], f["n_copies"], f["meta"], metas[stem].get("created"), metas[stem].get("version")))

    D = load_tables(G, found, metas, synthetic, log)
    fig, info = draw(G, D, synthetic, log)
    chk_letters = check_letters(G, fig, info, log)
    chk_texts = check_texts(G, fig, info, log)
    chk_wm = check_watermarks(G, fig, info, synthetic, log)
    chk_data = check_data_inside(G, fig, info, log)
    if not (chk_letters["ok"] and chk_texts["ok"] and chk_wm["ok"] and chk_data["ok"]):
        raise AssertionError("layout checks failed: letters %s; texts %s; watermarks %s; data %s" % (chk_letters, chk_texts, chk_wm, chk_data))
    live = FI.check_live(fig)
    log("live check: %s" % {k: v for k, v in live.items() if k != "problems"})
    if not live["ok"]:
        raise AssertionError("live check: %s" % live["problems"])

    k = FI.next_version(name, out_fig)
    inputs = {"mouth": found[STEMS[0]]["csv"], "mouth_meta": found[STEMS[0]]["meta"], "sea": found[STEMS[1]]["csv"], "sea_meta": found[STEMS[1]]["meta"]}
    allowed = list(inputs.values())
    scope = ("figure 7 (provisional) of the IJC batch 2: tail dependence chi(u) and chi-bar(u) by sea, raw and seasonally adjusted, "
             "u = 0.90, 0.95, 0.98, primary configuration S00 (MERRA-2, W1, water years, set A, P1 station, S); %s" % (
                 "SYNTHETIC TABLES (%s, %s): layout preview only, no real P2 result" % (
                     D["root"].replace(WS + "/", ""), metas[STEMS[0]].get("version")) if synthetic else "real P2 tables of driver 79"))
    gate_txt = ("synthetic bench tables (layout preview; meta synthetic_input true); no real P2 or P3 result is read" if synthetic else
                "real P2 result of driver 79 (meta synthetic_input false, gate real true); author G2 decision in the meta: %s" % (
                    metas[STEMS[0]].get("g2_decision"),))
    vtab = values_rows(G, D, info)
    val_csv_name = "p2_%s_values_v%d.csv" % (name, k)
    assert_out(os.path.join(out_val, val_csv_name), out_val, synthetic)
    with batch2_input_guard(FI, allowed):
        vals = FI.write_values(vtab, name, k, SCRIPT, scope, VALUE_DEFS, inputs, tables_dir=out_val, float_format="%.10g",
                               extra=dict(gate=gate_txt, script_version=VERSION, mode="SYNTHETIC" if synthetic else "real",
                                          synthetic_input=synthetic, watermark=(WM_TEXT.replace("\n", " ") if synthetic else "none"),
                                          band_rule=D["band_rule"], sea_summary_rule=SEA_RULE, sea_table_check=D["sea_check_text"],
                                          dropped_mouths=D["dropped_text"], spec_code_disagreements=DISAGREEMENTS,
                                          input_meta={s: dict(created=metas[s].get("created"), version=metas[s].get("version"),
                                                              synthetic_input=metas[s].get("synthetic_input"),
                                                              g2_decision=metas[s].get("g2_decision")) for s in STEMS}))
    for key in ("csv", "meta"):
        assert_out(vals[key], out_val, synthetic)
    log("values %s (%d rows, SHA-256 %s)" % (vals["csv"], vals["n_rows"], vals["sha256"][:16]))
    allowed += [vals["csv"], vals["meta"]]

    rec = FI.save_figure(fig, name, figures_dir=out_fig, log=log,
                         metadata=dict(Author="Anonymous", Title=("%s SYNTHETIC LAYOUT PREVIEW" % name) if synthetic else name,
                                       Creator="matplotlib %s, %s" % (matplotlib.__version__, SCRIPT)))
    plt.close(fig)
    for key in ("png", "pdf", "notes"):
        rec[key] = rec[key].replace("\\", "/")
        assert_out(rec[key], out_fig, synthetic)
    if rec["version"] != k:
        raise AssertionError("figure version %d differs from the values version %d" % (rec["version"], k))

    drawn = drawn_lines(G, D, info, chk_letters, chk_texts, chk_wm, synthetic)
    counts = dict(D["counts"])
    extra = dict(script_version=VERSION, mode=("SYNTHETIC layout preview from %s (%s); every panel carries the watermark '%s'; no real "
                                               "P2 result" % (D["root"].replace(WS + "/", ""), metas[STEMS[0]].get("version"), WM_TEXT.replace("\n", " ")))
                 if synthetic else "real P2 tables of driver 79", gate=gate_txt, band_rule=D["band_rule"], sea_summary_rule=SEA_RULE,
                 sea_table_check=D["sea_check_text"], dropped_mouths=D["dropped_text"], y_axes=info["ylim_text"],
                 spec_code_disagreements="; ".join("(%d) %s" % (i + 1, s) for i, s in enumerate(DISAGREEMENTS)),
                 neutrals_used="mouth dots %s, whiskers %s, key glyphs %s, grid %s, reference lines %s%s" % (
                     DOT_COL, WHISK_COL, KEY_COL, FI.NEUTRALS["grid"], REF_COL, (", watermark %s at alpha %.2f" % (WM_COL, WM_ALPHA)) if synthetic else ""))
    with batch2_input_guard(FI, allowed):
        notes = finish_notes(G, rec, dict(drawn=drawn, data_files=allowed[:4], counts=counts, colours={FI.sea_display(s): FI.sea_colour(s) for s in FI.SEA_ORDER},
                                          colormaps=[], script=SCRIPT, extra=extra, values=vals), synthetic, out_fig, log)
    log("notes %s" % notes)

    if not a.no_checker:
        if synthetic:
            rep = C.fresh(os.path.join(out_fig, "p2_ijc_fig_checks_%s_v%d.csv" % (name, rec["version"]))).replace("\\", "/")
        else:
            rep = C.fresh(os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (name, rec["version"]))).replace("\\", "/")
        if synthetic:
            assert_out(rep, out_fig, synthetic)
        R, path, summ = FI.check_files([rec["png"], rec["pdf"], notes], out=rep, write=True, log=log)
        for r in R.rows:
            if r["status"] in ("fail", "warn"):
                log("checker %s %s %s: %s" % (r["status"].upper(), r["check"], r["file"], r["detail"]))
        log("checker on the delivered PNG, PDF and notes: %d fail, %d warn, %d pass, %d info; report %s" % (
            summ["fail"], summ["warn"], summ["pass"], summ["info"], path))
        if summ["fail"]:
            raise AssertionError("script 88 failed on the delivered files: %s" % summ["fail_rows"][:6])
    log("=== done: %s, %s, %s" % (rec["png"], rec["pdf"], notes))
    return 0


# ------------------------------------------------------------------------------------------------ batch 2 input guard
@contextlib.contextmanager
def batch2_input_guard(FI, allowed):
    """Replace p2_figstyle_ijc.assert_allowed_inputs while write_values and write_notes run: the paths in allowed (the two P2 tables of
    this figure, their metas and this figure's values table) pass; cache/p2_p2_*, cache/p2_p3_* and realrun_* are refused; any other
    path goes through the batch 1 guard unchanged. The original function is restored afterwards."""
    ok = {_norm(p) for p in allowed}
    orig = FI.assert_allowed_inputs

    def guard(paths):
        out = []
        for p in ([paths] if isinstance(paths, str) else list(paths)):
            b = os.path.basename(str(p)).lower()
            if b.startswith(("p2_p2_", "p2_p3_", "realrun_")):
                raise ValueError("input not allowed (cache of the P2 or P3 computation, or a log of the running computation): %s" % p)
            if _norm(str(p)) not in ok:
                orig([p])
            out.append(str(p))
        return out

    FI.assert_allowed_inputs = guard
    try:
        yield
    finally:
        FI.assert_allowed_inputs = orig


# ------------------------------------------------------------------------------------------------ data
SEA_RULE = ("sea summary = unweighted median over the sea's set A mouths of the S00 mouth estimates (finite values only), the rule of "
            "driver 79 sea_rows for chi_095_raw_median, chi_095_adj_median and chibar_095_adj_median; whisker = median over the same "
            "mouths of the mouth lower bounds to the median of the upper bounds of the mouth 90 % water-year bootstrap intervals, a "
            "summary of the mouth intervals and not a bootstrap interval of the sea median (no sea-level bootstrap of chi or chi-bar "
            "exists in the P2 tables)")
DISAGREEMENTS = [
    "spec 6 (Figure 6 of the earlier layout list, IJC Figure 7) asks for chi(u) and chi-bar(u) by sea with bootstrap bands; driver 79 writes "
    "bootstrap bands per mouth only (chi_<u>_<raw|adj>_lo/_hi, chibar_...) and sea medians only at u = 0.95 with no band, so the "
    "whisker drawn is the median of the mouth bounds, not a sea-level band",
    "spec 4.3 pools sea summaries of E and tau with block weights w_i = 1 / (mouths in the block of i); driver 79 summarises chi and "
    "chi-bar by sea with the unweighted median over the mouths; the figure follows the code",
    "spec 6 Table 3 lists chi-bar by sea, but the sea table has no raw chi-bar median (only chibar_095_adj_median); the raw chi-bar "
    "medians drawn are computed from the mouth rows by the same rule",
]


def load_tables(G, found, metas, synthetic, log):
    np, pd, FI = G["np"], G["pd"], G["FI"]
    mouth = pd.read_csv(found[STEMS[0]]["csv"], low_memory=False)
    sea = pd.read_csv(found[STEMS[1]]["csv"], low_memory=False)
    stat_cols = ["%s_%s_%s%s" % (m, u, kd, sfx) for m in MEASURES for u, _ in US for kd in KINDS for sfx in ("", "_lo", "_hi")]
    need_m = ["config_id", "member", "window", "mouth_set", "resampling_unit", "station", "level_var", "hyriv", "river_basin_name", "sea",
              "block", "screened", "rerun", "dropped_reason", "B_boot"] + stat_cols
    need_s = ["config_id", "scope", "n_mouths", "n_blocks"] + [c for _, _, c in SEA_TABLE_CHECK]
    miss = [c for c in need_m if c not in mouth.columns] + [c for c in need_s if c not in sea.columns]
    if miss:
        raise KeyError("columns missing from the P2 tables (schema of runner.TABLE_SCHEMAS changed?): %s" % miss)
    s0 = mouth[mouth["config_id"].astype(str) == CONFIG].copy()
    if s0.empty:
        raise ValueError("no %s rows in %s" % (CONFIG, found[STEMS[0]]["csv"]))
    dr = s0["dropped_reason"].fillna("").astype(str).str.strip()
    dropped = s0[dr != ""]
    kept = s0[dr == ""].copy()
    for c, v in PRIMARY_PREFIX.items():
        bad = kept[kept[c].astype(str) != v]
        if len(bad):
            raise ValueError("%s rows with %s != %s: %d" % (CONFIG, c, v, len(bad)))
    if not (kept["screened"].astype(int).eq(0).all() and kept["rerun"].astype(int).eq(0).all()):
        raise ValueError("%s rows flagged screened or rerun" % CONFIG)
    if not kept["hyriv"].is_unique:
        raise ValueError("%s: duplicate mouths %s" % (CONFIG, kept.loc[kept["hyriv"].duplicated(), "hyriv"].tolist()[:6]))
    labels = sorted(set(kept["sea"].astype(str)))
    unknown = [s for s in labels if s not in FI.SEA_ORDER]
    if unknown:
        raise ValueError("sea labels not in the house list %s: %s" % (FI.SEA_ORDER, unknown))
    for s in FI.SEA_ORDER:
        if not (kept["sea"] == s).any():
            raise ValueError("no %s mouth of sea %s" % (CONFIG, s))
    B_boot = sorted(set(int(v) for v in kept["B_boot"]))
    mm = metas[STEMS[0]]
    B_sec = (mm.get("B_counts_applied") or {}).get("B_secondary")
    B_boot_meta = ((mm.get("B_used") or {}).get(CONFIG) or {}).get("BOOT")
    lever = (mm.get("levers_applied") or {}).get("p2_secondary_b199")
    B_band = min(B_boot[0], int(B_sec)) if (len(B_boot) == 1 and B_sec is not None) else None
    band_rule = ("mouth 90 %% water-year bootstrap percentile intervals (driver 79 mouth_stats: nanpercentile 5 and 95 over the "
                 "bootstrap replicates); chi and chi-bar exist only in the replicates at full depth, so the bands rest on the first "
                 "%s of the B_boot = %s replicates (meta B_counts_applied B_secondary %s, B_used %s BOOT %s, lever p2_secondary_b199: %s)" % (
                     B_band, ", ".join(str(b) for b in B_boot), B_sec, CONFIG, B_boot_meta, lever))
    log("%s: %d mouth rows kept, %d dropped; seas %s; B_boot %s; B_secondary %s; band replicates %s" % (
        CONFIG, len(kept), len(dropped), {s: int((kept["sea"] == s).sum()) for s in FI.SEA_ORDER}, B_boot, B_sec, B_band))

    stats = {}
    for s in FI.SEA_ORDER:
        sub = kept[kept["sea"] == s]
        for m in MEASURES:
            for ul, u in US:
                for kd in KINDS:
                    c = "%s_%s_%s" % (m, ul, kd)
                    v = sub[c].to_numpy(np.float64)
                    lo = sub[c + "_lo"].to_numpy(np.float64)
                    hi = sub[c + "_hi"].to_numpy(np.float64)
                    okv = np.isfinite(v)
                    okb = np.isfinite(lo) & np.isfinite(hi)
                    st = dict(col=c, u=u, ulab=ul, vals=v, lo=lo, hi=hi, hyriv=sub["hyriv"].to_numpy(), river=sub["river_basin_name"].astype(str).to_numpy(),
                              n=int(okv.sum()), n_band=int(okb.sum()), n_mouths=int(len(sub)), n_nonfinite=int((~okv).sum()),
                              median=float(np.median(v[okv])) if okv.any() else np.nan,
                              lo_med=float(np.median(lo[okb])) if okb.any() else np.nan,
                              hi_med=float(np.median(hi[okb])) if okb.any() else np.nan,
                              q25=float(np.percentile(v[okv], 25)) if okv.any() else np.nan,
                              q75=float(np.percentile(v[okv], 75)) if okv.any() else np.nan,
                              vmin=float(v[okv].min()) if okv.any() else np.nan, vmax=float(v[okv].max()) if okv.any() else np.nan,
                              n_med_outside=int(okv.any() and okb.any() and not (np.median(lo[okb]) - 1e-12 <= np.median(v[okv]) <= np.median(hi[okb]) + 1e-12)))
                    stats[(m, kd, ul, s)] = st
    # cross-check with the sea table at u = 0.95 (driver 79 sea_rows, same rule)
    s_tab = sea[sea["config_id"].astype(str) == CONFIG]
    checks, bad = [], []
    for s in FI.SEA_ORDER:
        row = s_tab[s_tab["scope"].astype(str) == s]
        if len(row) != 1:
            raise ValueError("sea table: %d %s rows of scope %s (expected 1)" % (len(row), CONFIG, s))
        row = row.iloc[0]
        n_m = int((kept["sea"] == s).sum())
        if int(row["n_mouths"]) != n_m:
            bad.append("%s n_mouths %s != %d" % (s, row["n_mouths"], n_m))
        for m, kd, col in SEA_TABLE_CHECK:
            mine = stats[(m, kd, "095", s)]["median"]
            theirs = float(row[col])
            diff = abs(mine - theirs) if (np.isfinite(mine) and np.isfinite(theirs)) else (0.0 if (np.isnan(mine) and np.isnan(theirs)) else np.inf)
            checks.append(dict(sea=s, column=col, measure=m, kind=kd, sea_table=theirs, recomputed=mine, abs_diff=diff, n_blocks=int(row["n_blocks"])))
            if diff > 1e-9 + 1e-9 * abs(theirs):
                bad.append("%s %s: table %.12g, recomputed %.12g" % (s, col, theirs, mine))
    if bad:
        raise AssertionError("sea table check failed: %s" % bad)
    max_diff = max(c["abs_diff"] for c in checks)
    sea_check_text = ("the recomputed medians at u = 0.95 equal the sea table columns %s for all four seas (%d comparisons, largest "
                      "absolute difference %.3g) and n_mouths matches" % (", ".join(c for _, _, c in SEA_TABLE_CHECK), len(checks), max_diff))
    log(sea_check_text)
    dropped_text = ("%d %s mouth rows with a non-empty dropped_reason left out%s" % (
        len(dropped), CONFIG, (": " + "; ".join("%s (%s, %s)" % (int(r.hyriv), r.sea, r.dropped_reason) for r in dropped.itertuples())) if len(dropped) else ""))
    counts = {"configuration": CONFIG, "mouths drawn": int(len(kept)), "mouths dropped (dropped_reason)": int(len(dropped)),
              "B_boot": ", ".join(str(b) for b in B_boot), "bootstrap replicates behind the bands": B_band}
    for s in FI.SEA_ORDER:
        counts["mouths, %s" % FI.sea_display(s)] = int((kept["sea"] == s).sum())
        counts["blocks, %s" % FI.sea_display(s)] = int(s_tab[s_tab["scope"] == s]["n_blocks"].iloc[0])
    nonfin = sum(st["n_nonfinite"] for st in stats.values())
    counts["non-finite mouth estimates left out"] = int(nonfin)
    return dict(root=os.path.dirname(found[STEMS[0]]["csv"]).replace(BACKSLASH, "/"), kept=kept, dropped=dropped, stats=stats, checks=checks, sea_check_text=sea_check_text, dropped_text=dropped_text,
                band_rule=band_rule, B_band=B_band, B_boot=B_boot, B_sec=B_sec, counts=counts, metas=metas)


# ------------------------------------------------------------------------------------------------ layout (cm, from the lower left corner)
FIG_W, FIG_H = "full", 11.0
X0 = 1.50                     # left edge of column 1 (room for the y tick labels and the y label)
PW, GAP = 3.62, 0.24          # panel width and gap between the columns: 1.50 + 4 x 3.62 + 3 x 0.24 = 16.70, right margin 0.30 cm
PH = 3.74                     # panel height
Y_ROW2 = 1.20                 # bottom row (chi-bar)
ROW_GAP = 0.30
Y_ROW1 = Y_ROW2 + PH + ROW_GAP
Y_COUNT = Y_ROW1 + PH + 0.24  # mouth count line of the column header (centre)
Y_TITLE = Y_COUNT + 0.40      # sea name line of the column header (centre)
Y_KEY = FIG_H - 0.70          # centre of the key block (two rows, two aligned columns)
Y_XLABEL = 0.50
X_LIM = (0.864, 0.992)
DX = 0.0035                   # raw at u - DX, adjusted at u + DX
DOT_DX = 0.0074               # mouth dots of raw at u - DOT_DX, of adjusted at u + DOT_DX
XTICKS = (0.90, 0.95, 0.98)
MED_MS, MED_MEW = 3.6, 0.55   # median markers (pt)
DOT_MS = 1.9                  # mouth dots (pt)
LINE_LW = {"raw": 0.9, "adj": 1.1}
LINE_LS = {"raw": (0, (3.0, 1.6)), "adj": "-"}
WHISK_LW = 0.9
DOT_COL = "#a6a6a6"
WHISK_COL = "#4d4d4d"
KEY_COL = "#7f7f7f"
REF_COL = "#555555"
WM_COL, WM_ALPHA, WM_Z = "#8c8c8c", 0.40, 6.0
LETTERS = (("(a)", "(b)", "(c)", "(d)"), ("(e)", "(f)", "(g)", "(h)"))
YLABEL = {"chi": "$\\mathit{\\chi}(\\mathit{u})$", "chibar": "$\\overline{\\mathit{\\chi}}(\\mathit{u})$"}
MEASURE_WORD = {"chi": "chi(u)", "chibar": "chi-bar(u)"}


def cm_to_fig(fig, x_cm, y_cm):
    W, H = fig.get_size_inches() * 2.54
    return x_cm / W, y_cm / H


def fig_rect_cm(fig, x0, y0, w, h, **kw):
    from matplotlib.patches import Rectangle
    W, H = fig.get_size_inches() * 2.54
    r = Rectangle((x0 / W, y0 / H), w / W, h / H, transform=fig.transFigure, **kw)
    fig.add_artist(r)
    return r


def wnum(v, fmt="%.3f"):
    """A number for the notes and logs: negative values written 'minus 0.083' (house practice of the README), never with a dash."""
    return ("minus " + fmt % abs(v)) if v < 0 else fmt % v


def minus(s):
    return s.replace("-", "\u2212")


def nice_limits(np, vals, include=(0.0,)):
    """Shared y limits of a row: data range (with the reference values in include) plus 8 % below and 10 % above, ticks at a step of
    0.1, 0.2 or 0.25 (at most 6 ticks)."""
    v = np.asarray([x for x in vals if np.isfinite(x)] + list(include), np.float64)
    lo, hi = float(v.min()), float(v.max())
    rng = max(hi - lo, 0.05)
    lo, hi = lo - 0.08 * rng, hi + 0.10 * rng
    for step in (0.1, 0.2, 0.25, 0.5):
        t0 = np.ceil(lo / step - 1e-9) * step
        ticks = np.round(np.arange(t0, hi + 1e-9, step), 6)
        if len(ticks) <= 6:
            break
    # no tick in the top TICK_TOP_FREE of the axis, where the boxed panel letter stands (the letter check refuses a tick mark or
    # tick label within the height of the letter box)
    ticks = [float(t) + 0.0 for t in ticks if t <= lo + (1.0 - TICK_TOP_FREE) * (hi - lo)]
    return (lo, hi), [0.0 if abs(t) < 1e-12 else t for t in ticks], step


TICK_TOP_FREE = 0.20


def tick_label(v, pos=None):
    """Tick text: 0, 0.2, 0.25 ... with the minus sign U+2212 (not a dash)."""
    if abs(v) < 1e-12:
        return "0"
    s = ("%.1f" % v) if abs(v * 10 - round(v * 10)) < 1e-6 else ("%.2f" % v)
    return minus(s)


def draw(G, D, synthetic, log):
    np, plt, FI, MH = G["np"], G["plt"], G["FI"], G["MH"]
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, FuncFormatter
    FI.apply_paper_style()
    fig = FI.new_figure(FIG_W, FIG_H)
    stats = D["stats"]
    info = dict(axes={}, letters={}, watermarks={}, headers=[], legends=[], ylim={}, yticks={})
    ylim_txt = []
    for i, m in enumerate(MEASURES):
        allv = []
        for s in FI.SEA_ORDER:
            for ul, _ in US:
                for kd in KINDS:
                    st = stats[(m, kd, ul, s)]
                    allv += [st["median"], st["lo_med"], st["hi_med"]] + list(st["vals"][np.isfinite(st["vals"])])
        (y0, y1), ticks, step = nice_limits(np, allv)
        info["ylim"][m], info["yticks"][m] = (y0, y1), ticks
        ylim_txt.append("%s row shared by the four seas: %s to %s, ticks %s" % (MEASURE_WORD[m], wnum(y0), wnum(y1), ", ".join(wnum(t, "%g") for t in ticks)))
    info["ylim_text"] = "; ".join(ylim_txt)
    fmt = FuncFormatter(tick_label)
    for i, m in enumerate(MEASURES):
        y_ax = Y_ROW1 if i == 0 else Y_ROW2
        for j, s in enumerate(FI.SEA_ORDER):
            x0 = X0 + j * (PW + GAP)
            ax = FI.add_axes_cm(fig, x0, y_ax, PW, PH)
            col = FI.sea_colour(s)
            y0, y1 = info["ylim"][m]
            for t in info["yticks"][m]:
                if y0 < t < y1:
                    gl = ax.axhline(t, color=FI.NEUTRALS["grid"], linewidth=0.4, zorder=0.6)
                    gl.set_gid(MH.GID_BASEMAP)
            refs = [0.0] + ([1.0] if m == "chibar" else [])
            for r in refs:
                if y0 < r < y1:
                    rl = ax.axhline(r, color=REF_COL, linewidth=0.6, linestyle=(0, (1.0, 1.5)), zorder=0.8)
                    rl.set_gid(MH.GID_BASEMAP)
            for kd in KINDS:
                sgn = -1.0 if kd == "raw" else 1.0
                xs, meds, los, his = [], [], [], []
                for ul, u in US:
                    st = stats[(m, kd, ul, s)]
                    ok = np.isfinite(st["vals"])
                    ax.plot(np.full(int(ok.sum()), u + sgn * DOT_DX), st["vals"][ok], linestyle="none", marker="o", markersize=DOT_MS,
                            markerfacecolor=DOT_COL, markeredgecolor="none", zorder=2.0)
                    xs.append(u + sgn * DX); meds.append(st["median"]); los.append(st["lo_med"]); his.append(st["hi_med"])
                ax.vlines(xs, los, his, colors=WHISK_COL, linewidth=WHISK_LW, zorder=2.6)
                ax.plot(xs, meds, color=col, linewidth=LINE_LW[kd], linestyle=LINE_LS[kd], zorder=3.0, solid_capstyle="butt")
                ax.plot(xs, meds, linestyle="none", marker="o", markersize=MED_MS, markeredgewidth=MED_MEW, markeredgecolor="black",
                        markerfacecolor=(col if kd == "adj" else "white"), zorder=3.3)
            ax.set_xlim(*X_LIM)
            ax.set_ylim(y0, y1)
            ax.xaxis.set_major_locator(FixedLocator(list(XTICKS)))
            ax.set_xticklabels(["%.2f" % t for t in XTICKS])
            ax.yaxis.set_major_locator(FixedLocator(info["yticks"][m]))
            ax.yaxis.set_major_formatter(fmt)
            ax.tick_params(axis="both", length=2.0, pad=1.5, labelsize=FI.FS_BASE)
            ax.tick_params(axis="x", labelbottom=(i == 1))
            ax.tick_params(axis="y", labelleft=(j == 0))
            FI.box_panel(ax)
            info["letters"][(i, j)] = FI.panel_letter(ax, LETTERS[i][j])
            if j == 0:
                ax.set_ylabel(YLABEL[m], fontsize=FI.FS_LABEL, labelpad=2.5)
            info["axes"][(i, j)] = ax
    # column headers: sea colour square, sea name; mouth count below
    for j, s in enumerate(FI.SEA_ORDER):
        x0 = X0 + j * (PW + GAP)
        fig_rect_cm(fig, x0 + 0.02, Y_TITLE - 0.1, 0.2, 0.2, facecolor=FI.sea_colour(s), edgecolor="black", linewidth=0.4)
        xf, yf = cm_to_fig(fig, x0 + 0.34, Y_TITLE)
        t1 = fig.text(xf, yf, FI.sea_display(s), ha="left", va="center", fontsize=FI.FS_LABEL)
        n_m = int((D["kept"]["sea"] == s).sum())
        xf, yf = cm_to_fig(fig, x0 + 0.34, Y_COUNT)
        t2 = fig.text(xf, yf, "%s mouth%s" % (FI.fmt_thousands(n_m), "" if n_m == 1 else "s"), ha="left", va="center", fontsize=FI.FS_BASE, color="#333333")
        info["headers"] += [t1, t2]
    xf, yf = cm_to_fig(fig, X0 + 2 * PW + 1.5 * GAP, Y_XLABEL)
    info["xlabel"] = fig.text(xf, yf, "Threshold quantile $\\mathit{u}$", ha="center", va="center", fontsize=FI.FS_LABEL)
    # key: one block of two rows and two aligned columns, centred over the panels, outside every panel
    h_adj = Line2D([0, 1], [0, 0], color=KEY_COL, linewidth=LINE_LW["adj"], linestyle=LINE_LS["adj"], marker="o", markersize=MED_MS,
                   markerfacecolor=KEY_COL, markeredgecolor="black", markeredgewidth=MED_MEW)
    h_raw = Line2D([0, 1], [0, 0], color=KEY_COL, linewidth=LINE_LW["raw"], linestyle=LINE_LS["raw"], marker="o", markersize=MED_MS,
                   markerfacecolor="white", markeredgecolor="black", markeredgewidth=MED_MEW)
    h_whisk = Line2D([0], [0], linestyle="none", marker="|", markersize=8.0, markeredgewidth=WHISK_LW, color=WHISK_COL)
    h_dot = Line2D([0], [0], linestyle="none", marker="o", markersize=DOT_MS, markerfacecolor=DOT_COL, markeredgecolor="none")
    xc = cm_to_fig(fig, X0 + 2 * PW + 1.5 * GAP, 0)[0]
    kw = dict(frameon=False, fontsize=FI.FS_LEGEND, handlelength=2.2, handleheight=0.7, columnspacing=2.0, handletextpad=0.5,
              labelspacing=0.55, borderaxespad=0.0, borderpad=0.0, loc="center")
    # matplotlib fills a legend column by column: column 1 holds the adjusted median and the interval, column 2 the raw median and
    # the single mouth
    handles = [h_adj, h_whisk, h_raw, h_dot]
    labels = ["Seasonally adjusted, median of the mouths", "90 % bootstrap interval, median of the mouth bounds",
              "Raw, median of the mouths", "Single mouth"]
    lg = fig.legend(handles, labels, bbox_to_anchor=(xc, cm_to_fig(fig, 0, Y_KEY)[1]), ncol=2, **kw)
    lg.set_gid(MH.GID_LEGEND)
    info["legends"] = [lg]
    info["key_labels"] = labels
    FI.outer_frame(fig)
    if synthetic:
        add_watermarks(G, fig, info, log)
    log("drawn: 8 panels (%s rows x %d seas); %s" % (" and ".join(MEASURE_WORD[m] for m in MEASURES), len(FI.SEA_ORDER), info["ylim_text"]))
    return fig, info


def add_watermarks(G, fig, info, log):
    """Diagonal watermark WM_TEXT in every panel, rotated along the panel diagonal, at the largest size (13 to 7 pt, steps of 0.5 pt)
    whose rotated box stays 3 px inside the panel frame; tagged as basemap so the letter and data checks ignore it."""
    np = G["np"]
    MH = G["MH"]
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    sizes = []
    for key, ax in info["axes"].items():
        bb = ax.get_window_extent(ren)
        ang = float(np.degrees(np.arctan2(bb.height, bb.width)))
        placed = None
        for fs in np.arange(13.0, 6.99, -0.5):
            t = ax.text(0.5, 0.5, WM_TEXT, transform=ax.transAxes, rotation=ang, rotation_mode="anchor", ha="center", va="center",
                        fontsize=float(fs), fontweight="bold", color=WM_COL, alpha=WM_ALPHA, zorder=WM_Z, linespacing=1.15,
                        multialignment="center", clip_on=False, gid=MH.GID_BASEMAP)
            e = t.get_window_extent(ren)
            if e.x0 >= bb.x0 + 3 and e.x1 <= bb.x1 - 3 and e.y0 >= bb.y0 + 3 and e.y1 <= bb.y1 - 3:
                placed = t
                break
            t.remove()
        if placed is None:
            raise AssertionError("watermark does not fit panel %s at 7 pt" % (key,))
        info["watermarks"][key] = placed
        sizes.append(float(placed.get_fontsize()))
    info["wm_sizes"] = (min(sizes), max(sizes))
    info["wm_angle"] = ang
    log("watermarks: %d panels, %.1f to %.1f pt bold, angle %.1f degrees, colour %s at alpha %.2f" % (len(sizes), min(sizes), max(sizes), ang, WM_COL, WM_ALPHA))


# ------------------------------------------------------------------------------------------------ layout checks
def check_letters(G, fig, info, log):
    """Pixels under each panel letter box do not change when the data artists of its axes are hidden, no data artist meets the box
    (p2_map_helpers.data_hits) and no y tick mark or tick label meets it (the method of script 92)."""
    np, MH = G["np"], G["MH"]
    out, ok_all = {}, True
    for key, ax in info["axes"].items():
        t = info["letters"][key]
        _, _, _, data = MH._classify(ax)
        vis = {id(a_): a_.get_visible() for a_ in data}
        try:
            for a_ in data:
                a_.set_visible(False)
            Bk = MH._render(fig)
        finally:
            for a_ in data:
                a_.set_visible(vis[id(a_)])
        Dr = MH._render(fig)
        ren = fig.canvas.get_renderer()
        H = fig.canvas.get_width_height()[1]
        bb = t.get_bbox_patch().get_window_extent(ren)
        rs = slice(max(int(np.floor(H - bb.y1)) - 1, 0), int(np.ceil(H - bb.y0)) + 1)
        cs = slice(max(int(np.floor(bb.x0)) - 1, 0), int(np.ceil(bb.x1)) + 1)
        n_px = int(np.any(Bk[rs, cs] != Dr[rs, cs], axis=-1).sum())
        hits = MH.data_hits(ax, bb, pad=1.0)
        tick_hits = 0
        for v, lab in zip(ax.get_yticks(), ax.get_yticklabels()):
            y0v, y1v = sorted(ax.get_ylim())
            if not (y0v <= v <= y1v):
                continue
            yd = ax.transData.transform((ax.get_xlim()[0], v))[1]
            if bb.y0 - 2.0 <= yd <= bb.y1 + 2.0:
                tick_hits += 1
            if lab.get_visible() and lab.get_text():
                e = lab.get_window_extent(ren)
                if min(e.x1, bb.x1) - max(e.x0, bb.x0) > -1.0 and min(e.y1, bb.y1) - max(e.y0, bb.y0) > -1.0:
                    tick_hits += 1
        ok = n_px == 0 and hits == 0 and tick_hits == 0
        ok_all &= ok
        out[t.get_text()] = dict(n_data_px=n_px, n_data_hits=hits, n_tick_hits=tick_hits, ok=bool(ok))
    log("panel letters: %s -> %s" % ({k: (v["n_data_px"], v["n_data_hits"], v["n_tick_hits"]) for k, v in out.items()}, "ok" if ok_all else "NOT OK"))
    return dict(letters=out, ok=bool(ok_all))


def check_texts(G, fig, info, log):
    """No two drawn texts overlap (watermarks excluded; they lie inside their panel by construction); no figure-level text (headers,
    x label, key) meets an axes frame; the key boxes meet no axes, tick label or header; every text keeps at least 12 px (1 mm) from
    the figure edge, which is inside the outer frame (its inner edge lies 2.2 pt = 9.2 px from the edge)."""
    from itertools import combinations
    MH = G["MH"]
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    wm = {id(t) for t in info["watermarks"].values()}
    texts = [t for t in MH.live_texts(fig) if id(t) not in wm]
    ext = [(t, t.get_window_extent(ren)) for t in texts]
    overlaps = []
    for (t1, e1), (t2, e2) in combinations(ext, 2):
        ix = min(e1.x1, e2.x1) - max(e1.x0, e2.x0)
        iy = min(e1.y1, e2.y1) - max(e1.y0, e2.y0)
        if ix > 0.5 and iy > 0.5:
            overlaps.append((t1.get_text().replace("\n", " ")[:30], t2.get_text().replace("\n", " ")[:30]))
    axes = list(info["axes"].values())
    letters = {id(t) for t in info["letters"].values()}
    frame_hits = []
    for t, e in ext:
        if t.axes is not None and (id(t) in letters or t in t.axes.get_xticklabels() + t.axes.get_yticklabels() or t is t.axes.yaxis.label):
            continue
        for ax in axes:
            bb = ax.get_window_extent(ren)
            if min(e.x1, bb.x1) - max(e.x0, bb.x0) > 0.5 and min(e.y1, bb.y1) - max(e.y0, bb.y0) > 0.5:
                frame_hits.append(t.get_text().replace("\n", " ")[:30])
    leg_hits = []
    for lg in info["legends"]:
        lb = lg.get_window_extent(ren)
        for ax in axes:
            bb = ax.get_window_extent(ren)
            if min(lb.x1, bb.x1) - max(lb.x0, bb.x0) > 0.5 and min(lb.y1, bb.y1) - max(lb.y0, bb.y0) > 0.5:
                leg_hits.append("axes")
        for t in info["headers"]:
            e = t.get_window_extent(ren)
            if min(lb.x1, e.x1) - max(lb.x0, e.x0) > 0.5 and min(lb.y1, e.y1) - max(lb.y0, e.y0) > 0.5:
                leg_hits.append(t.get_text())
    lb2 = info["legends"][0].get_window_extent(ren)
    lt = sorted((t.get_window_extent(ren) for t in info["legends"][0].get_texts()), key=lambda e: -e.y0)
    key_gap_px = float(lt[0].y0 - lt[-1].y1)          # space between the two key rows
    header_gap_px = float(min(t.get_window_extent(ren).y0 for t in info["headers"][0::2]) - max(t.get_window_extent(ren).y1 for t in info["headers"][1::2]))
    key_to_header_px = float(lb2.y0 - max(t.get_window_extent(ren).y1 for t in info["headers"]))
    header_to_axes_px = float(min(t.get_window_extent(ren).y0 for t in info["headers"]) - max(ax.get_window_extent(ren).y1 for ax in axes))
    W, H = fig.canvas.get_width_height()
    margins = [min(e.x0, e.y0, W - e.x1, H - e.y1) for _, e in ext] + [min(lg.get_window_extent(ren).x0, W - lg.get_window_extent(ren).x1) for lg in info["legends"]]
    res = dict(n_texts=len(ext), overlaps=overlaps[:8], frame_hits=frame_hits[:8], legend_hits=leg_hits[:8], min_margin_px=round(float(min(margins)), 1),
               key_line_gap_px=round(key_gap_px, 1), key_to_header_px=round(key_to_header_px, 1), header_line_gap_px=round(header_gap_px, 1),
               header_to_axes_px=round(header_to_axes_px, 1),
               ok=bool(not overlaps and not frame_hits and not leg_hits and min(margins) >= 12.0 and key_gap_px >= 2.0 and key_to_header_px >= 4.0
                       and header_to_axes_px >= 4.0 and header_gap_px >= 1.0))
    log("text checks: %d texts, overlaps %s, frame hits %s, key hits %s, smallest margin %.1f px, key line gap %.1f px, key to header %.1f px, "
        "header lines %.1f px, header to panels %.1f px -> %s" % (
            res["n_texts"], overlaps[:4], frame_hits[:4], leg_hits[:4], res["min_margin_px"], key_gap_px, key_to_header_px, header_gap_px,
            header_to_axes_px, "ok" if res["ok"] else "NOT OK"))
    return res


def check_watermarks(G, fig, info, synthetic, log):
    """Synthetic mode: exactly one watermark per panel, whole inside its panel, at least 7 pt, drawn below the panel letter.
    Real mode: no watermark text anywhere."""
    from matplotlib.text import Text
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    wm_texts = [t for t in fig.findobj(Text) if t.get_text() == WM_TEXT]
    if not synthetic:
        ok = not wm_texts
        log("watermarks (real mode): %d -> %s" % (len(wm_texts), "ok" if ok else "NOT OK"))
        return dict(n=len(wm_texts), ok=ok)
    bad = []
    for key, ax in info["axes"].items():
        mine = [t for t in wm_texts if t.axes is ax]
        if len(mine) != 1:
            bad.append("%s: %d watermarks" % (key, len(mine)))
            continue
        t = mine[0]
        e, bb = t.get_window_extent(ren), ax.get_window_extent(ren)
        if not (e.x0 >= bb.x0 and e.x1 <= bb.x1 and e.y0 >= bb.y0 and e.y1 <= bb.y1):
            bad.append("%s: outside the panel" % (key,))
        if t.get_fontsize() < 7.0 or t.get_zorder() >= info["letters"][key].get_zorder():
            bad.append("%s: size %.1f or zorder %.1f" % (key, t.get_fontsize(), t.get_zorder()))
    ok = not bad and len(wm_texts) == len(info["axes"])
    log("watermarks: %d texts in %d panels, problems %s -> %s" % (len(wm_texts), len(info["axes"]), bad, "ok" if ok else "NOT OK"))
    return dict(n=len(wm_texts), problems=bad, sizes_pt=info.get("wm_sizes"), ok=ok)


def check_data_inside(G, fig, info, log):
    """Every marker and whisker end lies inside its panel with at least 0.5 mm to the frame (no clipping)."""
    np = G["np"]
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    px_mm = fig.dpi / 25.4
    worst, bad = np.inf, []
    for key, ax in info["axes"].items():
        bb = ax.get_window_extent(ren)
        pts = []
        for ln in ax.lines:
            if ln.get_gid() is not None:
                continue
            xy = np.asarray(ln.get_xydata(), float)
            xy = xy[np.all(np.isfinite(xy), axis=1)]
            if xy.size:
                r = 0.5 * ln.get_markersize() * fig.dpi / 72.0 if ln.get_marker() not in (None, "None", "", " ") else 0.0
                for p in ax.transData.transform(xy):
                    pts.append((p, r))
        for coll in ax.collections:
            for seg in coll.get_segments():
                for p in ax.transData.transform(np.asarray(seg, float)):
                    pts.append((p, 0.5 * WHISK_LW * fig.dpi / 72.0))
        for p, r in pts:
            d = min(p[0] - r - bb.x0, bb.x1 - p[0] - r, p[1] - r - bb.y0, bb.y1 - p[1] - r)
            worst = min(worst, d)
            if d < 0.5 * px_mm:
                bad.append((key, round(float(d / px_mm), 2)))
    ok = not bad
    log("data inside panels: smallest clearance %.2f mm, problems %s -> %s" % (worst / px_mm, bad[:6], "ok" if ok else "NOT OK"))
    return dict(min_clearance_mm=round(float(worst / px_mm), 3), problems=bad[:10], ok=ok)


# ------------------------------------------------------------------------------------------------ values table
VALUE_DEFS = {
    "panel": "panel letter of figure 7 (IJC batch 2, provisional number): (a) to (d) chi(u), (e) to (h) chi-bar(u), columns Black Sea, "
             "Sea of Marmara, Aegean Sea, Mediterranean Sea; 'check' for the not-drawn comparison with the sea table",
    "measure": "chi (chi(u) = 2 - log C_n(u, u) / log u) or chibar (chi-bar(u) = 2 log(1 - u) / log(1 - 2u + C_n(u, u)) - 1), spec 4.2 item 5, "
               "on 3-day block maxima aligned at l_c (p2lib/events.py chi_chibar)",
    "kind": "raw (on Q and H) or adj (seasonally adjusted: on the day-of-year PIT a(t) of spec 4.1)",
    "u": "threshold quantile u (0.90, 0.95, 0.98)",
    "x_drawn": "x position on the u axis (raw at u - 0.0035, adjusted at u + 0.0035; single mouths at u - 0.0074 and u + 0.0074)",
    "sea": "house sea name (Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea)",
    "sea_label": "sea label of the P2 tables (r2 rule: Black Sea, Marmara, Aegean, Mediterranean)",
    "quantity": "median_of_mouths (marker and line: unweighted median over the sea's S00 mouths of the mouth estimates, finite values), "
                "median_of_mouth_lo and median_of_mouth_hi (whisker ends: medians over the same mouths of the mouth 90 % bootstrap "
                "bounds _lo and _hi; not a bootstrap interval of the sea median), q25_of_mouths, q75_of_mouths, min_of_mouths, "
                "max_of_mouths (not drawn), mouth_value (grey dot), mouth_lo and mouth_hi (mouth bootstrap bounds, not drawn), "
                "sea_table and recomputed (check rows at u = 0.95, not drawn)",
    "column": "source column of the P2 table (p2_dependence_mouth_v1.csv or p2_dependence_sea_v1.csv)",
    "hyriv": "HydroRIVERS id of the mouth (mouth rows only)",
    "river": "river_basin_name of the mouth table (mouth rows only)",
    "value": "the number (dimensionless)",
    "unit": "unit of the number ('1': dimensionless)",
    "n": "mouths with a finite value behind a summary (mouths with finite _lo and _hi for the whisker ends); 1 for a mouth row",
    "drawn": "how the number is drawn: marker and line, whisker end, grey dot, or no",
}


def values_rows(G, D, info):
    np, FI = G["np"], G["FI"]
    rows = []
    for i, m in enumerate(MEASURES):
        for j, s in enumerate(FI.SEA_ORDER):
            pan = LETTERS[i][j]
            for ul, u in US:
                for kd in KINDS:
                    st = D["stats"][(m, kd, ul, s)]
                    sgn = -1.0 if kd == "raw" else 1.0
                    base = dict(panel=pan, measure=m, kind=kd, u=u, sea=FI.sea_display(s), sea_label=s, column=st["col"], hyriv="", river="", unit="1")
                    for q, v, n, drawn, xd in (("median_of_mouths", st["median"], st["n"], "marker and line", u + sgn * DX),
                                               ("median_of_mouth_lo", st["lo_med"], st["n_band"], "whisker end", u + sgn * DX),
                                               ("median_of_mouth_hi", st["hi_med"], st["n_band"], "whisker end", u + sgn * DX),
                                               ("q25_of_mouths", st["q25"], st["n"], "no", np.nan), ("q75_of_mouths", st["q75"], st["n"], "no", np.nan),
                                               ("min_of_mouths", st["vmin"], st["n"], "no", np.nan), ("max_of_mouths", st["vmax"], st["n"], "no", np.nan)):
                        rows.append(dict(base, quantity=q, x_drawn=xd, value=v, n=n, drawn=drawn))
                    for h, rv, v, lo, hi in zip(st["hyriv"], st["river"], st["vals"], st["lo"], st["hi"]):
                        mb = dict(base, hyriv=int(h), river=rv)
                        rows.append(dict(mb, quantity="mouth_value", x_drawn=(u + sgn * DOT_DX) if np.isfinite(v) else np.nan, value=v, n=1,
                                         drawn="grey dot" if np.isfinite(v) else "no (not finite)"))
                        rows.append(dict(mb, quantity="mouth_lo", x_drawn=np.nan, value=lo, n=1, drawn="no"))
                        rows.append(dict(mb, quantity="mouth_hi", x_drawn=np.nan, value=hi, n=1, drawn="no"))
    for c in D["checks"]:
        base = dict(panel="check", measure=c["measure"], kind=c["kind"], u=0.95, sea=FI.sea_display(c["sea"]), sea_label=c["sea"], column=c["column"],
                    hyriv="", river="", unit="1", x_drawn=np.nan, drawn="no")
        rows.append(dict(base, quantity="sea_table", value=c["sea_table"], n=int((D["kept"]["sea"] == c["sea"]).sum())))
        rows.append(dict(base, quantity="recomputed", value=c["recomputed"], n=int((D["kept"]["sea"] == c["sea"]).sum())))
    cols = ["panel", "measure", "kind", "u", "x_drawn", "sea", "sea_label", "quantity", "column", "hyriv", "river", "value", "unit", "n", "drawn"]
    return G["pd"].DataFrame(rows)[cols]


# ------------------------------------------------------------------------------------------------ notes
def drawn_lines(G, D, info, chk_letters, chk_texts, chk_wm, synthetic):
    np, FI = G["np"], G["FI"]
    st = D["stats"]
    lines = []
    if synthetic:
        wm_pt = ("%.1f pt" % info["wm_sizes"][0]) if info["wm_sizes"][0] == info["wm_sizes"][1] else ("%.1f to %.1f pt" % info["wm_sizes"])
        lines.append("SYNTHETIC LAYOUT PREVIEW: every number comes from the synthetic tables in %s (%s, meta synthetic_input true); every "
                     "panel carries the diagonal watermark '%s' (bold, %s, %s at alpha %.2f, above the data and below the panel letter); "
                     "nothing here is a result of this study" % (
                         D["root"].replace(WS + "/", ""), D["metas"][STEMS[0]].get("version"), WM_TEXT.replace("\n", " "), wm_pt, WM_COL, WM_ALPHA))
    lines += [
        "layout: eight boxed panels at 17.0 cm width and %.1f cm height, %.2f x %.2f cm each, in two rows and four columns; columns Black "
        "Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea (header: sea colour square, sea name at %.1f pt, mouth count below at %.1f pt); "
        "row 1 (a) to (d) chi(u), row 2 (e) to (h) chi-bar(u); y axes shared within a row (%s; no tick in the top 20 %% of a panel, "
        "where the boxed letter stands), y tick labels and y label in column 1 only; x axis u from %.3f to %.3f with ticks 0.90, 0.95 "
        "and 0.98, labelled in row 2, x label 'Threshold quantile u' (u in italics); key of two rows and two aligned columns above the "
        "headers, outside every panel; outer frame %.1f pt as in Figures 1, 2, 3 and 13" % (
            FIG_H, PW, PH, FI.FS_LABEL, FI.FS_BASE, info["ylim_text"], X_LIM[0], X_LIM[1], G["MH"].FRAME_LW),
        "symbols: chi and chi-bar in italics as mathtext Arial italic (chi-bar written as chi with an overline), u in italics; y labels "
        "'chi(u)' and 'chi-bar(u)' in that form",
        "at each u: raw left (u minus 0.0035), seasonally adjusted right (u plus 0.0035); marker: median over the sea's mouths of the S00 "
        "mouth estimates, open white circle with black edge (raw) or filled circle in the sea colour with black edge (adjusted), %.1f pt; "
        "line in the sea colour joining the three medians, dashed %.1f pt (raw) or solid %.1f pt (adjusted)" % (MED_MS, LINE_LW["raw"], LINE_LW["adj"]),
        "whisker (%s, %.1f pt, no caps): from the median over the sea's mouths of the mouth lower bounds to the median of the mouth upper "
        "bounds of the 90 %% water-year bootstrap intervals (columns _lo and _hi); a summary of the mouth intervals, not a bootstrap "
        "interval of the sea median" % (WHISK_COL, WHISK_LW),
        "grey dots (%s, %.1f pt, no edge): the single mouth estimates, raw at u minus 0.0074 and adjusted at u plus 0.0074; coincident "
        "values overlap" % (DOT_COL, DOT_MS),
        "reference lines: chi = 0 and chi-bar = 0 dotted %s 0.6 pt; chi-bar = 1 drawn only when inside the axis range (%s); light grey "
        "grid lines at the inner y ticks" % (REF_COL, "drawn" if info["ylim"]["chibar"][1] > 1.0 else "not inside the range, not drawn"),
        "definitions: %s; %s" % (SEA_RULE, D["band_rule"]),
        "sea table check: %s" % D["sea_check_text"],
    ]
    for s in FI.SEA_ORDER:
        parts = []
        for m in MEASURES:
            for kd in KINDS:
                parts.append("%s %s %s" % (MEASURE_WORD[m], KIND_WORD[kd], ", ".join(wnum(st[(m, kd, ul, s)]["median"]) for ul, _ in US)))
        n_m = st[("chi", "raw", "090", s)]["n_mouths"]
        lines.append("medians drawn, %s (%d mouth%s; u = 0.90, 0.95, 0.98): %s" % (FI.sea_display(s), n_m, "" if n_m == 1 else "s", "; ".join(parts)))
    n_out = sum(v["n_med_outside"] for v in st.values())
    lines.append("medians outside their whisker (median of the mouth bounds): %d of %d" % (n_out, len(st)))
    lines.append("layout checks: panel letters clear of data, ticks and tick labels (%s); texts: %d, no overlaps, no frame hits, key "
                 "clear of panels and headers, smallest margin %.1f px from the figure edge; key rows %.1f px apart; header to panels "
                 "%.1f px%s" % ("all ok" if chk_letters["ok"] else "NOT OK", chk_texts["n_texts"], chk_texts["min_margin_px"],
                                chk_texts["key_line_gap_px"], chk_texts["header_to_axes_px"],
                                ("; watermarks: %d, one per panel, inside the panel" % chk_wm["n"]) if synthetic else ""))
    lines.append("dropped mouths: %s" % D["dropped_text"])
    return lines


def finish_notes(G, rec, notes_kw, synthetic, out_fig, log):
    """FI.write_notes into a temporary folder of the session scratch (outside the workspace), then the PNG line rewritten with
    thousands separators and the whole-pixel PNG size in cm (practice of script 92), written once to the final path (mode x)."""
    C, FI = G["C"], G["FI"]
    final = rec["notes"]
    assert_out(final, out_fig, synthetic)
    if os.path.exists(final):
        raise FileExistsError(final)
    tmp_root = C.TOOL_CACHE_ROOT if os.path.isdir(C.TOOL_CACHE_ROOT) else None
    with tempfile.TemporaryDirectory(prefix="p2_fig07_notes_", dir=tmp_root) as tmp:
        r2 = dict(rec, notes=os.path.join(tmp, os.path.basename(final)))
        FI.write_notes(r2, **notes_kw)
        with open(r2["notes"], encoding="utf-8") as fh:
            txt = fh.read()
    wpx, hpx = rec["png_px"]
    w_png, h_png = wpx / rec["dpi"] * 2.54, hpx / rec["dpi"] * 2.54
    pat = re.compile(r"^(- PNG: .*?, )(\d+) x (\d+) px, ([\d.]+) dpi, ([\d.]+) x ([\d.]+) cm, ", re.M)
    mt = pat.search(txt)
    if not mt or int(mt.group(2)) != wpx or int(mt.group(3)) != hpx:
        raise AssertionError("PNG line of the notes not found as expected")
    new = "%s%s x %s px, %s dpi, %.2f x %.2f cm (whole pixels; figure %.2f x %.2f cm), " % (
        mt.group(1), FI.fmt_thousands(wpx), FI.fmt_thousands(hpx), mt.group(4), w_png, h_png, rec["width_cm"], rec["height_cm"])
    txt = txt[:mt.start()] + new + txt[mt.end():]
    if synthetic:
        txt = txt.replace("# Figure notes: ", "# Figure notes (SYNTHETIC LAYOUT PREVIEW, not a this study result): ", 1)
    FI.assert_text_rules([txt], "notes", allow_turkey=True)
    with open(final, "x", encoding="utf-8") as f:
        f.write(txt)
    log("notes written through a temporary copy; PNG line: %s" % new.strip())
    return final


if __name__ == "__main__":
    sys.exit(main())
