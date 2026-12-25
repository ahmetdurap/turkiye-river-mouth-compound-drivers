"""104_p2_ijc_fig09_jrp_curves.py  Figure 9 (provisional number) of this study for the paper: joint return period isolines of river discharge and coastal water level at the headline rivers of Türkiye (phase P3).

Version
  v4 (26 September 2026, Durusu outlet round). v3 kept as code/_prev/104_p2_ijc_fig09_jrp_curves_pre_durusu_2026-09-26.py with its
  outputs (figures/IJC/fig09_jrp_curves_ijc_v2.*). Changes:
  1. author decision of 26 September 2026: HYRIV 20583903 is labelled "Durusu outlet (HYRIV 20583903)" (named after Durusu (Terkos)
     Lake inland of the mouth), replacing "Karaburun outlet" (an OpenStreetMap-derived name); NAME_UNNAMED and NAME_SOURCE are copies
     of the shared naming table tables/IJC/p2_mouth_display_names_v1.csv (code/p2_mouth_names.py), now with its three rows (Durusu,
     Saros and the set-B İzmit Bay head outlet, never a headline mouth); the literals stay because code/107 reads them as text;
  2. name table check: before anything is drawn the literals are compared with the table (p2_mouth_names.check_literals); a difference
     stops the run (exit 2, nothing written); the table and its SHA-256 go into the values meta, the data files and the notes;
  3. notes (open defects of the v2 review): the panels line no longer repeats the identifier that the label already carries, and the
     colour record lists the sea colours drawn only (v2 listed the Sea of Marmara colour, which has no panel);
  4. the three headline rivers of the P3 rule are kept (author decision of 26 September 2026); layout, data and checks unchanged.
  v3 (26 September 2026). Layout after the real P3 run (driver 80 v7, 26 September 2026 11:09): the headline rule selected three
  rivers (Black Sea 20583903, Aegean Küçük Menderes, Mediterranean Aksu), none in the Sea of Marmara, and the 2 x 4 grid of v2 left
  five of its eight slots empty (real figure fig09_jrp_curves_ijc_v1, kept). Changes:
  1. packed layout: one panel per headline river in reading order (seas in the house order, largest upland area first within a
     sea), no empty slot; up to four panels in one row at full width (three: one row of 4.55 cm wide panels, figure 17.0 x 8.7 cm),
     five to eight in two rows; every panel carries its own sea header (colour square and sea name) above the river label;
  2. a sea without a headline river gets no frame: the notes and the values table record it with the per-sea audit of the rule
     (item 4); the key shows the 1-year pair marker in the colours of the seas drawn only;
  3. outlets without a HydroRIVERS basin name are labelled by the nearest named place or coastal feature of NAME_UNNAMED with their
     identifier, "Karaburun outlet (HYRIV 20583903)" (v4: "Durusu outlet (HYRIV 20583903)") and "Saros outlet (HYRIV 20600865)" (source of each name in NAME_SOURCE and
     the notes; an outlet missing from NAME_UNNAMED is "Unnamed outlet (HYRIV <id>)"); HYRIV identifiers are not numbers and carry
     no thousands separators (the checker exempts the pattern "HYRIV <digits>");
  4. rule audit: per sea the number of set-A mouths failing each criterion of p2lib.jrp.headline_rivers (admissible S_H copula,
     extrapolation flag and goodness-of-fit flag of the combined row at the 1-year pair, n >= 30 in S_H and S_Q) and passing it, from
     the table rows; the passing mouths, two per sea by upland area, must equal the table flag and meta headline_rivers;
  5. drawn-values check: the panel numbers, the 1-year pair markers and the panel names are compared with a second, independent read
     of p2_jrp_v1.csv and p2_outlets_master_v4.csv (the check stops the run on any difference);
  6. the key keeps two lines above the headers; the notes lose the empty-slot line and gain the audit, the label sources and the
     drawn-values check.
  v2 (25 September 2026). Review round of preview v2:
  1. symbol: the drawn quantity is T_AND,S_H (spec 4.6: T_AND,s per sample; the bare T_AND is the combined rate of D18), so the
     panel numbers and the key carry the full symbol T_AND,S_H (italic T in Arial Italic, subscript AND,S and the second-level H as
     lowered 7 pt Arial runs; no mathtext script below 7 pt anywhere, the unit m3 s-1 of the x label has its exponent as a raised
     7 pt run);
  2. isolines: the S_H fit of driver 80 is rebuilt from the table (family, theta, theta2, the marginal GPD parameters of Q and TWLd)
     and the rebuilt sample S_H (semi-parametric marginals of p2lib.marginals_copulas, as fit_pair builds them), checked against
     the 100 stored points of the isolines file (largest relative deviation below VERIFY_RTOL), and then evaluated densely with
     p2lib.jrp.isolines unchanged on two branches: v on N_DENSE points (the call of driver 80 with a larger n) and u on N_DENSE points
     (the same call on the copula with U and V exchanged), merged along the curve. The long straight chord of the stored polylines
     (40 to 59 % of every curve, from the last sampled interior point to the u = eps end) is thereby resolved by the model itself;
  3. extrapolation: every point (q, h) of each isoline carries the spec 4.6 flag of the code, p2lib.jrp.extrapolation_flag(T, W1,
     n_and), with n_and = p2lib.jrp.and_event_count of the one-to-one joint events of the rebuilt SampleSet above (q, h) (checked
     against n_and_events of the table at the 1-year, 10-year and 50-year pairs); flagged parts are drawn in the flagged grey of the
     house style, the rest in black; the key names both isolines illustrations and grey as extrapolation;
  4. a flagged panel number (extrapolation_flag of the S_H row at the 1-year pair) is drawn in grey (spec 4.6: flagged values greyed);
  5. headline order checks against meta headline_rivers and p2lib.jrp.headline_rivers use the sea order of the code (Black Sea,
     Aegean, Mediterranean, Marmara), not the column order of the figure;
  6. real mode picks the newest p2_jrp_v1(_rN).csv of the root whose meta names it (driver 80 writes through p2_config.fresh), the
     copula table of the same run (same script, version and arguments in the meta, run start created - runtime_s within 5 s) and
     the isolines file written during that run;
  7. layout: key of two short lines drawn as one aligned grid (the sentence of the old third line belongs in the caption), panels
     0.15 cm taller, at least three y tick labels per panel.
  v1 (25 September 2026): first version; previews v1 and v2 (v2 only changed the notes; the state that drew v2 is
  code/_prev/104_p2_ijc_fig09_jrp_curves_prev_v2preview.py, the state that drew v1 is code/_prev/104_p2_ijc_fig09_jrp_curves_prev_notesfix.py).

Purpose
  Draw the joint return period curves of spec section 4.6 and section 6 (spec Figure 7, IJC Figure 9 of the 12-figure plan in
  figures/IJC/README_IJC_figures_v4.md section 3) as small multiples, one panel per headline river (v3: packed in reading order, seas
  in the order Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea and the larger upland area first within a sea; one row for up
  to four rivers, two rows for five to eight; no frame for a sea without a headline river). Each panel shows,
  for the primary configuration S00 (MERRA-2, window W1, set A, P1 station) and the return-period pair (Q, TWLd):
  1. the observed pairs of the conditional sample S_H (each water-level cluster peak above u_H(0.95) with the discharge maximum Q_win
     of days t - 3 to t + 10) as light grey points, rebuilt exactly as the P3 driver builds them (p2lib.runner.load_series with
     phase P3 and p2lib.runner.p3_build_samples, nothing re-implemented), when the series of the P3 run is available;
  2. the isolines T_AND,S_H(q, h) = 10 years (dashed) and 50 years (dotted) of the S_H fit of the primary pair (spec 4.6: "10-year
     and 50-year isolines only as shaded illustrations at the headline rivers"; spec section 6: "shaded as extrapolation"), black
     where the joint support holds and flagged grey where p2lib.jrp.extrapolation_flag is set, with the band 10 < T_AND,S_H < 50
     years between them shaded light grey;
  3. the 1-year event-level pair (q_level, h_level of level 1yr, the H3 evaluation pair) as a filled marker in the sea colour;
  4. top right: T_AND,S_H of the 1-year pair with its 90 % water-year bootstrap band (T_AND, T_AND_lo, T_AND_hi of the p2_jrp_v1.csv
     row pair Q_TWLd, sample S_H, level 1yr), so that the points, the isolines and the number share one sample.
  Discharge Q (m3 s-1) on a logarithmic x axis, water level TWLd (m) on a linear y axis, each panel on its own axes.

Headline rivers (no hand-picking)
  The panels are the mouths with headline = 1 in p2_jrp_v1.csv, the choice driver 80 made with p2lib.jrp.headline_rivers (code design
  section 9 item 32): per sea, the two set-A mouths with the largest upland area among those with an admissible copula in S_H of the
  primary pair, no extrapolation flag and no goodness-of-fit flag at the 1-year pair (combined row) and n >= 30 in both conditional
  samples; about eight with the Sea of Marmara included descriptively. The script checks this three ways: the flagged set equals
  meta headline_rivers, the order of the flagged mouths in the sea order of the code (largest area first per sea) equals the order
  of meta headline_rivers, and p2lib.jrp.headline_rivers applied to the rows of p2_jrp_v1.csv and p2_jrp_copula_v1.csv returns the
  same list. v3: a sea with fewer than two mouths passing the rule gets fewer panels (none for a sea without a passing mouth); the
  notes and the values table carry the per-sea audit of the rule instead of an empty frame.

Modes
  Real mode (default; run by the orchestrator after P3, never by the builder): --root (default tables/) holds the real P3 tables of
  driver 80; the isolines are read from --cache (default cache/ when --root is tables/, else <root>/cache). The script refuses (exit 2,
  before any file or folder is written) when no p2_jrp_v1(_rN).csv with its meta, no copula table of the same run or no isolines
  file of that run is found, when the meta does not record a real run of code/80_p2_run_jrp.py (synthetic_input false), or when
  --root lies inside bench/ or the scratch folder. Outputs: figures/IJC/fig09_jrp_curves_ijc_v<k>.png, .pdf, _notes.md;
  tables/IJC/figvalues/p2_fig09_jrp_curves_ijc_values_v<k>.csv and _meta.json; review/p2_ijc_fig_checks_fig09_jrp_curves_ijc_v<k>.csv;
  log logs/104_p2_ijc_fig09_jrp_curves.log (with the routed p2lib log lines).
  Synthetic mode (--synthetic): reads the bench folder BENCH_P3 named below (synthetic test data, never results) and writes ONLY to
  figures/IJC/_synthetic_previews/: fig09_jrp_curves_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md, p2_fig09_jrp_curves_ijc_SYNTHETIC_values_
  v<k>.csv and _meta.json, p2_ijc_fig_checks_fig09_jrp_curves_ijc_SYNTHETIC_v<k>.csv and the log 104_p2_ijc_fig09_jrp_curves_SYNTHETIC.log.
  Every panel then carries the large light diagonal watermark "SYNTHETIC TEST DATA: LAYOUT PREVIEW". Nothing is written to
  figures/IJC/ proper, tables/IJC/ or logs/ in synthetic mode.

Inputs
  Real: tables/p2_jrp_v1.csv (or its newest _rN copy) and _meta.json (driver 80: rows config_id S00, pair Q_TWLd, samples S_H, S_Q
  and combined, levels 1yr, 2yr, u095, u098 and, at headline rivers only, 10yr and 50yr; columns hyriv, river_basin_name, sea,
  upland_km2, uQ, sigma_Q, xi_Q, lambda_Q, uH, sigma_H, xi_H, lambda_H, n_sample, lambda_s, family, theta, theta2, q_level, h_level,
  T_AND, T_AND_lo, T_AND_hi, extrapolation_flag, n_and_events, gof_flag, headline, ...); tables/p2_jrp_copula_v1.csv of the same run
  (admissible of S_H, for the headline check only); cache/p2_jrp_isolines_S00_v1(_rN).npz of that run (keys h<hyriv>_T10_q,
  h<hyriv>_T10_h, h<hyriv>_T50_q, h<hyriv>_T50_h; 100 points per curve; the reference of the dense re-evaluation); the series named
  in the meta (arguments.series, SHA-256 checked against inputs.series; real: cache/p2_mouth_series_v2.npz through the D9 gate
  p2lib.runner.gate_real_data, as script 91) with its companion tables read by p2lib.runner.load_series; v3, real mode only:
  tables/p2_outlets_master_v4.csv (river_basin_name, sea_r2, upland_km2, lon_mouth, lat_mouth) for the drawn-values check.
  Synthetic: the same files in bench/bench_20260911_20260914_130616/p3 (driver 80 v4 of 14 September 2026 on the synthetic series
  bench/bench_20260911_20260914_130616/input/synthetic_series_20260911.npz; 15 mouths, 6 headline rivers, no Sea of Marmara
  headline river). The bench named in the batch brief, bench/bench_20260912_20260912_034155/b2_p3ok (driver 80 v3), has no
  headline row and no isolines file (review/p2_p3_table_schema_map_v1.md), so it cannot preview this figure.
  Never read: cache/p2_p2_*, cache/p2_p3_*, logs/realrun_* (refused by the input guard), any P2 table.

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  Retarget and page decision (12 figures, 17.0 cm width, 1.5 line spacing); 4.1 (conditional samples S_H and S_Q, dependence
  thresholds); 4.4 (marginals, semi-parametric sample marginals, 1-year event levels); 4.5 (copulas, headline rivers about eight,
  two per sea); 4.6 (T_AND,s per sample and the combined T_AND where one value is needed, the 1-year pair, the 10-year and 50-year
  isolines as shaded illustrations at the headline rivers, the extrapolation flag: T above twice the record or fewer than three
  observed joint events in the AND region, 90 % bands); 6 (Figure 7: joint return period isolines at about eight headline rivers,
  1-year pair marked, 10-year and 50-year isolines shaded as extrapolation); D18. Code: code/80_p2_run_jrp.py (headline_mask,
  jrp_rows, isolines block), code/p2lib/jrp.py (headline_rivers, isolines, extrapolation_flag, and_event_count, RECORD_YEARS,
  MIN_AND_EVENTS), code/p2lib/marginals_copulas.py (fit_pair, semi_parametric_cdf, family), code/p2lib/common_jrp.py (PairFitLite,
  MarginalLite), code/p2lib/runner.py (load_series, p3_build_samples).

Where the spec and the code differ, or the code is incomplete for the figure (the code is followed; recorded in the notes)
  1. Extrapolation of the isolines: jrp.isolines stores extrapolation = T > 2 x record only (86 years in W1: False for T = 10 and 50)
     and driver 80 writes no flag into the npz; the joint-support clause of spec 4.6 and of jrp.extrapolation_flag (fewer than three
     observed joint events above the point) is not applied along the curve by the code. The figure applies jrp.extrapolation_flag
     point by point (both clauses), so spec section 6 ("shaded as extrapolation") holds where the flag is set.
  2. Isolines exist for sample S_H only (driver 80 computes no S_Q or combined isoline), while the one value spec 4.6 asks for where
     one is needed is the combined rate T_AND. The panel number is therefore T_AND,S_H at the 1-year pair, named so; the combined
     and S_Q values are in the values table.
  3. Driver 80 samples each isoline at 100 points linear in v (jrp.isolines, n = 100), which leaves one straight chord over 40 to
     59 % of every curve; the figure re-evaluates the same fit densely (item 2 of v2) instead of drawing the stored points.

Usage
  cd Paper2_RiverMouths
  set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1
  python -B code/104_p2_ijc_fig09_jrp_curves.py --synthetic
  python -B code/104_p2_ijc_fig09_jrp_curves.py [--root tables] [--cache cache]
  Options: --series PATH (override the series of the meta), --no-points (skip the observed pairs, the dense re-evaluation and the
  p2lib runner import: the 100 stored points are drawn without the extrapolation split), --no-checker (skip the checker report after
  the notes), --dev-out DIR (development runs: with --synthetic only, every output goes to DIR inside the scratch folder instead of
  the preview folder). Exit codes: 0 done, 2 refused (inputs missing or not of the mode).
  Layout: y ticks stop at the top of the data part (no tick label beside the letter and the T_AND,S_H text), at least three labels per
  panel, one decimal count per panel; x ticks at decades (1, 2 and 5 times a decade below two decades in view), every second label
  dropped where labels touch; v3: no empty frame (packed panels, see Version v3).

Rules applied
  No driver 79 to 82 is run; no P2 table is read; outputs get new version numbers and nothing is overwritten; the style modules,
  the checker and p2lib are imported, not edited (the batch 1 input guard FI.assert_allowed_inputs, which refuses every P3 file
  name, is replaced in this process only, for the calls of FI.write_values and FI.write_notes, by the batch 2 guard of this script);
  p2lib log lines are routed to the item log; the numba cache of this script goes to its own folder under the tool cache root
  (outside the workspace). Text rules: no en or em dashes and no "--" dash, British spelling, Türkiye, thousands separators, italic
  statistical symbols, fonts at least 7 pt (sub- and superscripts included). Captions are the author's text: the notes file holds
  facts only.

Needs numpy, pandas, matplotlib, numba, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle_ijc, p2_map_helpers,
88_p2_ijc_fig_checks and p2lib (runner, jrp, marginals_copulas, common_jrp).
"""
import os
import re
import sys
import json
import time
import hashlib
import argparse
import contextlib

_here = os.path.dirname(os.path.abspath(__file__))
if _here not in sys.path:
    sys.path.insert(0, _here)
sys.dont_write_bytecode = True
import p2_config as C            # noqa: E402

import numpy as np               # noqa: E402
import pandas as pd              # noqa: E402

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import matplotlib                # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D          # noqa: E402
from matplotlib.patches import Patch, Rectangle, Polygon   # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, LogLocator, MaxNLocator   # noqa: E402
from matplotlib.transforms import offset_copy  # noqa: E402

import p2_figstyle_ijc as FI     # noqa: E402
import p2_map_helpers as MH      # noqa: E402
import p2_mouth_names as MN      # noqa: E402  (v4: shared naming table reader)

R = None                         # p2lib.runner, imported in import_library() after the logger is routed
J = None                         # p2lib.jrp
MC = None                        # p2lib.marginals_copulas (family objects and semi-parametric marginals of fit_pair)
CJ = None                        # p2lib.common_jrp (PairFitLite, MarginalLite)

# ------------------------------------------------------------------------------------------------ names and inputs
NAME = "fig09_jrp_curves_ijc"
SYN_TAG = "SYNTHETIC"
SCRIPT = "code/104_p2_ijc_fig09_jrp_curves.py"
VERSION = "v4 (26 September 2026, Durusu outlet)"
MASTER_CSV = C.TABLES + "/p2_outlets_master_v4.csv"                 # v3: names, seas and areas for the drawn-values check (real mode)
ITEM_LOG = "104_p2_ijc_fig09_jrp_curves"
PAPER1_SUBMITTED = "2026-09-11"                 # D9 record of p2_config (the gate flag of the drivers)
BENCH_P3 = C.BENCH + "/bench_20260911_20260914_130616/p3"      # synthetic P3 bench of driver 80 v4 (6 headline rivers, isolines)
PREVIEWS = FI.FIGURES_IJC + "/_synthetic_previews"
WATERMARK = "SYNTHETIC TEST DATA: LAYOUT PREVIEW"
DRIVER = "code/80_p2_run_jrp.py"
JRP_CSV, COP_CSV = "p2_jrp_v1.csv", "p2_jrp_copula_v1.csv"     # base names; driver 80 may write _rN copies (p2_config.fresh)
JRP_RE = re.compile(r"^p2_jrp_v1(_r\d+)?\.csv$")
COP_RE = re.compile(r"^p2_jrp_copula_v1(_r\d+)?\.csv$")
CONFIG = "S00"                                  # primary configuration of P3
LEVEL_PAIR = "1yr"                              # the 1-year event-level pair (H3)
SAMPLE = "S_H"                                  # the sample of the isolines of driver 80
T_ISO = (10, 50)                                # isolines of driver 80 (years)
N_ISO_DRIVER = 100                              # points per isoline of driver 80 (code/80_p2_run_jrp.py: J.isolines(..., n=100))
N_DENSE = 400                                   # points per branch of the dense re-evaluation (v branch and u branch)
VERIFY_RTOL = 1e-6                              # largest relative deviation of the rebuilt fit from the stored points
ISO_RE = re.compile(r"^p2_jrp_isolines_%s_v1(_r\d+)?\.npz$" % CONFIG)
FORBIDDEN_PREFIXES = ("p2_p2_", "p2_p3_", "realrun_")
SEAS = tuple(FI.SEA_ORDER)                      # table labels: Black Sea, Marmara, Aegean, Mediterranean (column order of the figure)

# Turkish spellings of the stored ASCII basin names (NAME_TR of code/91_p2_ijc_fig03_seasonal_timing.py, which is not imported because
# it runs its own set-up at import); names without Turkish letters pass through
NAME_TR = {"Kizilirmak": "Kızılırmak", "Yesilirmak": "Yeşilırmak", "Buyuk Melen": "Büyük Melen", "Buyuk Menderes": "Büyük Menderes",
           "Aksu Antalya": "Aksu (Antalya)", "Goksu": "Göksu", "Koycegiz": "Köyceğiz", "Meric": "Meriç", "Firtina": "Fırtına",
           "Iznik-Karsak": "İznik-Karsak", "Kucuk Menderes": "Küçük Menderes", "Bakircay": "Bakırçay", "Saricay": "Sarıçay",
           "Bogacay": "Boğaçay", "Koprucay": "Köprüçay", "Harsit": "Harşit", "Iyidere": "İyidere", "Degirmendere": "Değirmendere",
           "Bartin": "Bartın", "Gonen": "Gönen", "Coruh": "Çoruh", "Esen": "Eşen"}
# v4: NAME_UNNAMED and NAME_SOURCE are literal copies of tables/IJC/p2_mouth_display_names_v1.csv (code/p2_mouth_names.py), checked
# against the table at every run (check_name_table); code/107 reads these literals as text and requires them equal to its own
NAME_UNNAMED = {20583903: "Durusu outlet",     # author decision of 26 September 2026 (Durusu (Terkos) Lake inland of the mouth)
                20600865: "Saros outlet",      # spec 2.3 and 2.4 name of an unnamed set-A outlet (Gulf of Saros)
                20597551: "İzmit Bay head outlet"}   # spec 2.4 name of the unnamed set-B outlet (never a headline mouth)
IDENT_LABEL = "HYRIV %d"                        # a HydroRIVERS identifier is not a number: no thousands separators
NAME_SOURCE = {
    20583903: "author decision of 26 September 2026: named after Durusu (Terkos) Lake inland of the mouth; HydroRIVERS reach "
              "HYRIV 20583903 has no name attribute (hydrorivers_tr_bbox_attrs.csv: NEXT_DOWN 0, LENGTH_KM 2.08, UPLAND_SKM 723.9) and "
              "river_basin_name of p2_outlets_master_v4.csv is empty (mouth at 41.352° N, 28.627° E); the name replaces 'Karaburun "
              "outlet' (an OpenStreetMap-derived name; Figure 9 v2, Table 4 v3) and 'unnamed'; lake check: "
              "review/durusu_outlet_check_2026-09-26.md",
    20600865: "spec 2.3 and 2.4 (design_spec_paper2_2026-09-11_r11.md): the unnamed set-A outlet on the Gulf of Saros",
    20597551: "spec 2.4 (design_spec_paper2_2026-09-11_r11.md): the unnamed set-B outlet at the head of İzmit Bay"}
NAME_TABLE = FI.TABLES_IJC + "/p2_mouth_display_names_v1.csv"     # v4: shared naming table (read through code/p2_mouth_names.py)

# ------------------------------------------------------------------------------------------------ layout (cm, final print size)
# v3: packed panels, one per headline river; the geometry follows the number of panels (set_layout); the values below are those of
# three panels in one row (the real P3 run of 26 September 2026) and are reset by set_layout before anything is drawn
W_CM = FI.WIDTH_FULL_CM
X0, GAP, X_RIGHT = 1.30, 0.85, 0.35             # left edge of column 1, gap between columns (own y tick labels), right margin
PW_MAX = 5.60                                   # widest panel (one or two panels keep this width, left aligned)
MAX_COLS = 4                                    # at most four panels in one row
PH = 5.00                                       # panel height
Y0 = 1.60                                       # bottom of the lowest row (x tick labels and the x label below)
ROW_GAP = 1.45                                  # between two rows: x tick labels of the upper row, sea header and river label of the lower
HEAD_STACK = 2.10                               # top of the top row to the figure top: river label, sea header, two key lines, margin
HEAD_OFF_CM = 0.60                              # sea header centre above the panel top
KEY_OFF_CM = (0.54, 1.01)                       # key line centres below the figure top
PW = (W_CM - X0 - X_RIGHT - 2 * GAP) / 3.0      # 4.55 cm for three panels
H_CM = Y0 + PH + HEAD_STACK                     # 8.70 cm for one row
NCOLS, NROWS = 3, 1
TOP_BAND_CM = 0.96                              # band at the top of every panel kept free of data (letter, T_AND,S_H text)
PAD_BOTTOM_CM, PAD_LEFT_CM, PAD_RIGHT_CM = 0.12, 0.12, 0.15
TITLE_OFF_CM = 0.07                             # river name baseline offset above the panel top (va bottom)
X_KEY = X0
KEY_SWATCH_CM, KEY_TEXT_GAP_CM, KEY_ENTRY_GAP_CM = 0.62, 0.14, 0.42     # key grid: glyph width, glyph to text, entry to entry
Y_XLABEL, X_YLABEL = 0.78, 0.50
FRAME_TEXT_GAP_CM = 0.10                        # smallest space between any text and the inner edge of the outer frame
SUB_DROP_PT, SUB2_DROP_PT, SUP_RISE_PT = 2.1, 3.7, 3.0   # lowered subscript runs (first and second level), raised exponent run

# ------------------------------------------------------------------------------------------------ style
COL_POINT = "#a3a3a3"                           # observed pairs (light grey, no edge)
S_POINT = 2.6                                   # marker area (pt^2)
COL_BAND = FI.NEUTRALS["band"]                  # illustration band between the isolines
BAND_ALPHA = 0.55
COL_ISO = FI.NEUTRALS["black"]
COL_ISO_EXTRAP = "#9a9a9a"                      # isoline parts with the extrapolation flag of spec 4.6 (grey, darker than the
                                                # house 'flagged' #b0b0b0 so that it stays visible on the band)
COL_FLAGGED_TEXT = FI.NEUTRALS["flagged"]       # panel number with the extrapolation flag (spec 4.6: flagged values greyed)
LS_ISO = {10: (0, (3.2, 1.6)), 50: (0, (1.0, 1.3))}
LW_ISO = {10: 0.9, 50: 1.05}
MS_PAIR = 5.2                                   # 1-year pair marker size (pt)
COL_EMPTY_FRAME = FI.NEUTRALS["grid"]
COL_NOTE = FI.NEUTRALS["reference"]
WM_COLOUR, WM_ALPHA, WM_PT = "#8c8c8c", 0.30, 10.0
FS_T = FI.FS_BASE                               # 7.5 pt: panel numbers
FS_SYM = 8.5                                    # italic T of T_AND,S_H (its subscript runs at FS_SUB)
FS_SUB = FI.FS_MIN                              # 7.0 pt: every sub- and superscript run (no script below 7 pt)
FS_KEY = FI.FS_BASE


def log_quiet(msg):
    pass


# ------------------------------------------------------------------------------------------------ small helpers
def norm(p):
    return os.path.normcase(os.path.abspath(str(p)))


def inside(path, root):
    a, b = norm(path), norm(root)
    return a == b or a.startswith(b + os.sep)


def fwd(p):
    return str(p).replace("\\", "/")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def river_tr(name, hyriv):
    """Panel name: the Turkish spelling of the stored basin name; v3: an outlet without a basin name is labelled by the name of
    NAME_UNNAMED with its identifier (v4: 'Durusu outlet (HYRIV 20583903)', the author's name of 26 September 2026), or
    'Unnamed outlet (HYRIV <id>)' when NAME_UNNAMED has no entry (no name is made up)."""
    s = "" if name is None or (isinstance(name, float) and not np.isfinite(name)) else str(name).strip()
    if s and s.lower() != "nan":
        return NAME_TR.get(s, s)
    return "%s (%s)" % (NAME_UNNAMED.get(int(hyriv), "Unnamed outlet"), IDENT_LABEL % int(hyriv))


def check_name_table():
    """v4: NAME_UNNAMED and NAME_SOURCE of this script against the shared naming table (code/p2_mouth_names.py); returns the record
    of p2_mouth_names.check_literals (ok, labels_equal, sources_equal, differing, table, sha256)."""
    rec = MN.check_literals(NAME_UNNAMED, NAME_SOURCE, NAME_TABLE)
    rec["table"] = fwd(rec["table"])
    return rec


def set_layout(n):
    """v3: geometry of n packed panels (module globals PW, H_CM, NCOLS, NROWS): one row of n panels for n <= MAX_COLS, else two rows
    of ceil(n / 2); panel width from the full width, at most PW_MAX; the figure height from the rows and the header stack."""
    global PW, H_CM, NCOLS, NROWS
    if n < 1 or n > 2 * MAX_COLS:
        raise ValueError("%d headline rivers: the layout holds 1 to %d" % (n, 2 * MAX_COLS))
    NCOLS = n if n <= MAX_COLS else int(np.ceil(n / 2.0))
    NROWS = int(np.ceil(n / float(NCOLS)))
    PW = min(PW_MAX, (W_CM - X0 - X_RIGHT - (NCOLS - 1) * GAP) / NCOLS)
    H_CM = Y0 + NROWS * PH + (NROWS - 1) * ROW_GAP + HEAD_STACK
    return dict(n=n, ncols=NCOLS, nrows=NROWS, pw_cm=round(PW, 4), ph_cm=PH, height_cm=round(H_CM, 4), gap_cm=GAP, row_gap_cm=ROW_GAP)


def slot_xy(key):
    """Lower left corner (cm) of the panel at grid position key = (row, column); row 0 at the top."""
    rr, cc = key
    return X0 + cc * (PW + GAP), Y0 + (NROWS - 1 - rr) * (PH + ROW_GAP)


def fmt_T(v):
    """Return period text in years: 'not defined' (NaN), 'not bounded' (inf), one decimal below 10, whole numbers above."""
    v = float(v)
    if np.isnan(v):
        return "not defined"
    if np.isinf(v):
        return "not bounded"
    if v < 10.0:
        return "%.1f" % v
    return FI.fmt_thousands(v)


def fmt_q(v, pos=None):
    """Discharge tick text: thousands separators, no trailing zeros below 1."""
    v = float(v)
    if v >= 1.0:
        return FI.fmt_thousands(v)
    return ("%g" % v).replace("-", "\u2212")


def fmt_h(v, pos=None):
    s = "%g" % round(float(v), 4)
    return "0" if s in ("0", "-0") else s.replace("-", "\u2212")


def cm_to_fig(x_cm, y_cm):
    return x_cm / W_CM, y_cm / H_CM


# ------------------------------------------------------------------------------------------------ input guard (batch 2)
def guard_inputs(paths, synthetic):
    """Batch 2 input guard: refuses cache/p2_p2_*, cache/p2_p3_* and logs/realrun_* by file name; in synthetic mode every input must
    lie inside bench/, in real mode none may lie inside bench/ or the scratch folder. Returns the list of paths."""
    out = []
    for p in ([paths] if isinstance(paths, str) else list(paths)):
        b = os.path.basename(str(p)).lower()
        if b.startswith(FORBIDDEN_PREFIXES):
            raise ValueError("input not allowed (P2 or P3 checkpoint, or a log of the running computation): %s" % p)
        if synthetic and not inside(p, C.BENCH):
            raise ValueError("synthetic mode reads bench/ only, not %s" % p)
        if not synthetic and (inside(p, C.BENCH) or inside(p, C.SCRATCH)):
            raise ValueError("real mode refuses a bench or scratch input: %s" % p)
        out.append(str(p))
    return out


@contextlib.contextmanager
def batch2_guard(synthetic, own_outputs=()):
    """Replace FI.assert_allowed_inputs (batch 1: refuses every file name with 'jrp', 'copula', 'null' ...) by guard_inputs for the
    duration of FI.write_values or FI.write_notes, in this process only; the style module is not edited. own_outputs: files this run
    wrote itself (the values table that write_notes lists beside the inputs), which pass unchecked."""
    saved = FI.assert_allowed_inputs
    own = {norm(p) for p in own_outputs}

    def guard(paths):
        lst = [paths] if isinstance(paths, str) else list(paths)
        guard_inputs([p for p in lst if norm(p) not in own], synthetic)
        return [str(p) for p in lst]

    FI.assert_allowed_inputs = guard
    try:
        yield
    finally:
        FI.assert_allowed_inputs = saved


# ------------------------------------------------------------------------------------------------ inputs and refusal
class Refused(Exception):
    pass


def table_candidates(root, rx):
    """Tables of root matching rx (base name or its _rN copies) with a _meta.json beside them whose 'table' names them; sorted by
    modification time (newest last). Metas that cannot be read are skipped."""
    out = []
    if not os.path.isdir(root):
        return out
    for fn in os.listdir(root):
        if not rx.match(fn):
            continue
        csv = root + "/" + fn
        mp = csv[:-4] + "_meta.json"
        if not os.path.exists(mp):
            continue
        try:
            with open(mp, encoding="utf-8") as f:
                m = json.load(f)
        except (OSError, ValueError):
            continue
        if m.get("table", fn) != fn:
            continue
        out.append(dict(csv=csv, meta_path=mp, meta=m, mtime=os.path.getmtime(csv)))
    return sorted(out, key=lambda c: c["mtime"])


def run_start(m):
    """Start of the driver run of a table meta: created (stamped per table by runner.base_meta) minus runtime_s (seconds since the run
    start at that moment); created alone when runtime_s is missing. Epoch seconds or None."""
    try:
        t = time.mktime(time.strptime(str(m.get("created")), "%Y-%m-%d %H:%M:%S"))
    except (TypeError, ValueError):
        return None
    try:
        return t - float(m.get("runtime_s"))
    except (TypeError, ValueError):
        return t


def same_run(m1, m2, tol_s=5.0):
    """True when two table metas come from one run of the driver: same script, version and arguments, and run starts within tol_s."""
    if m1.get("script") != m2.get("script") or m1.get("version") != m2.get("version") or m1.get("arguments") != m2.get("arguments"):
        return False
    a, b = run_start(m1), run_start(m2)
    return a is not None and b is not None and abs(a - b) <= tol_s


def resolve_inputs(a):
    """Paths of every input and the checks of the mode, before anything is written. Raises Refused with the reason."""
    synthetic = bool(a.synthetic)
    if synthetic:
        root = a.root if a.root else BENCH_P3
        if not inside(root, C.BENCH):
            raise Refused("synthetic mode reads a bench folder under %s, not %s" % (fwd(C.BENCH), fwd(root)))
    else:
        root = a.root if a.root else C.TABLES
        if inside(root, C.BENCH) or inside(root, C.SCRATCH):
            raise Refused("real mode reads the real P3 tables; %s is a bench or scratch folder (use --synthetic)" % fwd(root))
    root = fwd(os.path.abspath(root))
    if a.cache:
        cache = fwd(os.path.abspath(a.cache))
    elif norm(root) == norm(C.TABLES):
        cache = fwd(C.CACHE)
    else:
        cache = root + "/cache"
    P = dict(root=root, cache=cache)
    # the P3 tables: the newest p2_jrp_v1(_rN).csv whose meta names it (driver 80 writes through p2_config.fresh, so a repeated P3 run
    # gives _r2, _r3 ...), and the copula table of the same run (same_run: script, version, arguments and run start)
    jc, cc = table_candidates(root, JRP_RE), table_candidates(root, COP_RE)
    P["jrp_candidates"] = [fwd(c["csv"]) for c in jc]
    P["copula_candidates"] = [fwd(c["csv"]) for c in cc]
    if not jc:
        raise Refused("%s P3 input table missing: no %s (or _rN copy) with its _meta.json naming it in %s" % (
            "synthetic" if synthetic else "real", JRP_CSV, fwd(root)))
    pick = jc[-1]
    P["jrp"], P["jrp_meta"], meta = pick["csv"], pick["meta_path"], pick["meta"]
    same = [c for c in cc if same_run(c["meta"], meta)]
    if not same:
        raise Refused("%s P3 input table missing: no %s (or _rN copy) of the run of %s (created %s, same script, version, arguments "
                      "and run start) in %s" % ("synthetic" if synthetic else "real", COP_CSV, os.path.basename(P["jrp"]),
                                                meta.get("created"), fwd(root)))
    P["copula"] = same[-1]["csv"]
    if fwd(meta.get("script", "")) != DRIVER:
        raise Refused("%s was not written by %s (script %r)" % (fwd(P["jrp"]), DRIVER, meta.get("script")))
    if synthetic and meta.get("synthetic_input") is not True:
        raise Refused("synthetic mode needs a synthetic bench table; %s records synthetic_input %r" % (fwd(P["jrp"]), meta.get("synthetic_input")))
    if not synthetic and meta.get("synthetic_input") is not False:
        raise Refused("real mode needs a real P3 table; %s records synthetic_input %r" % (fwd(P["jrp"]), meta.get("synthetic_input")))
    # isolines: the newest p2_jrp_isolines_S00_v1(_rN).npz written during the run of the table (driver 80 writes it shortly before the
    # tables): no later than the table and no earlier than the table time minus the run time of the meta and 60 s
    t_csv = os.path.getmtime(P["jrp"])
    try:
        t_start = t_csv - float(meta.get("runtime_s")) - 60.0
    except (TypeError, ValueError):
        t_start = -np.inf
    cands = []
    if os.path.isdir(cache):
        for fn in os.listdir(cache):
            if ISO_RE.match(fn):
                p = cache + "/" + fn
                cands.append((os.path.getmtime(p), p))
    ok = sorted([c for c in cands if t_start <= c[0] <= t_csv + 5.0])
    if not ok:
        raise Refused("isolines file p2_jrp_isolines_%s_v1*.npz of the run of %s not found in %s" % (CONFIG, os.path.basename(P["jrp"]), cache))
    P["isolines"] = ok[-1][1]
    P["isolines_candidates"] = [fwd(p) for _, p in sorted(cands)]
    # series of the P3 run (optional: the observed pairs are drawn when it is available and matches the meta)
    ser = a.series or (meta.get("arguments") or {}).get("series")
    P["series"] = fwd(os.path.abspath(ser)) if ser else None
    P["series_sha_meta"] = ((meta.get("inputs") or {}).get("series") or {}).get("sha256")
    guard_inputs([P["jrp"], P["jrp_meta"], P["copula"], P["isolines"]] + ([P["series"]] if P["series"] else []), synthetic)
    return P, meta


def read_tables(P, meta, log):
    jrp = pd.read_csv(P["jrp"])
    cop = pd.read_csv(P["copula"])
    pairs = meta.get("pairs") or []
    pair = pairs[0] if pairs else "Q_TWLd"
    if pair != "Q_TWLd":
        log("primary pair of the P3 run is %s (not Q_TWLd); the level variable of the y axis follows it" % pair)
    j = jrp[(jrp["config_id"] == CONFIG) & (jrp["pair"] == pair)].copy()
    c = cop[(cop["config_id"] == CONFIG) & (cop["pair"] == pair)].copy()
    if j.empty:
        raise ValueError("no row of configuration %s and pair %s in %s" % (CONFIG, pair, P["jrp"]))
    for col in ("hyriv", "headline"):
        j[col] = pd.to_numeric(j[col], errors="coerce").astype("Int64")
    c["hyriv"] = pd.to_numeric(c["hyriv"], errors="coerce").astype("Int64")
    log("tables: %s rows of %s (configuration %s, pair %s: %s rows), %s rows of %s (%s rows); levels %s; candidates %s and %s" % (
        FI.fmt_thousands(len(jrp)), os.path.basename(P["jrp"]), CONFIG, pair, FI.fmt_thousands(len(j)), FI.fmt_thousands(len(cop)),
        os.path.basename(P["copula"]), FI.fmt_thousands(len(c)), sorted(set(j["level"])), P["jrp_candidates"], P["copula_candidates"]))
    return j, c, pair


def row_of(j, hy, sample, level):
    r = j[(j["hyriv"] == hy) & (j["sample"] == sample) & (j["level"] == level)]
    if len(r) != 1:
        raise ValueError("expected one row for mouth %d, sample %s, level %s, found %d" % (hy, sample, level, len(r)))
    return r.iloc[0]


def headline_layout(j, c, meta, log):
    """The headline rivers from the table flag, ordered per sea by upland area (largest first), with the three checks of the header."""
    mouths = j.drop_duplicates("hyriv")[["hyriv", "river_basin_name", "sea", "upland_km2", "mouth_set", "headline"]].copy()
    mouths["upland_km2"] = pd.to_numeric(mouths["upland_km2"], errors="coerce")
    head = mouths[mouths["headline"] == 1]
    order = []
    slots = {}
    n_by_sea = {s: int((mouths["sea"] == s).sum()) for s in SEAS}
    for s in SEAS:
        hs = head[head["sea"] == s].sort_values("upland_km2", ascending=False)
        if len(hs) > 2:
            raise ValueError("%d headline rivers in the %s (the rule of driver 80 takes two per sea)" % (len(hs), s))
        for k, (_, r) in enumerate(hs.iterrows()):
            order.append(int(r["hyriv"]))
    # v3: packed grid in reading order (no empty slot); set_layout fixes the number of columns and rows
    if order:
        set_layout(len(order))
        slots = {(i // NCOLS, i % NCOLS): hy for i, hy in enumerate(order)}
    other = sorted(set(head["sea"]) - set(SEAS))
    if other:
        raise ValueError("headline rivers in seas outside %s: %s" % (SEAS, other))
    # the order checks use the sea order of the code (p2lib.jrp.headline_rivers, read from its signature), not the column order of
    # the figure (FI.SEA_ORDER puts the Sea of Marmara second, the code puts it last)
    try:
        import inspect
        code_seas = tuple(inspect.signature(J.headline_rivers).parameters["seas"].default)
    except Exception:
        code_seas = ("Black Sea", "Aegean", "Mediterranean", "Marmara")
    order_code = []
    for s in code_seas:
        order_code += [int(h) for h in head[head["sea"] == s].sort_values("upland_km2", ascending=False)["hyriv"]]
    order_code += [h for h in order if h not in order_code]
    checks = {"code_sea_order": list(code_seas), "order_code_sea_order": order_code}
    mh = [int(h) for h in (meta.get("headline_rivers") or [])]
    checks["meta_set_equal"] = sorted(mh) == sorted(order)
    checks["meta_order_equal"] = mh == order_code
    # p2lib.jrp.headline_rivers on the table rows (the function driver 80 calls in headline_mask)
    rows = []
    for _, m in mouths.iterrows():
        hy = int(m["hyriv"])
        try:
            comb = row_of(j, hy, "combined", LEVEL_PAIR)
            rsh = row_of(j, hy, "S_H", LEVEL_PAIR)
            rsq = row_of(j, hy, "S_Q", LEVEL_PAIR)
        except ValueError:
            continue
        cs = c[(c["hyriv"] == hy) & (c["sample"] == "S_H")]
        adm = float(cs["admissible"].iloc[0]) if len(cs) == 1 else np.nan
        nsh = 0 if not np.isfinite(float(rsh["n_sample"])) else int(rsh["n_sample"])
        nsq = 0 if not np.isfinite(float(rsq["n_sample"])) else int(rsq["n_sample"])
        rows.append({"hyriv": hy, "sea": str(m["sea"]), "upland_km2": float(m["upland_km2"]), "admissible": adm,
                     "extrapolation_flag": float(comb["extrapolation_flag"]), "gof_flag": bool(int(comb["gof_flag"])), "n_SH": nsh,
                     "n_SQ": nsq, "set_a": int(str(m["mouth_set"]) == "set_a")})
    try:
        rule = [int(h) for h in J.headline_rivers(rows, n_per_sea=2)]
        checks["rule_rerun"] = rule
        checks["rule_rerun_equal"] = rule == order_code
    except Exception as exc:                          # the check never blocks the figure; the table flag is the code's choice
        checks["rule_rerun"] = "not run: %s" % type(exc).__name__
        checks["rule_rerun_equal"] = None
    # v3: per-sea audit of the rule on the same rows (criteria as in p2lib.jrp.headline_rivers, with its _truthy defaults)
    checks["audit"] = rule_audit(rows, n_by_sea, code_seas)
    sel = [h for s in code_seas for h in checks["audit"][s]["selected"]] if all(s in checks["audit"] for s in code_seas) else None
    checks["audit_selected_equal"] = sel == order_code
    log("headline rule audit per sea (set-A mouths with all three rows at the 1-year pair): %s; selected %s: equal to the table flag %s" % (
        "; ".join("%s %s" % (s, audit_text(checks["audit"][s])) for s in SEAS if s in checks["audit"]), sel, checks["audit_selected_equal"]))
    if not checks["audit_selected_equal"]:
        raise AssertionError("the audit of the headline rule selects %s, the table flag %s" % (sel, order_code))
    log("headline rivers (table flag, largest upland area first per sea): figure column order %s, code sea order %s %s; meta "
        "headline_rivers %s: set equal %s, order equal %s; p2lib.jrp.headline_rivers on the table rows %s: equal %s" % (
            order, list(code_seas), order_code, mh, checks["meta_set_equal"], checks["meta_order_equal"], checks["rule_rerun"],
            checks["rule_rerun_equal"]))
    if not checks["meta_set_equal"]:
        raise AssertionError("the headline flag of the table differs from meta headline_rivers: %s against %s" % (order, mh))
    return mouths, slots, order, n_by_sea, checks


def rule_audit(rows, n_by_sea, seas):
    """Per sea: mouths in the table, mouths with the rows of the rule, and the number failing each criterion of p2lib.jrp.headline_rivers
    (a mouth can fail several): not set A, no admissible S_H copula, extrapolation flag of the combined row at the 1-year pair,
    goodness-of-fit flag (Benjamini-Hochberg over mouths of the S_H multiplier test), n < MIN_SAMPLE in S_H or S_Q; the passing
    mouths by upland area (largest first) and the n_per_sea = 2 selected. Criteria and defaults as in the code (J._truthy)."""
    tr = getattr(J, "_truthy")
    nmin = int(getattr(J, "MIN_SAMPLE", 30))
    out = {}
    for s in set(seas) | set(SEAS):
        rs = [r for r in rows if r["sea"] == s]
        f = dict(not_set_a=[r["hyriv"] for r in rs if not tr(r.get("set_a"), True)],
                 not_admissible=[r["hyriv"] for r in rs if not tr(r.get("admissible"), False)],
                 extrapolation_flag=[r["hyriv"] for r in rs if tr(r.get("extrapolation_flag"), True)],
                 gof_flag=[r["hyriv"] for r in rs if tr(r.get("gof_flag"), False)],
                 n_below_min=[r["hyriv"] for r in rs if int(r.get("n_SH", 0)) < nmin or int(r.get("n_SQ", 0)) < nmin])
        bad = set().union(*[set(v) for v in f.values()])
        ok = sorted([r for r in rs if r["hyriv"] not in bad and np.isfinite(float(r["upland_km2"]))], key=lambda r: -float(r["upland_km2"]))
        out[s] = dict(n_mouths=int(n_by_sea.get(s, 0)), n_rows=len(rs), fails={k: len(v) for k, v in f.items()},
                      fail_ids={k: [int(h) for h in v] for k, v in f.items()}, n_pass=len(ok),
                      passing=[int(r["hyriv"]) for r in ok], selected=[int(r["hyriv"]) for r in ok[:2]], n_min=nmin)
    return out


def audit_text(a):
    f = a["fails"]
    return ("%d mouths (%d with the rows of the rule): %d without an admissible S_H copula, %d with the extrapolation flag, %d with the "
            "goodness-of-fit flag, %d with n below %d, %d not in set A; %d pass%s" % (
                a["n_mouths"], a["n_rows"], f["not_admissible"], f["extrapolation_flag"], f["gof_flag"], f["n_below_min"], a["n_min"],
                f["not_set_a"], a["n_pass"], (" (%s)" % ", ".join(IDENT_LABEL % h for h in a["passing"])) if a["passing"] else ""))


def load_isolines(path, order, log):
    iso, missing = {}, []
    with np.load(path, allow_pickle=False) as z:
        keys = set(z.files)
        hy_npz = sorted({int(k.split("_")[0][1:]) for k in keys})
        for hy in order:
            d = {}
            for T in T_ISO:
                kq, kh = "h%d_T%d_q" % (hy, T), "h%d_T%d_h" % (hy, T)
                if kq in keys and kh in keys:
                    q, h = np.asarray(z[kq], float), np.asarray(z[kh], float)
                    if q.size and q.size == h.size:
                        d[T] = (q, h)
            if len(d) == len(T_ISO):
                iso[hy] = d
            else:
                missing.append(hy)
    extra = sorted(set(hy_npz) - set(order))
    log("isolines %s: mouths in the file %s; drawn for %d of %d headline rivers%s%s" % (
        fwd(path), hy_npz, len(iso), len(order), ("; missing %s" % missing) if missing else "", ("; not headline %s" % extra) if extra else ""))
    return iso, missing, hy_npz


# ------------------------------------------------------------------------------------------------ observed pairs (p2lib)
def import_library(item_log):
    """Import p2lib with every p2lib logger routed to the item log (script 91 practice), after the numba cache of this script is set."""
    global R, J, MC, CJ
    assert "p2lib.runner" not in sys.modules, "p2lib imported before the logger was routed"
    os.environ.setdefault("NUMBA_CACHE_DIR", C.TOOL_CACHE_ROOT + "/numba_cache_ijc_fig09")
    os.makedirs(os.environ["NUMBA_CACHE_DIR"], exist_ok=True)
    routed = []
    orig = C.logger

    def routed_logger(logfile):
        base = os.path.basename(str(logfile))
        if base.startswith("p2lib_"):
            def lg(msg, _b=base):
                routed.append(_b)
                item_log("[%s, routed] %s" % (_b, msg))
            return lg
        return orig(logfile)

    C.logger = routed_logger
    from p2lib import runner as _R    # noqa: E402
    from p2lib import jrp as _J       # noqa: E402
    from p2lib import marginals_copulas as _MC    # noqa: E402
    from p2lib import common_jrp as _CJ           # noqa: E402
    R, J, MC, CJ = _R, _J, _MC, _CJ
    return routed


def observed_pairs(P, meta, order, j, synthetic, log):
    """S_H of the primary pair at each headline river, rebuilt with p2lib.runner.load_series(phase P3) and p3_build_samples on the
    series of the P3 run. Returns ({hyriv: (Q_win, H)}, {hyriv: SampleSet}, facts)."""
    facts = dict(series=P["series"], available=False, reason="", per_mouth={})
    ser = P["series"]
    if not ser or not os.path.exists(ser):
        facts["reason"] = "series of the P3 run not found (%s)" % ser
        log("observed pairs not drawn: %s" % facts["reason"])
        return {}, {}, facts
    sha = sha256_file(ser)
    facts["sha256"] = sha
    if P["series_sha_meta"] and sha != P["series_sha_meta"]:
        facts["reason"] = "SHA-256 of %s differs from the meta of %s" % (ser, os.path.basename(P["jrp"]))
        log("observed pairs not drawn: %s" % facts["reason"])
        return {}, {}, facts
    cfg = R.PRIMARY
    assert cfg.config_id == CONFIG and cfg.rp_pair == "Q_TWLd" and cfg.window == "W1" and cfg.p == 0.95, "primary configuration changed"
    if not synthetic:
        gate = R.gate_real_data(ser, paper1_submitted=PAPER1_SUBMITTED, out_root=C.TABLES, script=SCRIPT, logf=log)
        facts["gate"] = str(gate)
    S = R.load_series(ser, cfg, phase="P3")
    var = cfg.rp_pair.split("_", 1)[1]
    hy_all = np.asarray(S.mouths["hyriv"], np.int64)
    out, smps = {}, {}
    for hy in order:
        ix = np.flatnonzero(hy_all == hy)
        if ix.size != 1:
            facts["per_mouth"][hy] = "not in the series of configuration %s" % CONFIG
            continue
        i = int(ix[0])
        smp = R.p3_build_samples(S.Q[:, i], S.H[var][:, i], S.cal, cfg)
        n_tab = float(row_of(j, hy, SAMPLE, LEVEL_PAIR)["n_sample"])
        if not np.isfinite(n_tab) or int(n_tab) != smp.SH.shape[0]:
            facts["per_mouth"][hy] = "sample size %d differs from n_sample %s of the table: not drawn" % (smp.SH.shape[0], n_tab)
            continue
        out[hy] = (np.asarray(smp.SH[:, 0], float), np.asarray(smp.SH[:, 1], float))
        smps[hy] = smp
        facts["per_mouth"][hy] = "n %d, lambda_s %.4f per water year, u_Q %.4g, u_H %.4g, one-to-one joint events %d" % (
            smp.SH.shape[0], smp.lam_SH, smp.uQ, smp.uH, 0 if smp.pairs is None else int(np.asarray(smp.pairs).shape[0]))
    facts["available"] = bool(out)
    facts["n_water_years"] = int(S.cal.ny)
    facts["n_days"] = int(S.Q.shape[0])
    log("observed pairs of %s rebuilt at %d of %d headline rivers (%s water years): %s" % (
        SAMPLE, len(out), len(order), facts["n_water_years"], "; ".join("%d: %s" % (k, v) for k, v in facts["per_mouth"].items())))
    return out, smps, facts


# ------------------------------------------------------------------------------------------------ isolines: rebuilt fit, dense curve
class SwappedCopula:
    """The copula of (V, U) for a family of (U, V): cdf and survival with the two arguments exchanged. p2lib.jrp.isolines on a fit with
    this family and the two marginals exchanged solves the same equation lam_s P_s(U > u, V > v) = 1/T with u as the free variable,
    which resolves the part of the curve where u changes fast at almost constant v (the u = eps end)."""

    def __init__(self, fam):
        self.fam = fam
        self.name = "%s (U and V exchanged)" % getattr(fam, "name", "copula")

    def cdf(self, theta, u, v):
        return self.fam.cdf(theta, v, u)

    def survival(self, theta, u, v):
        return self.fam.survival(theta, v, u)


def rebuild_fit(j, hy, smp):
    """The S_H fit of driver 80 at mouth hy as a common_jrp.PairFitLite: the family object of p2lib.marginals_copulas with the table
    parameter (theta, and theta2 for the Student t), the semi-parametric sample marginals of fit_pair (Q in the mixed form over the
    marginal GPD of Q, H truncated at the dependence threshold u_H of the SampleSet over the marginal GPD of TWLd; the marginal
    parameters uQ, sigma_Q, xi_Q, uH, sigma_H, xi_H of the table) and lam_s of the table. Returns (fit, lam_s, facts)."""
    r = row_of(j, hy, SAMPLE, LEVEL_PAIR)
    fam = str(r["family"])
    if fam in ("", "none", "nan", "independence"):
        raise ValueError("no copula family in S_H (%s)" % fam)
    th = [float(r["theta"])]
    if fam == "student_t":
        th.append(float(r["theta2"]))
    if not np.all(np.isfinite(th)):
        raise ValueError("copula parameter not finite: %s" % th)
    mQ = CJ.MarginalLite(float(r["uQ"]), float(r["sigma_Q"]), float(r["xi_Q"]), float(r["lambda_Q"]))
    mH = CJ.MarginalLite(float(r["uH"]), float(r["sigma_H"]), float(r["xi_H"]), float(r["lambda_H"]))
    X = np.asarray(smp.SH, float)
    X = X[np.all(np.isfinite(X), axis=1)]
    FQ = MC.semi_parametric_cdf(X[:, 0], mQ, None)
    uH_dep = float(smp.uH) if np.isfinite(float(smp.uH)) else None
    FH = MC.semi_parametric_cdf(X[:, 1], mH, uH_dep)
    lam = float(r["lambda_s"])
    fit = CJ.PairFitLite(family=MC.family(fam), theta=np.asarray(th, float), lam=lam, F_Q=FQ, F_H=FH, values=X, n=int(X.shape[0]))
    return fit, lam, dict(family=fam, theta=th, n=int(X.shape[0]), lam_s=lam, F_Q_mode=FQ.mode, F_H_mode=FH.mode)


def dense_isolines(fit, lam):
    """Both branches of each isoline with p2lib.jrp.isolines unchanged: v on N_DENSE points (the call of driver 80 with a larger n) and
    u on N_DENSE points (the same call on the fit with U and V exchanged), merged in the order of increasing v. Returns {T: dict(q, h,
    u, v)}."""
    A = J.isolines(fit, None, T_list=T_ISO, n=N_DENSE, record_years="W1", lam=lam)
    sw = CJ.PairFitLite(family=SwappedCopula(fit.family), theta=fit.theta, lam=lam, F_Q=fit.F_H, F_H=fit.F_Q,
                        values=None if fit.values is None else np.asarray(fit.values)[:, ::-1], n=fit.n)
    B = J.isolines(sw, None, T_list=T_ISO, n=N_DENSE, record_years="W1", lam=lam)
    out = {}
    for T in T_ISO:
        a, b = A[float(T)], B[float(T)]
        # u-branch points whose v came out at the lower end of the bisection bracket (v = eps: u above the value the v-branch finds
        # at v = eps, outside the domain of driver 80) are not on the curve and are dropped
        kb = b["u"] > float(a["v"][0]) + 1e-12
        u = np.r_[a["u"], b["v"][kb]]
        v = np.r_[a["v"], b["u"][kb]]
        q = np.r_[a["q"], b["h"][kb]]
        h = np.r_[a["h"], b["q"][kb]]
        o = np.lexsort((-u, v))                        # increasing v, then decreasing u
        u, v, q, h = u[o], v[o], q[o], h[o]
        keep = np.r_[True, (np.diff(u) != 0.0) | (np.diff(v) != 0.0)]
        out[T] = dict(q=q[keep], h=h[keep], u=u[keep], v=v[keep], monotone=bool(np.all(np.diff(u[keep]) <= 1e-12)))
    return out


def joint_support(smp, q, h, T):
    """n_and (p2lib.jrp.and_event_count of the one-to-one joint events of the SampleSet above (q, h)) and the spec 4.6 flag of the code
    (p2lib.jrp.extrapolation_flag(T, 'W1', n_and)) at every point of a curve."""
    n = np.array([J.and_event_count(smp.pairs, float(qq), float(hh), Q=smp.Q_series, H=smp.H_series) for qq, hh in zip(q, h)], np.int64)
    f = np.array([bool(J.extrapolation_flag(float(T), "W1", int(k))) for k in n])
    return n, f


def rebuild_isolines(j, order, iso_stored, smps, log):
    """Per headline river: the rebuilt S_H fit checked against the stored isolines of driver 80 (100 points per curve), the dense curves
    and the joint support along them. A mouth whose fit cannot be rebuilt or does not reproduce the stored points within VERIFY_RTOL
    keeps the stored points (no extrapolation split). Returns ({hyriv: {T: dict}}, facts)."""
    out, facts = {}, {}
    for hy in order:
        st = iso_stored.get(hy)
        if st is None:
            facts[hy] = dict(status="no stored isolines")
            continue
        smp = smps.get(hy)
        if smp is None:
            facts[hy] = dict(status="stored points drawn: sample S_H not rebuilt")
            out[hy] = {T: dict(q=st[T][0], h=st[T][1], n_and=None, flag=None, source="stored") for T in T_ISO}
            continue
        try:
            fit, lam, ff = rebuild_fit(j, hy, smp)
            ref = J.isolines(fit, None, T_list=T_ISO, n=N_ISO_DRIVER, record_years="W1", lam=lam)
            dev = {}
            for T in T_ISO:
                q0, h0 = st[T]
                q1, h1 = ref[float(T)]["q"], ref[float(T)]["h"]
                if q0.size != q1.size:
                    raise ValueError("stored isoline T = %d has %d points, not %d" % (T, q0.size, q1.size))
                dev[T] = float(max(np.max(np.abs(q1 - q0) / np.maximum(np.abs(q0), 1e-12)),
                                   np.max(np.abs(h1 - h0) / np.maximum(np.abs(h0), 1e-12))))
            ff["max_rel_dev_stored"] = dev
            if max(dev.values()) > VERIFY_RTOL:
                raise ValueError("rebuilt fit deviates from the stored isolines by %s" % dev)
            dn = dense_isolines(fit, lam)
            cur = {}
            for T in T_ISO:
                d = dn[T]
                n_and, flag = joint_support(smp, d["q"], d["h"], T)
                ns, fs = joint_support(smp, st[T][0], st[T][1], T)
                cur[T] = dict(q=d["q"], h=d["h"], u=d["u"], v=d["v"], n_and=n_and, flag=flag, monotone=d["monotone"], source="dense",
                              stored_n_and=ns, stored_flag=fs)
                ff["T%d" % T] = dict(n_points=int(d["q"].size), monotone=d["monotone"], share_flagged=float(np.mean(flag)),
                                     share_flagged_stored=float(np.mean(fs)), n_and_max=int(n_and.max()) if n_and.size else 0)
            # largest single step of the stored polyline and of the dense curve (share of the curve length in the normalised
            # log q, h square of the curve's own extent)
            for T in T_ISO:
                ff["T%d" % T]["largest_step_share_stored"] = largest_step_share(st[T][0], st[T][1])
                ff["T%d" % T]["largest_step_share_dense"] = largest_step_share(cur[T]["q"], cur[T]["h"])
            # joint-support count of this script against n_and_events of the table at the evaluation pairs of S_H
            agree, tot, diffs = 0, 0, []
            for lev in ("1yr", "10yr", "50yr"):
                try:
                    rr_ = row_of(j, hy, SAMPLE, lev)
                except ValueError:
                    continue
                if not np.isfinite(float(rr_["n_and_events"])):
                    continue
                mine = J.and_event_count(smp.pairs, float(rr_["q_level"]), float(rr_["h_level"]), Q=smp.Q_series, H=smp.H_series)
                tot += 1
                agree += int(mine == int(rr_["n_and_events"]))
                if mine != int(rr_["n_and_events"]):
                    diffs.append("%s %d against %d" % (lev, mine, int(rr_["n_and_events"])))
            ff["support_check"] = "equal at %d of %d pairs%s" % (agree, tot, (" (" + ", ".join(diffs) + ")") if diffs else "")
            ff["status"] = "dense"
            out[hy] = cur
            facts[hy] = ff
        except Exception as exc:
            facts[hy] = dict(status="stored points drawn: %s: %s" % (type(exc).__name__, exc))
            out[hy] = {T: dict(q=st[T][0], h=st[T][1], n_and=None, flag=None, source="stored") for T in T_ISO}
    log("isolines: %s" % "; ".join("%d %s" % (hy, fmt_iso_facts(f)) for hy, f in facts.items()))
    return out, facts


def largest_step_share(q, h):
    """Largest single segment of a polyline as a share of its length, in the square spanned by the curve (log10 q and h scaled to 0..1)."""
    q, h = np.asarray(q, float), np.asarray(h, float)
    ok = np.isfinite(q) & np.isfinite(h) & (q > 0)
    x, y = np.log10(q[ok]), h[ok]
    if x.size < 2:
        return np.nan
    sx, sy = max(np.ptp(x), 1e-12), max(np.ptp(y), 1e-12)
    seg = np.hypot(np.diff(x) / sx, np.diff(y) / sy)
    return float(seg.max() / seg.sum()) if seg.sum() > 0 else np.nan


def fmt_iso_facts(f):
    if f.get("status") != "dense":
        return f.get("status", "")
    return "dense (%s, n %d, largest relative deviation from the stored points %s; %s)" % (
        f["family"], f["n"], ", ".join("T%d %.1e" % (T, v) for T, v in f["max_rel_dev_stored"].items()),
        "; ".join("T%d: %d points, flagged share %.2f (stored points %.2f), largest step %.3f (stored %.3f)" % (
            T, f["T%d" % T]["n_points"], f["T%d" % T]["share_flagged"], f["T%d" % T]["share_flagged_stored"],
            f["T%d" % T]["largest_step_share_dense"], f["T%d" % T]["largest_step_share_stored"]) for T in T_ISO))


# ------------------------------------------------------------------------------------------------ panel data
def panel_data(j, mouths, slots, iso, iso_stored, obs, iso_facts=None):
    """Per filled slot: mouth facts, the 1-year pair, T_AND of the three samples, isolines (drawn curves with their joint support, and
    the stored points of driver 80) and observed pairs; letters in reading order."""
    D = {}
    letters = iter("abcdefgh")
    for (rr, cc) in sorted(slots):                    # v3: packed grid, reading order
        hy = slots[(rr, cc)]
        m = mouths[mouths["hyriv"] == hy].iloc[0]
        rsh = row_of(j, hy, SAMPLE, LEVEL_PAIR)
        d = dict(hyriv=hy, sea=str(m["sea"]), river=river_tr(m["river_basin_name"], hy), upland_km2=float(m["upland_km2"]),
                 letter="(%s)" % next(letters), q1=float(rsh["q_level"]), h1=float(rsh["h_level"]),
                 n_sample=float(rsh["n_sample"]), lambda_s=float(rsh["lambda_s"]), family=str(rsh["family"]),
                 family_alt=str(rsh["family_alt"]))
        for s in ("S_H", "S_Q", "combined"):
            r = row_of(j, hy, s, LEVEL_PAIR)
            d["T_AND_" + s] = (float(r["T_AND"]), float(r["T_AND_lo"]), float(r["T_AND_hi"]))
            d["extrap_" + s] = float(r["extrapolation_flag"])
            d["n_and_" + s] = float(r["n_and_events"])
        rc = row_of(j, hy, "combined", LEVEL_PAIR)
        d["A_null"] = (float(rc["A_null"]), float(rc["A_null_lo"]), float(rc["A_null_hi"]))
        d["gof_flag"] = int(rc["gof_flag"])
        for lev in ("10yr", "50yr"):
            try:
                r = row_of(j, hy, SAMPLE, lev)
                d["pair_" + lev] = (float(r["q_level"]), float(r["h_level"]), float(r["T_AND"]), float(r["extrapolation_flag"]),
                                    float(r["n_and_events"]))
            except ValueError:
                d["pair_" + lev] = None
        d["iso"] = iso.get(hy)
        d["iso_stored"] = iso_stored.get(hy)
        d["iso_facts"] = (iso_facts or {}).get(hy)
        d["support_check"] = (d["iso_facts"] or {}).get("support_check", "not checked")
        d["obs"] = obs.get(hy)
        D[(rr, cc)] = d
    return D


def axis_limits(d):
    """x (log) and y limits so that every drawn point, curve and the 1-year pair lie in the data part of the panel: PAD_LEFT_CM and
    PAD_RIGHT_CM on the log axis, PAD_BOTTOM_CM at the bottom and TOP_BAND_CM free at the top for the letter and the T_AND text."""
    qs, hs = [d["q1"]], [d["h1"]]
    if d["iso"] is not None:
        for T in T_ISO:
            qs += list(d["iso"][T]["q"]); hs += list(d["iso"][T]["h"])
    if d["obs"] is not None:
        qs += list(d["obs"][0]); hs += list(d["obs"][1])
    qs, hs = np.asarray(qs, float), np.asarray(hs, float)
    ok = np.isfinite(qs) & np.isfinite(hs) & (qs > 0)
    lq = np.log10(qs[ok])
    q0, q1 = float(lq.min()), float(lq.max())
    if q1 - q0 < 0.3:
        mid = 0.5 * (q0 + q1); q0, q1 = mid - 0.15, mid + 0.15
    per_cm = (q1 - q0) / (PW - PAD_LEFT_CM - PAD_RIGHT_CM)
    xlim = (10 ** (q0 - PAD_LEFT_CM * per_cm), 10 ** (q1 + PAD_RIGHT_CM * per_cm))
    h0, h1 = float(hs[ok].min()), float(hs[ok].max())
    if h1 - h0 < 1e-6:
        h0, h1 = h0 - 0.05, h1 + 0.05
    per_cm_y = (h1 - h0) / (PH - TOP_BAND_CM - PAD_BOTTOM_CM)
    ylim = (h0 - PAD_BOTTOM_CM * per_cm_y, h1 + TOP_BAND_CM * per_cm_y)
    return xlim, ylim, int((~ok).sum()), (h0, h1)


def set_y_ticks(ax, ylim, hdata):
    """Linear ticks at most up to the top of the data part, so that no tick label stands beside the letter and T_AND band."""
    top = hdata[1] + 0.02 * (hdata[1] - hdata[0])
    for nb in (4, 5, 6, 7, 8):                        # at least three labels in the data part (a single tall outlier otherwise
        allt = [float(v) for v in MaxNLocator(nbins=nb, steps=[1, 2, 5, 10]).tick_values(hdata[0], hdata[1])]
        ticks = [v for v in allt if ylim[0] <= v <= top]            # leaves two labels, 0.5 and 1.0)
        if len(ticks) >= 3:
            break
    # one decimal count per panel, the smallest that writes every tick exactly (0.2 steps -> 1, 0.05 steps -> 2, 1 -> 0)
    nd = next((k for k in range(0, 4) if all(abs(round(v, k) - v) < 1e-9 for v in ticks)), 3)
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p, _n=nd: ("%.*f" % (_n, v)).replace("-", "−")))
    return ticks


def set_log_ticks(ax, xlim):
    """Decade ticks with thousands separators; where fewer than two decades lie in view, 1, 2 and 5 times the decades are labelled."""
    lo, hi = np.log10(xlim[0]), np.log10(xlim[1])
    dec = [10.0 ** k for k in range(int(np.floor(lo)), int(np.ceil(hi)) + 1) if xlim[0] <= 10.0 ** k <= xlim[1]]
    if len(dec) >= 2:
        major = dec
    else:
        major = [m * 10.0 ** k for k in range(int(np.floor(lo)) - 1, int(np.ceil(hi)) + 1) for m in (1.0, 2.0, 5.0)
                 if xlim[0] <= m * 10.0 ** k <= xlim[1]]
    ax.xaxis.set_major_locator(FixedLocator(major))
    ax.xaxis.set_major_formatter(FuncFormatter(fmt_q))
    ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 1.0))
    ax.xaxis.set_minor_formatter(NullFormatter())
    return major


def thin_tick_labels(fig, ax, which="x"):
    """Drop every second major tick label where neighbouring labels would touch (gap below 1.5 pt); returns the kept labels."""
    axis = ax.xaxis if which == "x" else ax.yaxis
    for _ in range(3):
        fig.canvas.draw()
        ren = fig.canvas.get_renderer()
        vlo, vhi = sorted(axis.get_view_interval())
        lab = [(t.get_position()[0 if which == "x" else 1], t) for t in axis.get_ticklabels() if t.get_visible() and t.get_text()]
        lab = sorted([(v, t) for v, t in lab if vlo <= v <= vhi], key=lambda vt: vt[0])
        ext = [t.get_window_extent(ren) for _, t in lab]
        touch = any((ext[k + 1].x0 - ext[k].x1 if which == "x" else ext[k + 1].y0 - ext[k].y1) < 1.5 * fig.dpi / 72.0
                    for k in range(len(ext) - 1))
        if not touch:
            return [t.get_text() for _, t in lab]
        locs = [v for v, _ in lab]                    # labelled ticks in view, in order
        keep = set(locs[::2])
        cur = axis.get_major_formatter()
        axis.set_major_formatter(FuncFormatter(lambda v, p, _k=keep, _f=cur: _f(v, p) if any(abs(v - k_) <= 1e-9 * max(1.0, abs(k_)) for k_ in _k) else ""))
    fig.canvas.draw()
    return [t.get_text() for t in axis.get_ticklabels() if t.get_text()]


# ------------------------------------------------------------------------------------------------ drawing
RUN_GAP_ITALIC_PT = 0.25                        # space after an italic run (the overhang of the italic T)
LINE_GAP_PT = 0.2                               # space between the text boxes of the two lines of a panel number


def sym_T(fs_sub=None):
    """Runs of T_AND,S_H: italic T at FS_SYM, subscript 'AND,S' and the second-level subscript 'H' as lowered runs at FS_SUB (7 pt)."""
    fs_sub = FS_SUB if fs_sub is None else fs_sub
    return [("T", FS_SYM, 0.0, True, 0.0), ("AND,S", fs_sub, -SUB_DROP_PT, False, 0.0), ("H", fs_sub, -SUB2_DROP_PT, False, 0.0)]


def sym_SH(fs):
    """Runs of the sample name S_H: upright S at fs and the subscript H as a lowered run at FS_SUB (7 pt)."""
    return [("S", fs, 0.0, False, 0.0), ("H", FS_SUB, -SUB_DROP_PT, False, 0.0)]


def txt(s, fs, gap_pt=0.0):
    return [(s, fs, 0.0, False, gap_pt)]


def place_runs(fig, base, x, y, parts, ha="left", dx_pt=0.0, dy_pt=0.0, color="black", zorder=6, host=None, gid=None):
    """Draw text runs left to right on one baseline (va baseline) at (x, y) of transform base, shifted by (dx_pt, dy_pt) points; each
    part is (text, font size, vertical offset in pt, italic, space before in pt); ha aligns the whole line (left, center, right).
    host: the axes or the figure that owns the texts. Returns (list of Text, total width in pt)."""
    ren = fig.canvas.get_renderer()
    host = fig if host is None else host
    arts, ws = [], []
    for s, fs, dy, it, gap in parts:
        t = host.text(x, y, s, transform=base, fontsize=fs, fontstyle="italic" if it else "normal", ha="left", va="baseline",
                      color=color, zorder=zorder, gid=gid)
        arts.append(t)
        ws.append(t.get_window_extent(ren).width * 72.0 / fig.dpi)
    adv = []
    for k, (s, fs, dy, it, gap) in enumerate(parts):
        adv.append((gap if k > 0 else 0.0))
    total = sum(ws) + sum(adv) + sum(RUN_GAP_ITALIC_PT for k in range(len(parts) - 1) if parts[k][3])
    cur = {"left": 0.0, "center": -0.5 * total, "right": -total}[ha]
    for k, t in enumerate(arts):
        cur += adv[k]
        t.set_transform(offset_copy(base, fig=fig, x=dx_pt + cur, y=dy_pt + parts[k][2], units="points"))
        cur += ws[k] + (RUN_GAP_ITALIC_PT if parts[k][3] and k < len(parts) - 1 else 0.0)
    return arts, total


def union_box_e(fig, arts):
    """Window extent (a Bbox in display pixels) of the union of a list of Text runs."""
    from matplotlib.transforms import Bbox
    ren = fig.canvas.get_renderer()
    return Bbox.union([t.get_window_extent(ren) for t in arts])


def watermark(ax, w_cm=PW, h_cm=PH, yc=0.5):
    """The synthetic-mode watermark, rotated along the panel diagonal (bottom left to top right) at the printed aspect of the axes,
    centred at height yc of the axes (0.5 on data panels; lower on empty frames, whose note stands at the top)."""
    return ax.text(0.5, yc, "SYNTHETIC TEST DATA:\nLAYOUT PREVIEW", transform=ax.transAxes, ha="center", va="center",
                   rotation=float(np.degrees(np.arctan2(h_cm, w_cm))), rotation_mode="anchor", fontsize=WM_PT, fontweight="bold",
                   color=WM_COLOUR, alpha=WM_ALPHA, zorder=20, clip_on=True, linespacing=1.15, multialignment="center", gid="p2_watermark")


def split_runs(flag):
    """Index ranges [i0, i1] (inclusive) of equal flag along a curve; neighbouring ranges share their boundary point so that the
    drawn pieces join."""
    out = []
    if flag is None or len(flag) == 0:
        return out
    i0 = 0
    for i in range(1, len(flag)):
        if flag[i] != flag[i - 1]:
            out.append((i0, i, bool(flag[i0])))
            i0 = i
    out.append((i0, len(flag) - 1, bool(flag[i0])))
    return out


def draw_isoline(ax, cur, T):
    """One isoline: black where the joint support holds, grey (COL_ISO_EXTRAP) where p2lib.jrp.extrapolation_flag is set; the stored
    points in black when no flag was computed. Returns the number of flagged and unflagged pieces."""
    q, h, f = cur["q"], cur["h"], cur.get("flag")
    kw = dict(linestyle=LS_ISO[T], linewidth=LW_ISO[T], zorder=3.0, solid_capstyle="butt", dash_capstyle="butt")
    if f is None:
        ax.plot(q, h, color=COL_ISO, **kw)
        return dict(black=1, grey=0)
    n = dict(black=0, grey=0)
    for i0, i1, fl in split_runs(f):
        if i1 <= i0:
            continue
        ax.plot(q[i0:i1 + 1], h[i0:i1 + 1], color=COL_ISO_EXTRAP if fl else COL_ISO, **kw)
        n["grey" if fl else "black"] += 1
    return n


def fig_line(fig, x0_cm, x1_cm, y_cm, color, ls, lw):
    (a, yf), (b, _) = cm_to_fig(x0_cm, y_cm), cm_to_fig(x1_cm, y_cm)
    fig.add_artist(Line2D([a, b], [yf, yf], transform=fig.transFigure, color=color, linestyle=ls, linewidth=lw, solid_capstyle="butt",
                          dash_capstyle="butt"))


def fig_dot(fig, x_cm, y_cm, ms, face, edge="none", mew=0.0):
    xf, yf = cm_to_fig(x_cm, y_cm)
    fig.add_artist(Line2D([xf], [yf], transform=fig.transFigure, marker="o", markersize=ms, markerfacecolor=face, markeredgecolor=edge,
                          markeredgewidth=mew, linestyle="none"))


def draw_key(fig, any_flagged_number, info, seas_drawn):
    """Key of two short lines drawn as one grid from X_KEY: every glyph KEY_SWATCH_CM wide (the sea markers of the pair wider), the
    text KEY_TEXT_GAP_CM after it, KEY_ENTRY_GAP_CM between entries; texts vertically centred on the glyph line. v3: the line centres
    follow the figure height (KEY_OFF_CM below the top) and the pair marker shows the colours of the seas drawn only."""
    base = fig.transFigure
    cap = 0.716 * FS_KEY                               # Arial cap height (em share) for vertical centring
    info["key_texts"] = []
    sw, g, eg = KEY_SWATCH_CM, KEY_TEXT_GAP_CM, KEY_ENTRY_GAP_CM
    y_key = (H_CM - KEY_OFF_CM[0], H_CM - KEY_OFF_CM[1])
    info["key_y_cm"] = [round(v, 3) for v in y_key]

    def label(x_cm, y_cm, parts):
        xf, yf = cm_to_fig(x_cm, y_cm)
        arts, wpt = place_runs(fig, base, xf, yf, parts, ha="left", dy_pt=-0.5 * cap)
        info["key_texts"].append(arts)
        return x_cm + wpt / 72.0 * 2.54

    # line 1: observed pairs (three grey dots filling the swatch), the pair of 1-year levels (one marker per sea drawn), the panel number
    y = y_key[0]
    x = X_KEY
    for fx, dy in ((0.14, -0.05), (0.50, 0.05), (0.86, -0.02)):
        fig_dot(fig, x + fx * sw, y + dy, 2.2, COL_POINT)
    x = label(x + sw + g, y, txt("Observed pairs, sample ", FS_KEY) + sym_SH(FS_KEY)) + eg
    nm = max(1, len(seas_drawn))
    wm = 0.245 * nm
    for k, s in enumerate(seas_drawn):
        fig_dot(fig, x + wm * (k + 0.5) / nm, y, MS_PAIR * 0.85, FI.sea_colour(s), edge="black", mew=0.5)
    x = label(x + wm + g, y, txt("Pair of 1-year levels", FS_KEY)) + eg
    x = label(x, y, txt("Top right: ", FS_KEY) + sym_T() + txt("of the pair (90 % band)", FS_KEY, gap_pt=1.6))
    info["key_right_cm"] = [x]
    # line 2: the isolines (black: joint support; grey: extrapolation flag) and the band between them
    y = y_key[1]
    x = X_KEY
    fig_line(fig, x, x + sw, y, COL_ISO, LS_ISO[10], LW_ISO[10])
    x = label(x + sw + g, y, sym_T() + txt("= 10 years", FS_KEY, gap_pt=1.6)) + eg
    fig_line(fig, x, x + sw, y, COL_ISO, LS_ISO[50], LW_ISO[50])
    x = label(x + sw + g, y, txt("50 years", FS_KEY)) + eg
    xf0, yf0 = cm_to_fig(x, y - 0.11)
    fig.add_artist(Rectangle((xf0, yf0), sw / W_CM, 0.22 / H_CM, transform=fig.transFigure, facecolor=COL_BAND, edgecolor="none",
                             alpha=BAND_ALPHA))
    x = label(x + sw + g, y, txt("10 to 50 years", FS_KEY)) + eg
    fig_line(fig, x, x + sw, y, COL_ISO_EXTRAP, LS_ISO[10], LW_ISO[10])
    x = label(x + sw + g, y, txt("Extrapolation flag" + (" (grey line or number)" if any_flagged_number else ""), FS_KEY))
    info["key_right_cm"].append(x)


def draw(D, slots, n_by_sea, synthetic, log):
    """v3: one panel per headline river at its packed grid position (slot_xy), each with its own sea header (colour square and sea
    name, Figure 3 practice) and river label above it; one y label per row, one x label, the key above the top row."""
    FI.apply_paper_style()
    fig = FI.new_figure("full", H_CM)
    fig.canvas.draw()
    info = dict(axes={}, letters={}, ttexts={}, ttext_strings={}, titles={}, notes_empty={}, merged_empty=[], watermarks=[], limits={},
                ticks={}, not_drawable={}, pieces={}, flagged_numbers=[], colheads=[], panel_xy_cm={})
    for key in sorted(D):
        x0, y0 = slot_xy(key)
        d = D[key]
        sea = d["sea"]
        ax = FI.add_axes_cm(fig, x0, y0, PW, PH)
        info["axes"][key] = ax
        info["panel_xy_cm"][key] = (round(x0, 3), round(y0, 3))
        xlim, ylim, n_bad, hdata = axis_limits(d)
        info["not_drawable"][key] = n_bad
        ax.set_xscale("log")
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        info["limits"][key] = dict(xlim=xlim, ylim=ylim)
        # band 10 < T_AND,S_H < 50 years between the two isolines
        if d["iso"] is not None:
            c10, c50 = d["iso"][10], d["iso"][50]
            poly = np.vstack([np.column_stack([c10["q"], c10["h"]]), np.column_stack([c50["q"], c50["h"]])[::-1]])
            ax.add_patch(Polygon(poly, closed=True, facecolor=COL_BAND, edgecolor="none", alpha=BAND_ALPHA, zorder=1.0))
        if d["obs"] is not None:
            qo, ho = d["obs"]
            okp = np.isfinite(qo) & np.isfinite(ho) & (qo > 0)
            ax.scatter(qo[okp], ho[okp], s=S_POINT, c=COL_POINT, edgecolors="none", linewidths=0.0, zorder=2.0)
        if d["iso"] is not None:
            info["pieces"][key] = {T: draw_isoline(ax, d["iso"][T], T) for T in T_ISO}
        else:
            ax.text(0.5, 0.5, "Isolines not available", transform=ax.transAxes, ha="center", va="center", fontsize=FI.FS_MIN,
                    color=COL_NOTE, zorder=5)
        ax.plot([d["q1"]], [d["h1"]], marker="o", markersize=MS_PAIR, markerfacecolor=FI.sea_colour(sea), markeredgecolor="black",
                markeredgewidth=0.6, linestyle="none", zorder=4.0)
        # ticks
        info["ticks"][key] = dict(x=set_log_ticks(ax, xlim), y=set_y_ticks(ax, ylim, hdata))
        ax.tick_params(axis="both", which="major", length=2.2, pad=1.6, labelsize=FI.FS_BASE)
        ax.tick_params(axis="x", which="minor", length=1.2)
        FI.box_panel(ax)
        info["letters"][key] = FI.panel_letter(ax, d["letter"])
        # T_AND,S_H of the 1-year pair and its 90 % band, top right; grey when the S_H row carries the extrapolation flag
        T, lo, hi = d["T_AND_" + SAMPLE]
        flagged = bool(np.isfinite(d["extrap_" + SAMPLE]) and int(d["extrap_" + SAMPLE]) == 1)
        col = COL_FLAGGED_TEXT if flagged else "black"
        if flagged:
            info["flagged_numbers"].append(d["letter"])
        base_y1 = -(3.2 + 0.716 * FS_SYM)
        l1, _ = place_runs(fig, ax.transAxes, 1.0, 1.0, sym_T() + txt("%s years" % fmt_T(T), FS_T, gap_pt=2.0), ha="right",
                           dx_pt=-3.0, dy_pt=base_y1, color=col, zorder=6, host=ax)
        # line 2 directly below the text box of line 1 (the lowered runs reach deeper than the baseline suggests)
        l2, _ = place_runs(fig, ax.transAxes, 1.0, 1.0, txt("(%s to %s)" % (fmt_T(lo), fmt_T(hi)), FS_T), ha="right",
                           dx_pt=-3.0, dy_pt=-19.2, color=col, zorder=6, host=ax)
        gap_px = union_box_e(fig, l1).y0 - union_box_e(fig, l2).y1 - LINE_GAP_PT * fig.dpi / 72.0
        if gap_px < 0:
            for t in l2:
                t.set_transform(t.get_transform() + matplotlib.transforms.Affine2D().translate(0.0, gap_px))
        info["ttexts"][key] = (l1, l2)
        info["ttext_strings"][key] = (" ".join(t.get_text() for t in l1), " ".join(t.get_text() for t in l2))
        if synthetic:
            info["watermarks"].append(watermark(ax, PW, PH))
        # river label above the panel
        xf, yf = cm_to_fig(x0, y0 + PH + TITLE_OFF_CM)
        info["titles"][key] = fig.text(xf, yf, d["river"], ha="left", va="bottom", fontsize=FI.FS_BASE)
        # sea header above the river label (colour square and sea name, Figure 3 practice)
        xf, yf = cm_to_fig(x0 + 0.02, y0 + PH + HEAD_OFF_CM - 0.1)
        fig.add_artist(Rectangle((xf, yf), 0.2 / W_CM, 0.2 / H_CM, transform=fig.transFigure, facecolor=FI.sea_colour(sea),
                                 edgecolor="black", linewidth=0.4))
        xf, yf = cm_to_fig(x0 + 0.34, y0 + PH + HEAD_OFF_CM)
        info["colheads"].append(fig.text(xf, yf, FI.sea_display(sea), ha="left", va="center", fontsize=FI.FS_LABEL))
    # axis labels: one y label per row, one x label for the figure (the exponent of m3 s-1 as a raised 7 pt run, no mathtext)
    info["ylabels"] = []
    for rr in range(NROWS):
        xf, yf = cm_to_fig(X_YLABEL, Y0 + (NROWS - 1 - rr) * (PH + ROW_GAP) + 0.5 * PH)
        info["ylabels"].append(fig.text(xf, yf, "Total water level, TWLd (m)", ha="center", va="center", rotation=90, fontsize=FI.FS_LABEL))
    xf, yf = cm_to_fig(X0 + 0.5 * (NCOLS * PW + (NCOLS - 1) * GAP), Y_XLABEL)
    xl, _ = place_runs(fig, fig.transFigure, xf, yf, txt("Discharge, Q (m³ s", FI.FS_LABEL) + [("−1", FS_SUB, SUP_RISE_PT, False, 0.3)]
                       + txt(")", FI.FS_LABEL, gap_pt=0.3), ha="center", dy_pt=-0.5 * 0.716 * FI.FS_LABEL)
    info["xlabel"] = xl
    seas_drawn = [s for s in SEAS if any(D[k]["sea"] == s for k in D)]
    info["seas_drawn"] = seas_drawn
    draw_key(fig, bool(info["flagged_numbers"]), info, seas_drawn)
    FI.outer_frame(fig)
    # tick labels that would touch are thinned (x first; the y locator gives at most a handful of labels)
    for key, ax in info["axes"].items():
        if key in D:
            info["ticks"][key]["x_labels"] = thin_tick_labels(fig, ax, "x")
            info["ticks"][key]["y_labels"] = thin_tick_labels(fig, ax, "y")
    return fig, info


# ------------------------------------------------------------------------------------------------ layout checks
def bbox_cm(fig, e):
    s = 2.54 / fig.dpi
    return (e.x0 * s, e.y0 * s, e.x1 * s, e.y1 * s)


def overlap(a, b, tol=0.0):
    return not (a[2] <= b[0] + tol or b[2] <= a[0] + tol or a[3] <= b[1] + tol or b[3] <= a[1] + tol)


def layout_checks(fig, info, D, log):
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    res = dict(problems=[])
    # 1. every text (not the watermark) inside the inner edge of the outer frame, with FRAME_TEXT_GAP_CM
    inset = (MH.FRAME_LW + 0.4) / 72.0 * 2.54 + FRAME_TEXT_GAP_CM
    texts = [t for t in MH.live_texts(fig) if t.get_gid() != "p2_watermark"]
    worst = 1e9
    for t in texts:
        b = bbox_cm(fig, t.get_window_extent(ren))
        m = min(b[0], b[1], W_CM - b[2], H_CM - b[3])
        worst = min(worst, m)
        if m < inset:
            res["problems"].append("text %r only %.3f cm from the figure edge (limit %.3f cm)" % (t.get_text()[:30], m, inset))
    res["text_edge_min_cm"] = round(worst, 3)
    # 2. no two texts of the key, headers, titles, labels, letters and panel numbers overlap
    named = []
    for k, arts in enumerate(info["key_texts"]):
        named.append(("key text %d" % k, bbox_cm(fig, union_box_e(fig, arts))))
    named += [("colhead %s" % t.get_text(), bbox_cm(fig, t.get_window_extent(ren))) for t in info["colheads"]]
    named += [("xlabel", bbox_cm(fig, union_box_e(fig, info["xlabel"])))]
    named += [("ylabel %d" % k, bbox_cm(fig, t.get_window_extent(ren))) for k, t in enumerate(info["ylabels"])]
    for key, t in info["titles"].items():
        named.append(("title %s" % (key,), bbox_cm(fig, t.get_window_extent(ren))))
    for key, t in info["letters"].items():
        named.append(("letter %s" % (key,), bbox_cm(fig, t.get_bbox_patch().get_window_extent(ren))))
    for key, (t1, t2) in info["ttexts"].items():
        named.append(("T line 1 %s" % (key,), bbox_cm(fig, union_box_e(fig, t1))))
        named.append(("T line 2 %s" % (key,), bbox_cm(fig, union_box_e(fig, t2))))
    for key, t in info["notes_empty"].items():
        named.append(("empty note %s" % (key,), bbox_cm(fig, t.get_window_extent(ren))))
    for key, ax in info["axes"].items():
        tl = [t for t in ax.get_xticklabels() + ax.get_yticklabels() if t.get_visible() and t.get_text()]
        for t in tl:
            lo, hi = (ax.get_xlim() if t in ax.get_xticklabels() else ax.get_ylim())
            v = t.get_position()[0] if t in ax.get_xticklabels() else t.get_position()[1]
            if min(lo, hi) <= v <= max(lo, hi):
                named.append(("tick %s %s" % (key, t.get_text()), bbox_cm(fig, t.get_window_extent(ren))))
    n_pairs = 0
    for a_ in range(len(named)):
        for b_ in range(a_ + 1, len(named)):
            n_pairs += 1
            if overlap(named[a_][1], named[b_][1], tol=0.005):
                res["problems"].append("overlap: %s and %s" % (named[a_][0], named[b_][0]))
    res["n_text_pairs"] = n_pairs
    # 3. texts of a panel against the frames of the other panels and titles against their own panel frame
    frames = {k: bbox_cm(fig, ax.get_window_extent(ren)) for k, ax in info["axes"].items()}
    for nm, b in named:
        if nm.startswith(("title", "colhead", "key text", "xlabel", "ylabel")):
            for k, fb in frames.items():
                if overlap(b, fb, tol=0.005):
                    res["problems"].append("%s overlaps the frame of panel %s" % (nm, k))
    # 3b. the key inside the frame: glyphs and texts of the key end left of the right frame edge
    res["key_right_cm"] = [round(v, 3) for v in info.get("key_right_cm", [])]
    for v in res["key_right_cm"]:
        if v > W_CM - inset:
            res["problems"].append("key line ends at %.3f cm, beyond the frame limit %.3f cm" % (v, W_CM - inset))
    # 4. letters and T_AND,S_H texts clear of every data point, curve vertex and the 1-year marker (marker radius added)
    clear = {}
    for key, d in D.items():
        ax = info["axes"][key]
        pts = [np.array([[d["q1"], d["h1"]]])]
        if d["iso"] is not None:
            pts += [np.column_stack([d["iso"][T]["q"], d["iso"][T]["h"]]) for T in T_ISO]
        if d["obs"] is not None:
            pts.append(np.column_stack(d["obs"]))
        P = np.vstack(pts)
        P = P[np.all(np.isfinite(P), axis=1) & (P[:, 0] > 0)]
        disp = ax.transData.transform(P)
        r_px = (MS_PAIR / 2.0 + 0.6) * fig.dpi / 72.0
        boxes = [info["letters"][key].get_bbox_patch().get_window_extent(ren)] + [union_box_e(fig, t) for t in info["ttexts"][key]]
        n_hit = 0
        for e in boxes:
            n_hit += int(np.sum((disp[:, 0] > e.x0 - r_px) & (disp[:, 0] < e.x1 + r_px) & (disp[:, 1] > e.y0 - r_px) & (disp[:, 1] < e.y1 + r_px)))
        clear[key] = n_hit
        if n_hit:
            res["problems"].append("panel %s: %d data points under the letter or the T_AND,S_H text" % (key, n_hit))
        # every drawn element inside the axes limits
        xl, yl = ax.get_xlim(), ax.get_ylim()
        out_n = int(np.sum((P[:, 0] < xl[0]) | (P[:, 0] > xl[1]) | (P[:, 1] < yl[0]) | (P[:, 1] > yl[1])))
        if out_n:
            res["problems"].append("panel %s: %d drawn points outside the axes limits" % (key, out_n))
    res["data_under_text"] = {str(k): v for k, v in clear.items()}
    # 5. watermark inside its panel on every panel (synthetic mode)
    wm_ok = []
    for t in info["watermarks"]:
        e = t.get_window_extent(ren)
        a = t.axes.get_window_extent(ren)
        wm_ok.append(bool(e.x0 >= a.x0 - 0.5 and e.x1 <= a.x1 + 0.5 and e.y0 >= a.y0 - 0.5 and e.y1 <= a.y1 + 0.5))
    res["watermarks"] = dict(n=len(info["watermarks"]), inside_panel=sum(wm_ok))
    if info["watermarks"] and not all(wm_ok):
        res["problems"].append("watermark larger than its panel in %d panel(s)" % (len(wm_ok) - sum(wm_ok)))
    res["ok"] = not res["problems"]
    log("layout checks: %s; smallest text distance to the figure edge %.3f cm; %s text pairs; data under the letters and T_AND,S_H texts %s; "
        "watermarks %s" % ("ok" if res["ok"] else "PROBLEMS: " + "; ".join(res["problems"][:8]), res["text_edge_min_cm"],
                           FI.fmt_thousands(res["n_text_pairs"]), res["data_under_text"], res["watermarks"]))
    return res


# ------------------------------------------------------------------------------------------------ drawn values against the tables (v3)
def drawn_values_check(D, info, P, pair, synthetic, log):
    """v3: every drawn number and name against a second, independent read of the tables: the headline set of p2_jrp_v1.csv (headline
    = 1 at configuration S00 and the primary pair), per panel the T_AND,S_H text of the 1-year pair (T_AND, T_AND_lo, T_AND_hi of the
    S_H row, formatted as drawn), the 1-year pair marker (q_level, h_level of that row), the sea and, in real mode, the river label,
    sea and upland area of p2_outlets_master_v4.csv. Returns the facts; raises AssertionError on any difference."""
    t = pd.read_csv(P["jrp"])
    t = t[(t["config_id"] == CONFIG) & (t["pair"] == pair)]
    hy_t = pd.to_numeric(t["hyriv"], errors="coerce")
    head_t = sorted(int(h) for h in set(hy_t[pd.to_numeric(t["headline"], errors="coerce") == 1]))
    drawn = sorted(int(D[k]["hyriv"]) for k in D)
    res = dict(headline_table=head_t, drawn=drawn, set_equal=head_t == drawn, panels={}, problems=[])
    if head_t != drawn:
        res["problems"].append("headline set of the table %s, drawn %s" % (head_t, drawn))
    ms = None
    if not synthetic and os.path.exists(MASTER_CSV):
        guard_inputs([MASTER_CSV], synthetic)
        ms = pd.read_csv(MASTER_CSV)
        ms["hyriv"] = pd.to_numeric(ms["hyriv"], errors="coerce")
    res["master"] = fwd(MASTER_CSV) if ms is not None else "not read (%s)" % ("synthetic mode" if synthetic else "missing")
    for key in sorted(D):
        d = D[key]
        hy = int(d["hyriv"])
        r = t[(hy_t == hy) & (t["sample"] == SAMPLE) & (t["level"] == LEVEL_PAIR)]
        pr = []
        if len(r) != 1:
            pr.append("%d rows of S_H 1yr in the table" % len(r))
        else:
            r = r.iloc[0]
            want1 = "%s years" % fmt_T(float(r["T_AND"]))
            want2 = "(%s to %s)" % (fmt_T(float(r["T_AND_lo"])), fmt_T(float(r["T_AND_hi"])))
            got1, got2 = info["ttext_strings"][key]
            if not got1.endswith(want1):
                pr.append("T text %r, table %r" % (got1, want1))
            if got2 != want2:
                pr.append("band text %r, table %r" % (got2, want2))
            if float(r["q_level"]) != d["q1"] or float(r["h_level"]) != d["h1"]:
                pr.append("1-year pair (%r, %r), table (%r, %r)" % (d["q1"], d["h1"], float(r["q_level"]), float(r["h_level"])))
            if str(r["sea"]) != d["sea"]:
                pr.append("sea %s, table %s" % (d["sea"], r["sea"]))
        if info["titles"][key].get_text() != d["river"]:
            pr.append("drawn label %r, panel data %r" % (info["titles"][key].get_text(), d["river"]))
        facts = dict(letter=d["letter"], label=info["titles"][key].get_text(), T_text=" ".join(info["ttext_strings"][key]))
        if ms is not None:
            m = ms[ms["hyriv"] == hy]
            if len(m) != 1:
                pr.append("%d rows in the master table" % len(m))
            else:
                m = m.iloc[0]
                want = river_tr(m["river_basin_name"], hy)
                if want != d["river"]:
                    pr.append("label %r, master table gives %r" % (d["river"], want))
                if str(m["sea_r2"]) != d["sea"]:
                    pr.append("sea %s, master table %s" % (d["sea"], m["sea_r2"]))
                if abs(float(m["upland_km2"]) - d["upland_km2"]) > 0.05:
                    pr.append("upland area %.1f, master table %.1f" % (d["upland_km2"], float(m["upland_km2"])))
                facts.update(lon_mouth=float(m["lon_mouth"]), lat_mouth=float(m["lat_mouth"]),
                             master_name=("" if not isinstance(m["river_basin_name"], str) else m["river_basin_name"]))
        facts["ok"] = not pr
        res["panels"][hy] = facts
        res["problems"] += ["%s %s: %s" % (d["letter"], IDENT_LABEL % hy, p) for p in pr]
    res["ok"] = not res["problems"]
    log("drawn values against the tables (second read of %s%s): headline set equal %s; %s" % (
        os.path.basename(P["jrp"]), " and p2_outlets_master_v4.csv" if ms is not None else "", res["set_equal"],
        "; ".join("%s %s: %s, %s, ok %s" % (f["letter"], IDENT_LABEL % h, f["label"], f["T_text"], f["ok"]) for h, f in res["panels"].items())))
    if not res["ok"]:
        raise AssertionError("drawn values differ from the tables: %s" % res["problems"][:6])
    return res


# ------------------------------------------------------------------------------------------------ values table
VALUE_DEFS = {
    "panel": "panel letter (reading order of the packed panels), or 'none' for rows of a sea without a panel and for the rule audit",
    "slot_row, slot_col": "v3: grid position of the panel (row 1 at the top; columns from the left; panels packed in reading order, "
                          "seas in the order Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea, larger upland area first); empty "
                          "for rows without a panel",
    "element": "pair_1yr (drawn marker: q_level and h_level of level 1yr), T_AND_1yr (T_AND, T_AND_lo, T_AND_hi of level 1yr per sample: "
               "T_AND,S_H drawn as text, T_AND,S_Q and the combined T_AND not drawn), A_null_1yr (combined, not drawn), pair_10yr and "
               "pair_50yr (marginal 10-year and 50-year levels with T_AND,S_H and the table flag, not drawn), isoline (drawn curve points "
               "T_AND,S_H = 10 and 50 years of the dense re-evaluation, with n_and and extrapolation_flag per point; drawn grey where the "
               "flag is 1), isoline_driver80 (the 100 stored points per curve of the isolines file, not drawn, with n_and and the flag), "
               "isoline_check (largest relative deviation of the rebuilt fit from the stored points), observed_SH (drawn points of the "
               "conditional sample S_H: Q_win in q_m3_s, H peak in h_m), axis (limits), sample_fit (n_sample, lambda_s, family of S_H), "
               "label (drawn panel name and its source), rule_audit (per sea: mouths in the table, mouths failing each criterion of "
               "p2lib.jrp.headline_rivers, mouths passing; not drawn), sea_without_headline (a sea with no panel: mouths of the sea in the "
               "table; not drawn)",
    "n_and": "one-to-one joint events of the rebuilt SampleSet with both peaks above (q, h) (p2lib.jrp.and_event_count)",
    "extrapolation_flag": "p2lib.jrp.extrapolation_flag(T, W1, n_and): 1 when T exceeds twice the record (86 years) or n_and < 3",
    "q_m3_s": "discharge (m3 s-1): Q_win for observed pairs, q for isolines and level pairs",
    "h_m": "water level TWLd at the P1 station (m)",
    "value, lo, hi": "scalar value and its 90 % water-year bootstrap band where the table gives one (T_AND in years, A_null a ratio)",
    "drawn": "1 when the number is drawn on the figure",
    "source": "table and column, or file and key, of the number",
}


def values_rows(D, slots, n_by_sea, info, jrp_path, iso_path, ser_path, hchecks=None):
    rows = []
    jb, ib = os.path.basename(jrp_path), os.path.basename(iso_path)

    def add(key, d, element, sea_r2=None, **kw):
        s_ = d["sea"] if d else sea_r2
        r = dict(panel=d["letter"] if d else "none", slot_row=key[0] + 1 if key else "", slot_col=key[1] + 1 if key else "",
                 sea_r2=s_, sea=FI.sea_display(s_) if s_ else "", hyriv=d["hyriv"] if d else "", river=d["river"] if d else "",
                 element=element, sample="", level="", T_years="", point="", q_m3_s=np.nan, h_m=np.nan, value=np.nan, lo=np.nan,
                 hi=np.nan, unit="", n_and=np.nan, extrapolation_flag=np.nan, text="", drawn=0, source="")
        r.update(kw)
        rows.append(r)

    # v3: the per-sea audit of the headline rule and the seas without a panel (no empty frame is drawn)
    audit = (hchecks or {}).get("audit") or {}
    for s_ in SEAS:
        a_ = audit.get(s_)
        if a_ is None:
            continue
        for crit, nf in a_["fails"].items():
            add(None, None, "rule_audit", sea_r2=s_, level=LEVEL_PAIR, value=nf, unit="mouths", text="failing: %s (%s)" % (
                crit, ", ".join(IDENT_LABEL % h for h in a_["fail_ids"][crit]) or "none"),
                source="%s rows S00 Q_TWLd 1yr (combined: extrapolation_flag, gof_flag; S_H and S_Q: n_sample), %s S_H admissible" % (
                    jb, COP_CSV))
        add(None, None, "rule_audit", sea_r2=s_, level=LEVEL_PAIR, value=a_["n_pass"], unit="mouths", text="passing: %s; selected: %s" % (
            ", ".join(IDENT_LABEL % h for h in a_["passing"]) or "none", ", ".join(IDENT_LABEL % h for h in a_["selected"]) or "none"),
            source="p2lib.jrp.headline_rivers criteria on the table rows (this script)")
        if not a_["selected"]:
            add(None, None, "sea_without_headline", sea_r2=s_, value=n_by_sea.get(s_, 0), unit="mouths",
                text="mouths of the sea in %s (configuration %s); no mouth passes the headline rule, no panel" % (jb, CONFIG),
                source="%s: distinct hyriv per sea" % jb)
    for key in sorted(D):
        d = D[key]
        add(key, d, "label", text=d["river"], drawn=1, source=("NAME_UNNAMED of this script: %s" % NAME_SOURCE.get(d["hyriv"], "no source"))
            if d["hyriv"] in NAME_UNNAMED else "%s: river_basin_name (Turkish spelling of NAME_TR)" % jb)
        add(key, d, "pair_1yr", level=LEVEL_PAIR, q_m3_s=d["q1"], h_m=d["h1"], drawn=1, source="%s: q_level, h_level (sample %s)" % (jb, SAMPLE))
        for s in ("S_H", "S_Q", "combined"):
            T, lo, hi = d["T_AND_" + s]
            add(key, d, "T_AND_1yr", sample=s, level=LEVEL_PAIR, value=T, lo=lo, hi=hi, unit="years", drawn=int(s == SAMPLE),
                text=("extrapolation_flag %d; n_and_events %d" % (int(d["extrap_" + s]), int(d["n_and_" + s])))
                if np.isfinite(d["extrap_" + s]) and np.isfinite(d["n_and_" + s]) else "", source="%s: T_AND, T_AND_lo, T_AND_hi" % jb)
        A, lo, hi = d["A_null"]
        add(key, d, "A_null_1yr", sample="combined", level=LEVEL_PAIR, value=A, lo=lo, hi=hi, unit="ratio",
            source="%s: A_null, A_null_lo, A_null_hi" % jb)
        for lev in ("10yr", "50yr"):
            p = d["pair_" + lev]
            if p is not None:
                add(key, d, "pair_" + lev, sample=SAMPLE, level=lev, q_m3_s=p[0], h_m=p[1], value=p[2], unit="years",
                    n_and=p[4], extrapolation_flag=p[3], text="T_AND,S_H at the marginal %s pair (table flag and n_and_events)" % lev,
                    source="%s: q_level, h_level, T_AND, extrapolation_flag, n_and_events" % jb)
        add(key, d, "sample_fit", sample=SAMPLE, value=d["n_sample"], unit="pairs", text="family %s, alternative %s" % (d["family"], d["family_alt"]),
            source="%s: n_sample, family, family_alt" % jb)
        add(key, d, "sample_fit", sample=SAMPLE, value=d["lambda_s"], unit="per water year", text="lambda_s", source="%s: lambda_s" % jb)
        add(key, d, "upland_area", value=d["upland_km2"], unit="km2", source="%s: upland_km2" % jb)
        if d["iso"] is not None:
            for T in T_ISO:
                cur = d["iso"][T]
                q, h = cur["q"], cur["h"]
                dense = cur.get("source") == "dense"
                for k in range(q.size):
                    add(key, d, "isoline", sample=SAMPLE, T_years=T, point=k, q_m3_s=float(q[k]), h_m=float(h[k]), drawn=1,
                        n_and=float(cur["n_and"][k]) if dense else np.nan,
                        extrapolation_flag=float(cur["flag"][k]) if dense else np.nan,
                        source=("p2lib.jrp.isolines on the S_H fit rebuilt from %s (v branch and u branch, %d points each)" % (jb, N_DENSE))
                        if dense else "%s: h%d_T%d_q, h%d_T%d_h" % (ib, d["hyriv"], T, d["hyriv"], T))
                if dense and d["iso_stored"] is not None:
                    q0, h0 = d["iso_stored"][T]
                    for k in range(q0.size):
                        add(key, d, "isoline_driver80", sample=SAMPLE, T_years=T, point=k, q_m3_s=float(q0[k]), h_m=float(h0[k]),
                            n_and=float(cur["stored_n_and"][k]), extrapolation_flag=float(cur["stored_flag"][k]), drawn=0,
                            source="%s: h%d_T%d_q, h%d_T%d_h" % (ib, d["hyriv"], T, d["hyriv"], T))
                    dev = (d.get("iso_facts") or {}).get("max_rel_dev_stored", {}).get(T, np.nan)
                    add(key, d, "isoline_check", sample=SAMPLE, T_years=T, value=dev, unit="relative deviation",
                        text="largest relative deviation of p2lib.jrp.isolines(n = %d) on the rebuilt fit from the stored points"
                             % N_ISO_DRIVER, source="this script")
        if d["obs"] is not None:
            qo, ho = d["obs"]
            for k in range(qo.size):
                add(key, d, "observed_SH", sample=SAMPLE, point=k, q_m3_s=float(qo[k]), h_m=float(ho[k]),
                    drawn=int(np.isfinite(qo[k]) and np.isfinite(ho[k]) and qo[k] > 0),
                    source="p2lib.runner.p3_build_samples on %s (configuration %s, pair Q_TWLd)" % (os.path.basename(ser_path or ""), CONFIG))
        lim = info["limits"][key]
        for nm, v in (("x_min", lim["xlim"][0]), ("x_max", lim["xlim"][1]), ("y_min", lim["ylim"][0]), ("y_max", lim["ylim"][1])):
            add(key, d, "axis", text=nm, value=float(v), unit="m3 s-1" if nm.startswith("x") else "m", drawn=1, source="this script")
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ main
def parse(argv):
    ap = argparse.ArgumentParser(description="IJC figure 9 (joint return period isolines at the headline rivers) of this study")
    ap.add_argument("--root", default=None, help="folder of the P3 tables (default tables/, or the bench folder with --synthetic)")
    ap.add_argument("--cache", default=None, help="folder of the isolines file (default cache/ for tables/, else <root>/cache)")
    ap.add_argument("--series", default=None, help="series file of the P3 run (default: arguments.series of the meta)")
    ap.add_argument("--synthetic", action="store_true", help="read the synthetic bench and write only to figures/IJC/_synthetic_previews")
    ap.add_argument("--no-points", action="store_true", help="do not draw the observed pairs and draw the stored isoline points without "
                                                             "the dense re-evaluation and the extrapolation split (no p2lib runner import)")
    ap.add_argument("--no-checker", action="store_true", help="skip the checker report after the notes")
    ap.add_argument("--dev-out", default=None, help="development runs: with --synthetic, write every output to this folder inside the "
                                                    "scratch folder instead of figures/IJC/_synthetic_previews")
    return ap.parse_args(argv)


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    synthetic = bool(a.synthetic)
    # ---------------------------------------------------------------- inputs first: a refusal writes nothing
    try:
        P, meta = resolve_inputs(a)
    except (Refused, ValueError) as exc:
        sys.stderr.write("%s refused (exit 2, nothing written): %s\n" % (SCRIPT, exc))
        return 2
    # v4: the name literals must equal the shared naming table before anything is written
    try:
        name_chk = check_name_table()
    except (OSError, ValueError) as exc:
        sys.stderr.write("%s refused (exit 2, nothing written): naming table not readable: %s\n" % (SCRIPT, exc))
        return 2
    if not name_chk["ok"]:
        sys.stderr.write("%s refused (exit 2, nothing written): NAME_UNNAMED or NAME_SOURCE differ from %s: %s\n" % (
            SCRIPT, name_chk["table"], {kk: name_chk[kk] for kk in ("labels_equal", "sources_equal", "only_in_literals", "only_in_table",
                                                                    "differing")}))
        return 2
    if a.dev_out and not (synthetic and inside(a.dev_out, C.SCRATCH)):
        sys.stderr.write("%s refused (exit 2, nothing written): --dev-out needs --synthetic and a folder inside %s\n" % (SCRIPT, C.SCRATCH))
        return 2
    name = "%s_%s" % (NAME, SYN_TAG) if synthetic else NAME
    out_syn = fwd(os.path.abspath(a.dev_out)) if a.dev_out else PREVIEWS
    figures_dir = out_syn if synthetic else FI.FIGURES_IJC
    values_dir = out_syn if synthetic else FI.FIGVALUES_IJC
    if synthetic:
        os.makedirs(out_syn, exist_ok=True)
        log = C.logger(out_syn + "/%s_%s.log" % (ITEM_LOG, SYN_TAG))
    else:
        FI.ensure_dirs()
        log = FI.logger(ITEM_LOG)
    t0 = time.time()
    log("=== %s %s start (%s mode): P3 tables %s, isolines %s, series %s; figures to %s, values to %s" % (
        SCRIPT, VERSION, "SYNTHETIC" if synthetic else "real", P["root"], fwd(P["isolines"]), P["series"], figures_dir, values_dir))
    if len(P["isolines_candidates"]) > 1:
        log("isolines files in the cache folder: %s; the newest written during the run of %s is used" % (
            P["isolines_candidates"], os.path.basename(P["jrp"])))
    routed = []
    if not a.no_points:
        routed = import_library(log)
    else:
        global J
        from p2lib import jrp as J_   # noqa: E402  (headline check only)
        J = J_
    j, c, pair = read_tables(P, meta, log)
    mouths, slots, order, n_by_sea, hchecks = headline_layout(j, c, meta, log)
    if not order:
        log("no headline river in %s: nothing to draw" % P["jrp"])
        return 2
    iso_st, iso_missing, hy_npz = load_isolines(P["isolines"], order, log)
    obs, smps, ofacts = ({}, {}, dict(available=False, reason="--no-points", per_mouth={}, series=P["series"]))
    if not a.no_points:
        obs, smps, ofacts = observed_pairs(P, meta, order, j, synthetic, log)
        iso, ifacts = rebuild_isolines(j, order, iso_st, smps, log)
    else:
        iso = {hy: {T: dict(q=v[T][0], h=v[T][1], n_and=None, flag=None, source="stored") for T in T_ISO} for hy, v in iso_st.items()}
        ifacts = {hy: dict(status="stored points drawn: --no-points") for hy in iso_st}
    D = panel_data(j, mouths, slots, iso, iso_st, obs, ifacts)
    fig, info = draw(D, slots, n_by_sea, synthetic, log)
    chk = layout_checks(fig, info, D, log)
    live = FI.check_live(fig)
    log("live check: %s" % {k: v for k, v in live.items() if k != "problems"})
    if not chk["ok"] or not live["ok"]:
        raise AssertionError("layout checks failed: %s; live %s" % (chk["problems"][:8], live["problems"][:8]))
    vchk = drawn_values_check(D, info, P, pair, synthetic, log)
    geom = dict(n_panels=len(D), ncols=NCOLS, nrows=NROWS, panel_w_cm=round(PW, 3), panel_h_cm=PH, width_cm=W_CM, height_cm=round(H_CM, 3),
                gap_cm=GAP, row_gap_cm=ROW_GAP, panel_xy_cm={str(kk): vv for kk, vv in info["panel_xy_cm"].items()})
    log("layout v3: %d panels in %d row(s) of %d column(s), panels %.2f x %.2f cm, figure %.2f x %.2f cm" % (
        geom["n_panels"], NROWS, NCOLS, PW, PH, W_CM, H_CM))

    # ---------------------------------------------------------------- values, figure, notes, checker
    k = FI.next_version(name, figures_dir)
    vt = values_rows(D, slots, n_by_sea, info, P["jrp"], P["isolines"], P["series"], hchecks=hchecks)
    inputs = {"p2_jrp_v1": P["jrp"], "p2_jrp_v1_meta": P["jrp_meta"], "p2_jrp_copula_v1": P["copula"], "isolines": P["isolines"]}
    if ofacts.get("available") and P["series"]:
        inputs["series"] = P["series"]
    master_read = not str(vchk.get("master", "")).startswith("not read")
    if master_read:
        inputs["p2_outlets_master_v4"] = MASTER_CSV
    if not synthetic:
        inputs["p2_mouth_display_names_v1"] = NAME_TABLE     # v4: shared naming table (the literals equal it: name_table_check)
    scope = ("%sfigure 9 (provisional) of the IJC plan: joint return period isolines at the headline rivers, P3 primary configuration %s, "
             "pair %s, sample %s for the isolines and the panel numbers" % ("SYNTHETIC TEST DATA, LAYOUT PREVIEW ONLY (bench %s): " % fwd(P["root"])
                                                                            if synthetic else "", CONFIG, pair, SAMPLE))
    gate_txt = ("synthetic bench tables of driver 80 (synthetic_input true); no result of this study" if synthetic else
                "real P3 tables of driver 80 (synthetic_input false, g2_decision %s)" % meta.get("g2_decision"))
    extra = dict(script_version=VERSION, gate=gate_txt, synthetic=synthetic, watermark=WATERMARK if synthetic else "none",
                 headline_checks=hchecks, isolines_file=fwd(P["isolines"]), isolines_mouths=hy_npz, isolines_missing=iso_missing,
                 observed_pairs={kk: (str(vv) if not isinstance(vv, (bool, int, float, str, type(None), dict)) else vv) for kk, vv in ofacts.items()},
                 isolines_rebuild={str(kk): vv for kk, vv in ifacts.items()},
                 layout_v3=geom, drawn_values_check={kk: vv for kk, vv in vchk.items() if kk != "panels"} | {
                     "panels": {str(kk): vv for kk, vv in vchk["panels"].items()}},
                 label_sources={str(kk): vv for kk, vv in NAME_SOURCE.items() if kk in order},
                 name_table_check={kk: (vv if not isinstance(vv, list) else [str(x) for x in vv]) for kk, vv in name_chk.items()},
                 spec_code_notes=["extrapolation of the isolines: jrp.isolines stores extrapolation = T > 2 x record only (86 years in W1: "
                                  "False for T = 10 and 50) and the npz carries no flag; the joint-support clause of spec 4.6 and "
                                  "jrp.extrapolation_flag (fewer than 3 one-to-one joint events above the point) is applied here point by "
                                  "point with jrp.extrapolation_flag and jrp.and_event_count; flagged parts drawn grey (spec section 6: "
                                  "'shaded as extrapolation')",
                                  "isolines exist for sample S_H only (driver 80); the panel number is T_AND,S_H at the 1-year pair, named "
                                  "so; the combined T_AND of spec 4.6 (D18) is in the rows T_AND_1yr sample combined",
                                  "driver 80 stores 100 points per isoline linear in v; the figure re-evaluates the same fit (rebuilt from the "
                                  "table and the rebuilt sample, checked against the stored points) on %d points per branch in v and in u"
                                  % N_DENSE])
    with batch2_guard(synthetic):
        vals = FI.write_values(vt, name, k, SCRIPT, scope, VALUE_DEFS, inputs, tables_dir=values_dir, extra=extra)
    log("values %s (%s rows, SHA-256 %s)" % (vals["csv"], FI.fmt_thousands(vals["n_rows"]), vals["sha256"][:16]))
    md = dict(Author="Anonymous", Creator="matplotlib %s, %s" % (matplotlib.__version__, SCRIPT))
    if synthetic:
        md["Subject"] = WATERMARK
        md["Title"] = "%s_v%d (%s)" % (name, k, WATERMARK)
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, metadata=md)
    plt.close(fig)
    for kk in ("png", "pdf", "notes"):
        rec[kk] = fwd(rec[kk])
    if rec["version"] != k:
        raise AssertionError("figure version %d differs from the values version %d" % (rec["version"], k))

    # ---------------------------------------------------------------- notes (facts only)
    filled = [D[kk] for kk in sorted(D)]
    lines = []
    if synthetic:
        lines.append("SYNTHETIC TEST DATA: LAYOUT PREVIEW. Every number of this figure comes from the synthetic bench %s (driver 80 v4 on "
                     "the synthetic series of the bench), not from this study data; every panel carries the diagonal watermark '%s' (%.0f pt "
                     "bold, grey %s at opacity %.2f, rotated along the panel diagonal)" % (fwd(P["root"]), WATERMARK, WM_PT, WM_COLOUR, WM_ALPHA))
    dense = [d for d in filled if d["iso"] is not None and d["iso"][10].get("source") == "dense"]

    def share_txt(d, T, key="flag"):
        f = d["iso"][T].get(key)
        return "not computed" if f is None else "%.2f" % float(np.mean(f))

    lines += [
        "layout (v3, packed): %d boxed panels of %.2f x %.2f cm in %d row(s) of %d column(s), %.2f cm apart, at %.1f cm width and %.2f cm "
        "height; one panel per headline river in reading order (seas in the order Black Sea, Sea of Marmara, Aegean Sea, Mediterranean "
        "Sea, larger upland area first within a sea), no empty slot; above each panel its sea header (sea colour square and sea name, as "
        "Figure 3) and the river label; key of two lines above the headers, drawn as one grid (glyphs %.2f cm wide, text %.2f cm after the "
        "glyph, %.2f cm between entries; the pair marker in the colours of the seas drawn: %s); one y label per row, one x label; outer "
        "frame (FI.outer_frame); letters (a) to (%s) in reading order" % (
            len(filled), PW, PH, NROWS, NCOLS, GAP, W_CM, H_CM, KEY_SWATCH_CM, KEY_TEXT_GAP_CM, KEY_ENTRY_GAP_CM,
            ", ".join(FI.sea_display(x) for x in info["seas_drawn"]), filled[-1]["letter"][1]),
        "headline rivers: the mouths with headline = 1 in %s (driver 80, p2lib.jrp.headline_rivers: per sea the two set-A mouths with the "
        "largest upland area among those with an admissible S_H copula of the primary pair, no extrapolation flag and no goodness-of-fit flag "
        "at the 1-year pair, n >= 30 in S_H and S_Q); checks in the sea order of the code (%s): meta headline_rivers set equal %s, order "
        "equal %s; the rule rerun on the table rows gives %s (equal %s)" % (
            os.path.basename(P["jrp"]), ", ".join(hchecks["code_sea_order"]), hchecks["meta_set_equal"], hchecks["meta_order_equal"],
            hchecks["rule_rerun"], hchecks["rule_rerun_equal"]),
        "panels: %s" % "; ".join("%s %s (%s, %supland area %s km2%s)" % (
            d["letter"], d["river"], FI.sea_display(d["sea"]),
            "" if (IDENT_LABEL % d["hyriv"]) in d["river"] else "%s, " % (IDENT_LABEL % d["hyriv"]),   # v4: identifier once
            FI.fmt_thousands(d["upland_km2"]),
            (", mouth %.3f° N, %.3f° E" % (vchk["panels"][d["hyriv"]]["lat_mouth"], vchk["panels"][d["hyriv"]]["lon_mouth"]))
            if "lat_mouth" in vchk["panels"].get(d["hyriv"], {}) else "") for d in filled),
        "headline rule audit per sea (%s rows of configuration %s, pair %s, level 1yr; criteria and defaults of p2lib.jrp.headline_rivers; "
        "a mouth can fail several criteria): %s; the passing mouths, two per sea by upland area, equal the table flag: %s" % (
            os.path.basename(P["jrp"]), CONFIG, pair, "; ".join("%s: %s" % (FI.sea_display(x), audit_text(hchecks["audit"][x]))
                                                                for x in SEAS if x in hchecks["audit"]), hchecks["audit_selected_equal"]),
        "seas without a headline river (no panel, no frame): %s" % ("; ".join(
            "%s: none of its %d mouths passes the headline rule (%d without an admissible S_H copula)" % (
                FI.sea_display(x), hchecks["audit"][x]["n_mouths"], hchecks["audit"][x]["fails"]["not_admissible"])
            for x in SEAS if x in hchecks["audit"] and not hchecks["audit"][x]["selected"]) or "none"),
        "seas with fewer than two headline rivers: %s" % ("; ".join(
            "%s: %d of %d mouths pass" % (FI.sea_display(x), hchecks["audit"][x]["n_pass"], hchecks["audit"][x]["n_mouths"])
            for x in SEAS if x in hchecks["audit"] and 0 < len(hchecks["audit"][x]["selected"]) < 2) or "none"),
        "panel labels of outlets without a HydroRIVERS basin name (NAME_UNNAMED of the script; the identifier is labelled HYRIV and takes "
        "no thousands separators): %s" % ("; ".join("%s %s: %s" % (d["letter"], d["river"], NAME_SOURCE.get(d["hyriv"], "no source"))
                                                   for d in filled if d["hyriv"] in NAME_UNNAMED) or "none"),
        "name table check (v4): NAME_UNNAMED and NAME_SOURCE equal the shared naming table %s (SHA-256 %s, %d rows): labels %s, "
        "sources %s" % (name_chk["table"], name_chk["sha256"], len(MN.load(NAME_TABLE)), name_chk["labels_equal"], name_chk["sources_equal"]),
        "drawn values against a second read of the tables (%s%s): headline set equal %s (table %s); per panel the T_AND,S_H text, the "
        "band text, the 1-year pair, the sea%s equal: %s" % (
            os.path.basename(P["jrp"]), ", p2_outlets_master_v4.csv" if master_read else "", vchk["set_equal"],
            ", ".join(IDENT_LABEL % h for h in vchk["headline_table"]), " and the label, sea and upland area of the master table" if master_read else "",
            "; ".join("%s %s" % (f["letter"], f["ok"]) for f in vchk["panels"].values())),
        "x axis: discharge Q (m3 s-1), logarithmic, own limits per panel (decade ticks with thousands separators; 1, 2 and 5 times a "
        "decade where fewer than two decades are in view); y axis: TWLd at the P1 station (m), linear, own limits per panel, at least "
        "three tick labels; the top %.2f cm of every panel is kept free of data for the letter and the T_AND,S_H text" % TOP_BAND_CM,
        "light grey points (%s, %.1f pt2, no edge): the observed pairs of sample S_H (water-level cluster peak above u_H(0.95) of TWLd "
        "with the discharge maximum Q_win of days t - 3 to t + 10), rebuilt with p2lib.runner.load_series(phase P3) and "
        "p2lib.runner.p3_build_samples on the series of the P3 run; drawn at %d of %d panels%s" % (
            COL_POINT, S_POINT, sum(1 for d in filled if d["obs"] is not None), len(filled),
            "" if ofacts.get("available") else " (%s)" % ofacts.get("reason", "")),
        "isolines T_AND,S_H(q, h) = 10 years (dashed, %.2f pt) and 50 years (dotted, %.2f pt), illustrations (spec 4.6): the S_H fit of "
        "the primary pair rebuilt from %s (family, theta, theta2, uQ, sigma_Q, xi_Q, uH, sigma_H, xi_H, lambda_s) and the rebuilt sample "
        "S_H with the semi-parametric marginals of p2lib.marginals_copulas.fit_pair (Q mixed, TWLd truncated at u_H of the sample); "
        "p2lib.jrp.isolines(n = %d) on it reproduces the %d stored points per curve of %s with a largest relative deviation of %s; drawn "
        "from p2lib.jrp.isolines unchanged on %d points in v and %d points in u (the same call on the copula with U and V exchanged), "
        "merged along the curve: %s" % (
            LW_ISO[10], LW_ISO[50], os.path.basename(P["jrp"]), N_ISO_DRIVER, N_ISO_DRIVER, os.path.basename(P["isolines"]),
            "; ".join("%s %.1e" % (d["letter"], max(d["iso_facts"]["max_rel_dev_stored"].values())) for d in dense) or "not checked",
            N_DENSE, N_DENSE, "; ".join("%s %s" % (d["letter"], fmt_iso_facts(d["iso_facts"]) if d["iso_facts"] else "no isolines")
                                        for d in filled)),
        "largest single step of each drawn curve as a share of its length (log10 q and h scaled to the curve's extent), stored points "
        "of driver 80 against the dense curve: %s" % "; ".join(
            "%s T10 %.2f to %.3f, T50 %.2f to %.3f" % (d["letter"], d["iso_facts"]["T10"]["largest_step_share_stored"],
                                                      d["iso_facts"]["T10"]["largest_step_share_dense"],
                                                      d["iso_facts"]["T50"]["largest_step_share_stored"],
                                                      d["iso_facts"]["T50"]["largest_step_share_dense"]) for d in dense),
        "extrapolation (spec 4.6, code p2lib.jrp.extrapolation_flag(T, W1, n_and)): a point (q, h) of an isoline is flagged when T exceeds "
        "twice the record (86 years; never for T = 10 and 50) or when n_and, the number of one-to-one joint events of the rebuilt "
        "SampleSet with both peaks above (q, h) (p2lib.jrp.and_event_count), is below %d; flagged parts drawn in grey %s, the rest in "
        "black; the count reproduces n_and_events of the table at the 1-year, 10-year and 50-year pairs (%s); share of flagged points "
        "per curve (T10, T50): %s" % (
            J.MIN_AND_EVENTS, COL_ISO_EXTRAP, "; ".join("%s %s" % (d["letter"], d["support_check"]) for d in dense) or "not checked",
            "; ".join("%s %s, %s" % (d["letter"], share_txt(d, 10), share_txt(d, 50)) for d in filled)),
        "band between the isolines (%s at opacity %.2f): 10 < T_AND,S_H < 50 years" % (COL_BAND, BAND_ALPHA),
        "filled circle in the sea colour with a black edge (%.1f pt): the pair of 1-year levels (q_level, h_level of level 1yr, the "
        "marginal 1-year event levels of Q and TWLd)" % MS_PAIR,
        "top right of each panel: T_AND,S_H of the 1-year pair (years) and its 90 %% water-year bootstrap band (T_AND_lo to T_AND_hi of "
        "the S_H row); grey %s when the S_H row carries the extrapolation flag (panels %s); values: %s" % (
            COL_FLAGGED_TEXT, ", ".join(info["flagged_numbers"]) or "none",
            "; ".join("%s %s (%s to %s; flag %d)" % (d["letter"], fmt_T(d["T_AND_S_H"][0]), fmt_T(d["T_AND_S_H"][1]),
                                                    fmt_T(d["T_AND_S_H"][2]), int(d["extrap_S_H"])) for d in filled)),
        "not drawn, in the values table: T_AND,S_Q and the combined T_AND at the 1-year pair (%s), A_null combined (%s), the marginal "
        "10-year and 50-year pairs with their T_AND,S_H and flags, the stored isoline points of driver 80 with their flags, n_sample, "
        "lambda_s and the families of S_H" % (
            "; ".join("%s T_AND,S_Q %s, T_AND %s" % (d["letter"], fmt_T(d["T_AND_S_Q"][0]), fmt_T(d["T_AND_combined"][0])) for d in filled),
            "; ".join("%s %.3g" % (d["letter"], d["A_null"][0]) for d in filled)),
        "statistical symbols: T_AND,S_H with an italic T (Arial Italic, %.1f pt), the subscript AND,S lowered by %.1f pt and the "
        "second-level H lowered by %.1f pt, both upright Arial runs at %.1f pt; S_H in the key upright with H lowered by %.1f pt at %.1f "
        "pt; the exponent of m3 s-1 raised by %.1f pt at %.1f pt; no mathtext, no text or script below %.1f pt" % (
            FS_SYM, SUB_DROP_PT, SUB2_DROP_PT, FS_SUB, SUB_DROP_PT, FS_SUB, SUP_RISE_PT, FS_SUB, FI.MIN_FONT_PT),
        "spec and code: (1) the code flags isolines as extrapolation only above twice the record (jrp.isolines) while spec 4.6 and "
        "jrp.extrapolation_flag add the joint-support clause, applied here point by point; (2) isolines exist for sample S_H only, so the "
        "panel numbers are T_AND,S_H, not the combined T_AND of spec 4.6 (D18); (3) driver 80 stores 100 points linear in v, re-evaluated "
        "densely here from the same fit",
        "layout checks: %s; smallest distance of a text to the figure edge %.3f cm; key lines end at %s cm; data points under the letters "
        "and T_AND,S_H texts %s; watermarks %s" % ("ok" if chk["ok"] else "; ".join(chk["problems"]), chk["text_edge_min_cm"],
                                                   ", ".join("%.2f" % v for v in chk["key_right_cm"]), chk["data_under_text"], chk["watermarks"]),
    ]
    counts = dict(panels_filled=len(filled), seas_without_headline=sum(1 for x in SEAS if x in hchecks["audit"] and not hchecks["audit"][x]["selected"]),
                  headline_rivers=len(order),
                  isolines_drawn=sum(1 for d in filled if d["iso"] is not None),
                  observed_pairs_drawn=int(sum(int(np.sum(np.isfinite(d["obs"][0]) & (d["obs"][0] > 0))) for d in filled if d["obs"] is not None)),
                  isolines_dense=sum(1 for d in filled if d["iso"] is not None and d["iso"][10].get("source") == "dense"),
                  isoline_points_drawn=int(sum(d["iso"][T]["q"].size for d in filled if d["iso"] is not None for T in T_ISO)),
                  isoline_points_flagged=int(sum(int(np.sum(d["iso"][T]["flag"])) for d in filled if d["iso"] is not None for T in T_ISO
                                                 if d["iso"][T].get("flag") is not None)),
                  panel_numbers_flagged=len(info["flagged_numbers"]),
                  mouths_in_table=int(len(mouths)), routed_p2lib_log_lines=len(routed))
    counts = {kk: (FI.fmt_thousands(vv) if isinstance(vv, int) and abs(vv) >= 1000 else vv) for kk, vv in counts.items()}   # Figure 3 practice
    colours = {FI.sea_display(s): FI.sea_colour(s) for s in SEAS if s in info["seas_drawn"]}    # v4: seas drawn only
    data_files = [P["jrp"], P["jrp_meta"], P["copula"], P["isolines"]] + ([P["series"]] if ofacts.get("available") else []) + (
        [MASTER_CSV] if master_read else []) + ([NAME_TABLE] if not synthetic else [])
    nextra = dict(mode="SYNTHETIC TEST DATA: LAYOUT PREVIEW" if synthetic else "real P3 tables", script_version=VERSION,
                  p3_meta="script %s, version %s, created %s, g2_decision %s, synthetic_input %s" % (
                      meta.get("script"), meta.get("version"), meta.get("created"), meta.get("g2_decision"), meta.get("synthetic_input")),
                  seconds=round(time.time() - t0, 1))
    with batch2_guard(synthetic, own_outputs=[vals["csv"]]):
        FI.write_notes(rec, drawn=lines, data_files=data_files, counts=counts, colours=colours, colormaps=[], script=SCRIPT, extra=nextra,
                       values=vals)
    log("notes %s" % rec["notes"])
    if not a.no_checker:
        if synthetic:
            rep = C.fresh(os.path.join(out_syn, "p2_ijc_fig_checks_%s_v%d.csv" % (name, rec["version"]))).replace("\\", "/")
        else:
            rep = C.fresh(os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (name, rec["version"]))).replace("\\", "/")
        Rr, rp, summ = FI.check_files([rec["png"], rec["pdf"], rec["notes"]], out=rep, write=True, log=log_quiet)
        log("IJC checker on PNG, PDF and notes: %d fail, %d warn, %d pass, %d info; report %s%s" % (
            summ["fail"], summ["warn"], summ["pass"], summ["info"], fwd(rp) if rp else rep,
            ("; " + "; ".join(summ["fail_rows"][:4] + summ["warn_rows"][:4])) if (summ["fail"] or summ["warn"]) else ""))
    log("=== done in %.1f s: %s, %s" % (time.time() - t0, rec["png"], rec["pdf"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
