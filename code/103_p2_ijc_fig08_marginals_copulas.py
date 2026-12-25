"""103_p2_ijc_fig08_marginals_copulas.py  Figure 8 (provisional number, spec r10 plan) of this study: marginals and copulas of the drivers at the river mouths of Türkiye (phase P3).

Version
  v1 (25 September 2026). First version, written while the real P2 computation runs and before gate G2; only the synthetic mode has
  been run (on the P3 bench tables), and the real mode has only been run to confirm that it refuses cleanly while the real P3 tables
  do not exist. Same-day fix before delivery (copy before the edit: code/_prev/103_p2_ijc_fig08_marginals_copulas_prev_runcheck.py,
  which drew figures/IJC/_synthetic_previews/fig08_marginals_copulas_ijc_SYNTHETIC_v1): the check that the two P3 tables come from
  one run compared the meta 'created' stamps, which runner.base_meta sets per table inside the write loop of driver 80, so a real
  run could have been refused; the check now compares gate.checked and the arguments. The drawing code is unchanged.
  v2 (25 September 2026, after the review of preview v2; copy before the edit:
  code/_prev/103_p2_ijc_fig08_marginals_copulas_prev_v1_review.py). Median bars and percentile lines are drawn behind the markers
  (they hid the marker of the median mouth); percentile lines use nearest-rank percentiles (data values) and are drawn only for rows
  of 10 or more mouths (the key entry appears only when a line is drawn); flagged fits (GEV check in (b), Benjamini-Hochberg
  rejection in (f)) keep their colour and get a black ring instead of a white face; (f) has no 0.05 line (the filter is Benjamini-Hochberg across mouths, not a raw 0.05 cut); the log axes
  of (c) and (f) label the floor tick 'at or below 0.0005'; (a) tick labels with three decimals and no dashed grid-end guides;
  negative tick labels with U+2212; family colours changed to greys for the families without upper tail dependence and orange,
  dark red and purple for Gumbel, survival Clayton and Student t (no member or surge colour of Figures 3 and 13 reused); key
  headings name the upper tail dependence of the families, not the sample tail class; real mode takes the latest table revision
  whose run was configuration S00 and refuses when none is; mouths without a marginal fit (outside the copula work under G2
  REFRAME) are left out of the row heights and shown in (d) as their own segment; wider clearance between the row labels and the
  sea strips; the S of S_Q and S_H at 8.5 pt so that the 7 pt subscript reads as a subscript.
  v3 (26 September 2026, Durusu outlet round; edited, not yet run; copy before the edit:
  code/_prev/103_p2_ijc_fig08_marginals_copulas_pre_durusu_2026-09-26.py). The headline rivers listed in the notes and the meta
  (facts headline_rivers) carry the Turkish name, and an outlet without a HydroRIVERS name the label of the shared naming table
  tables/IJC/p2_mouth_display_names_v1.csv with its identifier (code/p2_mouth_names.py): "Durusu outlet (HYRIV 20583903)" (author
  decision of 26 September 2026) instead of "nan". The values table keeps the stored river_basin_name; Figure 8 draws no mouth
  name, so the drawn text does not change; the next run writes fig08 v2.

Purpose
  Summarise across the mouths the marginal models and the copulas that driver 80 (code/80_p2_run_jrp.py) fits for the primary pair
  (Q, TWLd) of the primary configuration: the choice of the marginal GPD threshold, the GPD shape and the score-test check of the
  threshold (spec 4.1 and 4.4), the copula family selected in the conditional samples S_Q and S_H, the Kendall tau of the fitted
  copulas and the multiplier Cramér-von Mises goodness-of-fit test with its Benjamini-Hochberg filter (spec 4.5). Nothing is fitted
  here: every number is read from the P3 tables (the fitted-copula tau is the closed-form tau of the selected family at the table's
  theta, with the formulas of p2lib.marginals_copulas copied below).

Panels (17.0 cm wide, 12.0 cm high; Arial, at least 7 pt; boxed letters with titles above the panels; one band per sea, Black Sea at
the top, then Sea of Marmara, Aegean Sea and Mediterranean Sea; in every band an upper row for discharge (Q, and the sample S_Q)
and a lower row for the water level (TWLd, and the sample S_H))
  (a) Threshold choice: selected marginal threshold probability p (cross-validation over the 20 candidates 0.900 to 0.995, spec
      4.1) of every mouth for Q (circle) and TWLd (square), in the sea colour; minor ticks at the 20 candidates; median bar of the
      mouths of a row (drawn behind the markers where the row has at least 3 mouths).
  (b) GPD fit: GPD shape xi of the same fits; median bar (3 or more mouths) and 10th to 90th percentile line (nearest rank, 10 or
      more mouths), both behind the markers; black ring around the marker where the GEV check of spec 4.4 flags the mouth
      (gev_flag 1; driver 80 writes 0 also where the check could not be compared); dotted line at 0.
  (c) Score test: p of the Northrop and Coleman (2014) score test at the selected candidate (log axis); dashed line at 0.05; values
      at or below the axis floor 0.0005 are drawn at the floor tick, labelled with the at-or-below sign.
  (d) Copula selection: number of mouths by selected family (independence, Frank, Gaussian, Gumbel, survival Clayton, Student t;
      'not fitted' where the mouth has marginal fits but no copula (n < 30); 'outside the copula work' where the mouth has no
      marginal fit either (G2 REFRAME)), stacked horizontal bars for S_Q and S_H in every sea band; the count is written inside a
      segment when it fits.
  (e) Copula dependence: Kendall tau of the fitted copula (0 for independence), family colour, circle S_Q, square S_H; median bar
      and percentile line as in (b); dotted line at 0.
  (f) Copula goodness of fit: multiplier Cramér-von Mises p (log axis, floor as in (c)), family colour; black ring where the
      goodness-of-fit filter of spec 4.5 rejects the fit (Benjamini-Hochberg at 0.05 across the mouths of a pair and sample,
      cvm_bh_reject 1); no line at 0.05, because the filter is not a raw 0.05 cut.
  Keys below (d) to (f): the families (without and with upper tail dependence), the median and percentile glyphs, the ring.
  Rows: the height of the two rows of a sea is proportional to the square root of its number of mouths with a marginal fit (floor
  0.85 units, the four row heights sum to 4 units of the 10.1-unit panel), so the Black Sea (28 set-A mouths in the real run) gets
  more room than the Sea of Marmara (5); markers (circle 2.6 pt, square 2.3 pt, ring 4.8 pt) are placed by a one-dimensional
  beeswarm inside 0.40 of the row height around the row centre (each marker with its own diameter), a pile of equal values (the
  grid floor p = 0.900, tau = 0 of independence, the p floor) spreads over the band, and markers that cannot be placed without
  overlap are counted in the notes (swarm_overlaps). The median bar reaches 0.47 of the row height, beyond the band, so its ends
  stay visible above and below a pile. The layout was also run on a 59-mouth stress table built in the scratch folder (not
  delivered) to check crowding at the size of the real run.

Modes and inputs (read only)
  Real mode (default; run later by the orchestrator after gate G2 and P3, never by the builder of this version):
    --root DIR (default tables/, the real output folder of driver 80): the latest revision of p2_jrp_v1.csv and p2_jrp_copula_v1.csv
    (with their _meta.json) whose run was the primary configuration S00 (meta arguments.config, else the config_id column): driver
    80 writes the jrp and copula rows only for its --config, so a later run of another configuration would otherwise hide the S00
    tables. The run refuses (exit code 2, nothing written: no figure, no values table, no log) when no revision of a table comes
    from an S00 run, when a table or a meta is missing, when a meta does not name code/80_p2_run_jrp.py, when a meta says the
    tables are synthetic (gate.real not true), when the two metas do not come from one run (gate.checked or the arguments differ;
    the created stamps are not compared, because driver 80 stamps every table separately), when a table holds no S00 row or when a
    column of the code schema is missing. The same S00 rule holds in synthetic mode.
  Synthetic mode (--synthetic; layout preview only):
    the bench folder named here, BENCH_P3 = bench/bench_20260911_20260914_130616/p3 (driver 80 v4 on synthetic series: 15 mouths, 6
    headline rivers; the preferred P3 bench of review/p2_p3_table_schema_map_v1.md; its p2_jrp_v1.csv and p2_jrp_copula_v1.csv
    carry every column this figure reads, in the code schema). --synthetic-root DIR replaces the bench folder for development runs;
    it refuses tables/ and any folder whose metas say real data. Every panel carries a large light diagonal watermark "SYNTHETIC
    TEST DATA: LAYOUT PREVIEW" and every output file name holds SYNTHETIC.
  Schema (authoritative: the code): the jrp_rows and copula_rows builders of code/80_p2_run_jrp.py (v6) and runner.TABLE_SCHEMAS;
  the columns read are JRP_COLS and COP_COLS below (asserted).

Outputs (never overwritten; k is the first free version)
  Real mode: figures/IJC/fig08_marginals_copulas_ijc_v<k>.png, .pdf and _notes.md; values
    tables/IJC/figvalues/p2_fig08_marginals_copulas_ijc_values_v<k>.csv and _meta.json; checker report
    review/p2_ijc_fig_checks_fig08_marginals_copulas_ijc_v<k>.csv; log logs/103_p2_ijc_fig08_marginals_copulas.log.
  Synthetic mode: ONLY figures/IJC/_synthetic_previews/: fig08_marginals_copulas_ijc_SYNTHETIC_v<k>.png, .pdf and _notes.md,
    p2_fig08_marginals_copulas_ijc_SYNTHETIC_values_v<k>.csv and _meta.json, p2_ijc_fig_checks_fig08_marginals_copulas_ijc_SYNTHETIC_v<k>.csv
    and 103_p2_ijc_fig08_marginals_copulas_SYNTHETIC.log. Nothing is written to figures/IJC proper, tables/IJC, review or logs.
  --scratch (synthetic mode only): every output goes to <scratch>/ijc_fig08_dev instead (development runs).
  Temporary notes drafts (for the checker tally) go to <scratch>/ijc_fig08_notes_render/<stamp>/ in every mode, as in batch 1.

Spec sections (design_spec_paper2_2026-09-11_r10.md)
  Layout revision and the author decision on the page budget (12
  figures; this is slot 8 of figures/IJC/README_IJC_figures_v4.md, section 3); 4.1 (marginal GPD thresholds by cross-validation over
  p = 0.90 to 0.995 with the score test as a check and the floor of one cluster per water year; conditional samples S_H and S_Q);
  4.4 (GPD by maximum likelihood, rate lambda, GEV check with the Langbein conversion and its flag); 4.5 (samples fitted where
  n >= 30, tail class, admissibility against the N1 tau null, the six families, AIC selection with the structural range, the
  multiplier Cramér-von Mises test as a filter at 0.05 with Benjamini-Hochberg across mouths); 4.8 (the primary pair (Q, TWLd); the
  pair (Q, S) is a sensitivity and is kept in the values table, not drawn); 6 (house figure rules).

Quantities drawn, named as in the spec and the code
  p (threshold probability of the marginal GPD threshold, columns uQ_p and uH_p), xi (GPD shape, xi_Q and xi_H), the score-test p at
  the selected candidate (score_test_p_selected_Q and _H), the GEV flag (gev_flag_Q and _H), the selected family (copula table
  column selected, equal to the jrp column family), the Kendall tau of the fitted copula (derived: the family tau at theta, theta2),
  the multiplier Cramér-von Mises p (cvm_p_mult) and its Benjamini-Hochberg rejection (cvm_bh_reject). The sample Kendall tau of the
  conditional sample (copula column tau, jrp column tau_sample; spec 4.2 item 3) is kept in the values table, not drawn.

Rules applied
  No real P2 or P3 table is read in synthetic mode (the metas are checked); the bench tables are read only through this script; no
  driver 79 to 82 is run; p2lib is not imported (so no library log is written); no file of cache/ is read or written; outputs get
  new names; the style modules and the checker are imported, not edited. The house input guard of p2_figstyle_ijc refuses any input
  that names a copula or return-period table (a gate G2 rule of batch 1); for this P3 figure the guard is replaced, for the duration of
  the write_values and write_notes calls only, by a guard that still refuses p2_p2_*, p2_p3_*, realrun_* and p2_dependence_* and
  admits exactly the two P3 tables read and the values table of this run. Captions are the author's text: the notes hold facts only.

Usage
  cd <P2_ROOT>
  set OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1
  python -B code/103_p2_ijc_fig08_marginals_copulas.py --synthetic
  python -B code/103_p2_ijc_fig08_marginals_copulas.py [--root tables]
  Needs numpy, pandas, scipy (Debye integral of the Frank tau), matplotlib, Pillow, PyMuPDF and the this study modules p2_config,
  p2_figstyle, p2_figstyle_ijc, p2_map_helpers, p2_cvd, 83_p2_fig_checks.py and 88_p2_ijc_fig_checks.py.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys
import json
import math
import time
import argparse
import contextlib

_here = os.path.dirname(os.path.abspath(__file__))
_code = _P2 + "/code"
for _p in (_code, _here):
    if _p not in sys.path:
        sys.path.insert(0, _p)
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np               # noqa: E402
import pandas as pd              # noqa: E402
import matplotlib                # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D            # noqa: E402
from matplotlib.patches import Rectangle        # noqa: E402
from matplotlib.transforms import offset_copy   # noqa: E402
import matplotlib.patheffects as pe             # noqa: E402
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter   # noqa: E402
from scipy import integrate      # noqa: E402

import p2_config as C            # noqa: E402
import p2_figstyle_ijc as FI     # noqa: E402
import p2_map_helpers as MH      # noqa: E402
import p2_mouth_names as MN      # noqa: E402  (v3: shared naming table reader)
import p2_cvd                    # noqa: E402

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

SCRIPT = "code/103_p2_ijc_fig08_marginals_copulas.py"
VERSION_NOTE = "script v3 (26 September 2026, Durusu outlet; the figure version is the _v<k> of the file names)"
NAME = "fig08_marginals_copulas_ijc"
NAME_SYN = NAME + "_SYNTHETIC"
LOG_STEM = "103_p2_ijc_fig08_marginals_copulas"
SYN_DIR = FI.FIGURES_IJC + "/_synthetic_previews"
BENCH_P3 = C.BENCH + "/bench_20260911_20260914_130616/p3"
REAL_ROOT_DEFAULT = C.TABLES
TABLE_STEMS = {"jrp": "p2_jrp_v1", "copula": "p2_jrp_copula_v1"}
DRIVER = "80_p2_run_jrp.py"
WATERMARK = "SYNTHETIC TEST DATA:\nLAYOUT PREVIEW"
WATERMARK_ONE_LINE = "SYNTHETIC TEST DATA: LAYOUT PREVIEW"
GID_WATERMARK = "p2_watermark"
GID_INSIDE = "p2_inside_text"
SPEC = "design_spec_paper2_2026-09-11_r10.md"

# columns read (the code schema of driver 80 v6: jrp_rows, copula_rows, runner.TABLE_SCHEMAS)
JRP_COLS = ("config_id", "member", "window", "mouth_set", "level_var", "hyriv", "river_basin_name", "sea", "pair", "sample", "level",
            "uQ_p", "uQ", "sigma_Q", "xi_Q", "lambda_Q", "uH_p", "uH", "sigma_H", "xi_H", "lambda_H", "gev_flag_Q", "gev_flag_H",
            "score_test_p_selected_Q", "score_test_lowest_not_rejected_p_Q", "score_test_agrees_cv_Q", "score_test_p_selected_H",
            "score_test_lowest_not_rejected_p_H", "score_test_agrees_cv_H", "n_sample", "family", "family_alt", "theta", "theta2",
            "tau_sample", "theta_lo", "theta_hi", "family_boot_share", "headline", "gof_flag", "B_boot")
COP_COLS = ("config_id", "hyriv", "river_basin_name", "sea", "pair", "sample", "n", "tau", "tau_N1_p", "admissible", "tail_class",
            "selected", "alternative", "delta_aic", "cvm_Sn", "cvm_p_mult", "cvm_bh_reject", "cvm_p_param")

SEAS = tuple(FI.SEA_ORDER)                  # master-table labels: Black Sea, Marmara, Aegean, Mediterranean
SEA_TEXT = {"Black Sea": "Black Sea", "Marmara": "Sea of\nMarmara", "Aegean": "Aegean Sea", "Mediterranean": "Mediterranean\nSea"}
FAMILIES = ("independence", "frank", "gaussian", "gumbel", "survival_clayton", "student_t")
# families grouped by the upper tail dependence of the copula family itself (a property of the family; the spec's 'tail class' of
# 4.5 is the sample-level decision from eta and chi(0.90), column tail_class, and is not what the key groups by)
NO_UPPER_TAIL = ("independence", "frank", "gaussian")
UPPER_TAIL = ("gumbel", "survival_clayton", "student_t")
FAMILY_LABEL = {"independence": "Independence", "frank": "Frank", "gaussian": "Gaussian", "gumbel": "Gumbel",
                "survival_clayton": "Survival Clayton", "student_t": "Student t", "none": "Not fitted",
                "outside": "Outside the copula work"}
# v2: greys (lightness steps) for the families without upper tail dependence and three warm hues for the families with it, so
# that no member colour (MERRA-2 teal, ERA5 olive, GloFAS v4 wine) or the surge rose of Figures 3 and 13 is reused and Frank,
# Gaussian and Gumbel are no longer three neighbouring pink and purple hues; all ten categorical colours of the figure (4 seas, 6
# families) keep CIEDE2000 >= 10 under every simulated deficiency (p2_cvd, asserted; worst 13.5 in the scratch test)
FAMILY_COLOUR = {"independence": "#DDDDDD", "frank": "#999999", "gaussian": "#555555",
                 "gumbel": "#E08214", "survival_clayton": "#730606", "student_t": "#984EA3"}
MINUS = "−"

# ------------------------------------------------------------------------------------------------ layout (cm)
HEIGHT_CM = 12.0
X0 = 3.10                  # left edge of (a) and (d)
PW = 4.20                  # panel width
GAPX = 0.45                # gap between panels
XS = (X0, X0 + PW + GAPX, X0 + 2 * (PW + GAPX))
PH = 3.75                  # panel height
Y1 = 7.40                  # bottom of row 1
Y2 = 1.97                  # bottom of row 2
SEA_TEXT_RIGHT = 1.93      # right edge of the sea names
STRIP_X, STRIP_W = 2.01, 0.15
SUBLABEL_RIGHT = X0 - 0.10
KEY_X0 = 0.35              # left end of the key lines
KEY_RIGHT_CM = 16.70       # key lines end left of this (outer frame at 17.0 cm)
KEY_LINES_2 = (0.86, 0.40)            # centres of the two key lines (families, glyphs)
KEY_LINES_3 = (1.02, 0.62, 0.23)      # three lines when 'not fitted' or 'outside the copula work' does not fit on line 2
S_BASE_PT, S_SUB_DROP_PT, S_SUB_GAP_CM = 8.5, 2.0, 0.02     # the S of S_Q and S_H larger than its 7 pt subscript
S_LABEL_SPREAD_PT = 0.5    # the S_Q label 0.5 pt above and the S_H label 0.5 pt below the row centre (clear of each other in 0.85-unit rows)
# rows in data units; blocks from the bottom: Mediterranean, Aegean, Marmara, Black Sea. The row height of a sea is proportional to
# the square root of its number of mouths with a marginal fit (floor ROW_MIN_U, sum of the four row heights SUM_ROWS_U), so that the seas with many
# mouths get more room for the beeswarm; the bars of (d) keep one height (BAR_U) in every sea
PAD_U, GAP_U = 0.30, 0.50
SUM_ROWS_U = 4.0
ROW_MIN_U = 0.85
Y_TOP_U = PAD_U + 2.0 * SUM_ROWS_U + 3 * GAP_U + PAD_U          # 10.1
UNIT_CM = PH / Y_TOP_U
BAND_FRAC = 0.40           # half height of the swarm band (marker edges) as a share of the row height
BAR_U = 0.62               # bar height of (d) (units)
MEDIAN_FRAC = 0.47         # half length of the median bar as a share of the row height (beyond the band: ends visible over a pile)
MS_CIRCLE, MS_SQUARE = 2.6, 2.3     # marker sizes (pt)
MS_RING_CIRCLE, MS_RING_SQUARE = 4.8, 4.4   # ring around a flagged marker (pt), black, RING_LW wide
RING_LW = 0.5
MEW = 0.35
MIN_N_SUMMARY = 3          # median bar only where a row has at least 3 mouths
MIN_N_PCT = 10             # percentile line only where a row has at least 10 mouths (below, the nearest-rank 10th and 90th percentiles are the extremes)
PCT_METHOD = "nearest"     # nearest-rank percentiles: the line ends on data values (no interpolation into empty space)
P_AXIS = (1.5e-4, 1.3)     # log axis of (c) and (f)
P_FLOOR = 5.0e-4           # values at or below are drawn at the floor tick
P_TICKS = (5.0e-4, 0.01, 0.05, 1.0)
P_LABELS = ("≤0.0005", "0.01", "0.05", "1")
A_AXIS = (0.8962, 0.9988)  # threshold probability axis of (a)
A_TICKS = (0.90, 0.925, 0.95, 0.975)
A_LABELS = ("0.900", "0.925", "0.950", "0.975")
CV_PROBS = tuple(round(0.90 + 0.005 * k, 3) for k in range(20))     # p2lib CV_PROBS (20 candidates, G1-5)
COL_REF = FI.NEUTRALS["reference"]
COL_GRID = FI.NEUTRALS["grid"]


# v3: Turkish spellings of the stored ASCII basin names (NAME_TR of code/104_p2_ijc_fig09_jrp_curves.py) and the shared naming table
# for outlets without a HydroRIVERS name; used for the headline rivers of the notes and the meta only (the values table keeps the
# stored river_basin_name)
NAME_TR = {"Kizilirmak": "Kızılırmak", "Yesilirmak": "Yeşilırmak", "Buyuk Melen": "Büyük Melen", "Buyuk Menderes": "Büyük Menderes",
           "Aksu Antalya": "Aksu (Antalya)", "Goksu": "Göksu", "Koycegiz": "Köyceğiz", "Meric": "Meriç", "Firtina": "Fırtına",
           "Iznik-Karsak": "İznik-Karsak", "Kucuk Menderes": "Küçük Menderes", "Bakircay": "Bakırçay", "Saricay": "Sarıçay",
           "Bogacay": "Boğaçay", "Koprucay": "Köprüçay", "Harsit": "Harşit", "Iyidere": "İyidere", "Degirmendere": "Değirmendere",
           "Bartin": "Bartın", "Gonen": "Gönen", "Coruh": "Çoruh", "Esen": "Eşen"}


def headline_name(raw, hyriv):
    """v3: display name of a headline river: the Turkish spelling of the stored basin name, or for an outlet without one the label of
    the shared naming table with its identifier ('Durusu outlet (HYRIV 20583903)'; 'Unnamed outlet (HYRIV <id>)' when the table has
    no row)."""
    s_ = "" if raw is None or (isinstance(raw, float) and not np.isfinite(raw)) else str(raw).strip()
    if s_ and s_.lower() != "nan":
        return NAME_TR.get(s_, s_)
    return MN.label_with_id(int(hyriv))


def row_layout(mouths_by_sea):
    """Row height r (units) of every sea, proportional to sqrt(mouths) with the floor ROW_MIN_U and the sum SUM_ROWS_U, and the
    centres of its upper row (Q, S_Q) and lower row (TWLd, S_H); blocks from the bottom: Mediterranean, Aegean, Marmara, Black Sea."""
    w = {s: math.sqrt(max(int(mouths_by_sea.get(s, 0)), 1)) for s in SEAS}
    fixed = {}
    r = {}
    for _ in range(len(SEAS)):
        free = [s for s in SEAS if s not in fixed]
        rest = SUM_ROWS_U - sum(fixed.values())
        tot = sum(w[s] for s in free)
        r = {s: rest * w[s] / tot for s in free}
        low = [s for s in free if r[s] < ROW_MIN_U]
        if not low:
            break
        for s in low:
            fixed[s] = ROW_MIN_U
    r.update(fixed)
    lay, y = {}, PAD_U
    for s in ("Mediterranean", "Aegean", "Marmara", "Black Sea"):
        lay[s] = dict(r=round(r[s], 6), lo=round(y, 6), lower=round(y + 0.5 * r[s], 6), upper=round(y + 1.5 * r[s], 6), hi=round(y + 2.0 * r[s], 6))
        y += 2.0 * r[s] + GAP_U
    assert abs(y - GAP_U + PAD_U - Y_TOP_U) < 1e-6, y
    return lay


def row_y(lay, sea, upper):
    return lay[sea]["upper" if upper else "lower"]


# ------------------------------------------------------------------------------------------------ copula tau (copied formulas)
def _debye1(x):
    """Debye function D1(x) = (1/x) integral_0^x t/(e^t - 1) dt, x > 0. Copied from code/p2lib/marginals_copulas.py (_debye1)."""
    if x == 0:
        return 1.0
    val, _ = integrate.quad(lambda t: t / math.expm1(t) if t > 1e-12 else 1.0, 0.0, x, limit=200)
    return val / x


def copula_tau(family, theta, theta2=np.nan):
    """Kendall tau of the fitted copula: the tau methods of the six families of code/p2lib/marginals_copulas.py (copied, source not
    edited): independence 0; Gumbel 1 - 1/theta; survival Clayton theta/(theta + 2); Frank 1 - 4/|theta| (1 - D1(|theta|)) with the
    sign of theta (0 for |theta| < 1e-6); Gaussian and Student t (2/pi) arcsin(rho), rho = theta. NaN for 'none' or a missing theta."""
    f = str(family)
    if f == "independence":
        return 0.0
    try:
        th = float(theta)
    except (TypeError, ValueError):
        return np.nan
    if not np.isfinite(th):
        return np.nan
    if f == "gumbel":
        return 1.0 - 1.0 / th
    if f == "survival_clayton":
        return th / (th + 2.0)
    if f == "frank":
        if abs(th) < 1e-6:
            return 0.0
        x = abs(th)
        t = 1.0 - 4.0 / x * (1.0 - _debye1(x))
        return t if th > 0 else -t
    if f in ("gaussian", "student_t"):
        return 2.0 / math.pi * math.asin(max(-1.0, min(1.0, th)))
    return np.nan


# ------------------------------------------------------------------------------------------------ inputs
class Refused(Exception):
    """Input refusal: the run stops with exit code 2 before any output or log is written."""


PRIMARY_CONFIG = "S00"


def table_revisions(root, stem):
    """Revisions of <root>/<stem>.csv (stem.csv, stem_r2.csv, stem_r3.csv ... ordered by the revision number, as driver 80 orders
    them), latest first, as (revision, csv path, meta path or None)."""
    cands = []
    if not os.path.isdir(root):
        return cands
    for f in os.listdir(root):
        if not f.endswith(".csv"):
            continue
        b = f[:-4]
        if b == stem:
            cands.append((1, f))
        elif b.startswith(stem + "_r") and b[len(stem) + 2:].isdigit():
            cands.append((int(b[len(stem) + 2:]), f))
    out = []
    for rev, f in sorted(cands, reverse=True):
        csv = os.path.join(root, f).replace("\\", "/")
        meta = csv[:-4] + "_meta.json"
        out.append((rev, csv, meta if os.path.exists(meta) else None))
    return out


def run_config(csv, meta_obj):
    """Configuration of the driver 80 run that wrote a table: meta arguments.config, else the config_id values of the table (driver
    80 writes the jrp and copula rows of its --config only)."""
    cfg = (meta_obj.get("arguments") or {}).get("config") if meta_obj else None
    if cfg:
        return {str(cfg)}
    try:
        return set(pd.read_csv(csv, usecols=["config_id"]).config_id.astype(str).unique())
    except (ValueError, KeyError):
        return set()


def latest_table(root, stem, want=PRIMARY_CONFIG):
    """Latest revision of <root>/<stem>.csv whose run was configuration want (S00), with its meta and parsed meta, as (csv, meta,
    meta_obj, skipped revisions); (None, None, None, skipped) when no revision exists or none comes from a want run. A revision
    without a meta is returned as it is (the caller refuses it)."""
    skipped = []
    for rev, csv, meta in table_revisions(root, stem):
        if meta is None:
            return csv, None, None, skipped
        with open(meta, encoding="utf-8") as f:
            m = json.load(f)
        cfgs = run_config(csv, m)
        if want in cfgs:
            return csv, meta, m, skipped
        skipped.append("%s (run of %s)" % (os.path.basename(csv), ", ".join(sorted(cfgs)) or "unknown configuration"))
    return None, None, None, skipped


def resolve_inputs(mode, root):
    """Paths and metas of the two P3 tables, after the refusal rules of the module docstring. Writes nothing."""
    root = os.path.abspath(root).replace("\\", "/")
    real_tables = os.path.abspath(C.TABLES).replace("\\", "/")
    if mode == "synthetic" and os.path.normcase(root) == os.path.normcase(real_tables):
        raise Refused("synthetic mode never reads the real output folder %s" % root)
    out = {"root": root}
    for key, stem in TABLE_STEMS.items():
        csv, meta, m, skipped = latest_table(root, stem)
        if csv is None and skipped:
            raise Refused("%s mode: no revision of %s.csv in %s comes from a run of the primary configuration %s (latest first: %s); "
                          "Figure 8 draws S00 only" % (mode, stem, root, PRIMARY_CONFIG, "; ".join(skipped)))
        if csv is None:
            raise Refused("%s mode: %s.csv not found in %s (the P3 tables of driver 80 do not exist yet)" % (mode, stem, root))
        if meta is None:
            raise Refused("%s mode: %s has no _meta.json" % (mode, csv))
        if not str(m.get("script", "")).replace("\\", "/").endswith(DRIVER):
            raise Refused("%s: the meta names script %r, not code/%s" % (meta, m.get("script"), DRIVER))
        is_real = bool((m.get("gate") or {}).get("real"))
        if mode == "real" and not is_real:
            raise Refused("real mode: %s says the table is synthetic (gate.real %r); refusing to draw it as a real figure" % (meta, (m.get("gate") or {}).get("real")))
        if mode == "synthetic" and is_real:
            raise Refused("synthetic mode: %s says real data (gate.real true); synthetic previews never read real tables" % meta)
        out[key] = dict(csv=csv, meta=meta, meta_obj=m, skipped=skipped)
    # one run of driver 80: the gate check stamp (set once per run) and the arguments agree; 'created' is stamped per table by
    # runner.base_meta inside the write loop of driver 80, so it may differ by seconds between the two tables of one run
    mj, mc = out["jrp"]["meta_obj"], out["copula"]["meta_obj"]
    gj, gc = (mj.get("gate") or {}).get("checked"), (mc.get("gate") or {}).get("checked")
    if gj is None or gj != gc or mj.get("arguments") != mc.get("arguments"):
        raise Refused("the two tables do not come from one run of driver 80 (gate.checked %r and %r; arguments %s)" % (
            gj, gc, "equal" if mj.get("arguments") == mc.get("arguments") else "differ"))
    return out


def load_tables(inp):
    jrp = pd.read_csv(inp["jrp"]["csv"])
    cop = pd.read_csv(inp["copula"]["csv"])
    miss_j = [c for c in JRP_COLS if c not in jrp.columns]
    miss_c = [c for c in COP_COLS if c not in cop.columns]
    if miss_j or miss_c:
        raise Refused("columns of the code schema missing: p2_jrp_v1 %s; p2_jrp_copula_v1 %s" % (miss_j, miss_c))
    for nm, t in (("p2_jrp_v1", jrp), ("p2_jrp_copula_v1", cop)):
        if PRIMARY_CONFIG not in set(t.config_id.astype(str)):
            raise Refused("%s holds no row of the primary configuration %s (config_id values %s); Figure 8 draws S00 only" % (
                nm, PRIMARY_CONFIG, sorted(set(t.config_id.astype(str)))))
    return jrp, cop


# ------------------------------------------------------------------------------------------------ values
def padded_limits(vals, frac=0.06, min_pad=0.03, lo_max=None, hi_min=None):
    """Axis limits from the data range padded by frac of the range (at least min_pad) on each side, widened to include lo_max and
    hi_min; the limits are not rounded to ticks, so no tick label sits on a panel edge."""
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    lo, hi = (float(v.min()), float(v.max())) if v.size else (0.0, 1.0)
    if lo_max is not None:
        lo = min(lo, lo_max)
    if hi_min is not None:
        hi = max(hi, hi_min)
    pad = max(min_pad, frac * (hi - lo))
    return round(lo - pad, 6), round(hi + pad, 6)


def ticks_for(lo, hi, cands=(0.05, 0.1, 0.2, 0.25, 0.5, 1.0), max_n=5, edge_frac=0.05):
    """Round ticks strictly inside the limits (not within edge_frac of the range from either edge), at most max_n."""
    span = hi - lo
    for s in cands:
        t = np.arange(math.ceil(lo / s - 1e-9) * s, hi + 1e-9, s)
        t = [round(float(x), 6) for x in t if lo + edge_frac * span <= x <= hi - edge_frac * span]
        if len(t) <= max_n:
            return t
    return [round(lo, 6), round(hi, 6)]


def x_to_cm(x, lim, log=False):
    x = np.asarray(x, float)
    if log:
        return (np.log10(x) - math.log10(lim[0])) / (math.log10(lim[1]) - math.log10(lim[0])) * PW
    return (x - lim[0]) / (lim[1] - lim[0]) * PW


def swarm_offsets(x_cm, d_cm, edge_cm):
    """Vertical offsets (cm) of a one-dimensional beeswarm with one diameter per marker (d_cm, scalar or array; a flagged marker
    counts with its ring): points in the order of x take the candidate offset nearest the centre (candidates every quarter of the
    smallest diameter, with |offset| + d/2 <= edge_cm, so the marker edge stays inside the band) whose centre distance to every
    placed point is at least the mean of the two diameters; a point that finds no free place takes the candidate with the largest
    relative clearance, so a pile of equal values spreads over the whole band instead of hiding markers under each other (overlap
    allowed and counted). Returns (offsets, number of points placed with overlap)."""
    x_cm = np.asarray(x_cm, float)
    n = x_cm.size
    off = np.zeros(n)
    if n == 0:
        return off, 0
    d = np.broadcast_to(np.asarray(d_cm, float), (n,)).astype(float)
    step = 0.25 * float(d.min())
    placed_x, placed_y, placed_d = [], [], []
    n_overlap = 0
    for i in np.argsort(x_cm, kind="stable"):
        half_i = max(edge_cm - 0.5 * d[i], 0.0)
        g = np.arange(0.0, half_i + 1e-9, step)
        cands = sorted(set([0.0] + [float(v) for v in g] + [-float(v) for v in g]), key=lambda v: (abs(v), -v))
        px, py, pd_ = np.asarray(placed_x), np.asarray(placed_y), np.asarray(placed_d)
        best, best_c = None, -np.inf
        for L in cands:
            # relative clearance: centre distance over the required distance (>= 1 means no overlap)
            c = float(np.min(np.hypot(px - x_cm[i], py - L) / (0.5 * (pd_ + d[i])))) if px.size else np.inf
            if c >= 0.999:
                best, best_c = L, c
                break
            if c > best_c + 1e-12:
                best, best_c = L, c
        if best_c < 0.999:
            n_overlap += 1
        off[i] = best
        placed_x.append(x_cm[i])
        placed_y.append(best)
        placed_d.append(d[i])
    return off, n_overlap


def pct(v, q):
    """Nearest-rank percentile (numpy method 'nearest'): a data value of the row, so the percentile line ends on a marker."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return float(np.percentile(v, q, method=PCT_METHOD)) if v.size else np.nan


def marker_d_cm(marker, flagged):
    """Diameter (cm) a marker takes in the beeswarm: the ring when flagged, else the marker (3 % margin)."""
    circle = marker == "o"
    pt = (MS_RING_CIRCLE if circle else MS_RING_SQUARE) + RING_LW if flagged else (MS_CIRCLE if circle else MS_SQUARE * 1.13)
    return pt / 72.0 * 2.54 * 1.03


def build_values(jrp, cop, inp, mode, log):
    """Long table of every drawn number (and the not-drawn companions), with the plot positions. Returns (DataFrame, facts)."""
    configs = sorted(jrp.config_id.astype(str).unique())
    cfg = PRIMARY_CONFIG
    assert cfg in configs, configs          # load_tables refuses tables without S00 rows
    j = jrp[jrp.config_id.astype(str) == cfg].copy()
    k = cop[cop.config_id.astype(str) == cfg].copy()
    level_var = str(j.level_var.iloc[0])
    pairs = list(dict.fromkeys(j.pair.astype(str)))
    primary = "Q_%s" % level_var
    assert primary in pairs, (primary, pairs)
    j["sea_r2"] = j.sea.astype(str).map(lambda s: s if s in SEAS else {v: k_ for k_, v in FI.SEA_DISPLAY.items()}.get(s, s))
    k["sea_r2"] = k.sea.astype(str).map(lambda s: s if s in SEAS else {v: k_ for k_, v in FI.SEA_DISPLAY.items()}.get(s, s))
    bad_sea = sorted(set(j.sea_r2) - set(SEAS))
    assert not bad_sea, "unknown sea labels %s" % bad_sea
    levels = list(dict.fromkeys(j.level.astype(str)))
    lev0 = "1yr" if "1yr" in levels else levels[0]
    rows = []
    facts = dict(config_id=cfg, configs_in_table=configs, level_var=level_var, pairs=pairs, primary_pair=primary, level_read=lev0,
                 mode=mode, n_jrp_rows=int(len(jrp)), n_cop_rows=int(len(cop)))
    order_key = {s: i for i, s in enumerate(SEAS)}

    def add(**kw):
        r = dict(panel="", quantity="", pair="", variable="", sample="", sea_r2="", sea="", hyriv=pd.NA, river_basin_name="",
                 headline=pd.NA, family="", value=np.nan, x_plot=np.nan, y_plot=np.nan, marker="", lo=np.nan, hi=np.nan, unit="", n=pd.NA,
                 drawn="no", note="")
        r.update(kw)
        if r["sea_r2"]:
            r["sea"] = FI.sea_display(r["sea_r2"])
        rows.append(r)

    # ------------------------------------------------------------------ marginals (one row per mouth and pair)
    marg = {}
    for pair in pairs:
        m = j[(j.pair.astype(str) == pair) & (j["sample"].astype(str) == "S_H") & (j.level.astype(str) == lev0)].copy()
        assert m.hyriv.is_unique, "one marginal row per mouth expected for %s" % pair
        # the marginal columns do not vary over samples and levels of a mouth and pair (asserted)
        for col in ("uQ_p", "xi_Q", "uH_p", "xi_H"):
            g = j[j.pair.astype(str) == pair].groupby("hyriv")[col].nunique(dropna=False)
            assert int(g.max()) <= 1, "%s varies within a mouth for %s" % (col, pair)
        m["_o"] = m.sea_r2.map(order_key)
        marg[pair] = m.sort_values(["_o", "hyriv"])
    M = marg[primary]
    # a mouth has a marginal fit when any marginal column of the primary pair is finite; under G2 REFRAME driver 80 fits the
    # marginals only at the Benjamini-Hochberg significant mouths and the headline rivers and writes empty cells elsewhere
    M["fitted_any"] = np.isfinite(M[["uQ_p", "xi_Q", "uH_p", "xi_H"]].to_numpy(float)).any(axis=1)
    facts["n_mouths"] = int(M["fitted_any"].sum())
    facts["n_mouth_rows"] = int(len(M))
    facts["mouths_by_sea"] = {s: int(((M.sea_r2 == s) & M["fitted_any"]).sum()) for s in SEAS}
    facts["mouth_rows_by_sea"] = {s: int((M.sea_r2 == s).sum()) for s in SEAS}
    facts["mouths_without_marginal_fit"] = int((~M["fitted_any"]).sum())
    facts["headline_rivers"] = [dict(hyriv=int(r.hyriv), river=headline_name(r.river_basin_name, r.hyriv), sea=FI.sea_display(r.sea_r2))
                                for r in M.itertuples() if int(r.headline) == 1]     # v3: display names (no 'nan')
    lay = row_layout(facts["mouths_by_sea"])
    facts["layout"] = lay
    lims = {}
    lims["a"] = A_AXIS
    xi_all = np.concatenate([M.xi_Q.to_numpy(float), M.xi_H.to_numpy(float)])
    lims["b"] = padded_limits(xi_all, lo_max=-0.05, hi_min=0.05)
    lims["c"] = P_AXIS

    def edge_cm_of(s):
        return BAND_FRAC * lay[s]["r"] * UNIT_CM
    overlaps = {}
    for var, cp, cx, cg, cs, csl, cagr, unit_u in (("Q", "uQ_p", "xi_Q", "gev_flag_Q", "score_test_p_selected_Q", "score_test_lowest_not_rejected_p_Q",
                                                     "score_test_agrees_cv_Q", "m3 s-1"),
                                                    ("TWLd", "uH_p", "xi_H", "gev_flag_H", "score_test_p_selected_H", "score_test_lowest_not_rejected_p_H",
                                                     "score_test_agrees_cv_H", "m")):
        upper = var == "Q"
        for s in SEAS:
            g = M[M.sea_r2 == s]
            y0 = row_y(lay, s, upper)
            edge_cm = edge_cm_of(s)
            mk = "o" if upper else "s"
            flag = np.array([np.isfinite(float(x)) and int(float(x)) == 1 for x in g[cg].to_numpy(float)], bool)
            for panel, col, lim, logx in (("a", cp, lims["a"], False), ("b", cx, lims["b"], False), ("c", cs, lims["c"], True)):
                v = g[col].to_numpy(float)
                ok = np.isfinite(v)
                xp = np.where(ok, v, np.nan)
                if panel == "c":
                    xp = np.where(ok, np.maximum(v, P_FLOOR), np.nan)
                ring = flag if panel == "b" else np.zeros(v.size, bool)
                offs = np.full(v.size, np.nan)
                if ok.any():
                    dd = np.array([marker_d_cm(mk, bool(f)) for f in ring[ok]])
                    o, nov = swarm_offsets(x_to_cm(xp[ok], lim, logx), dd, edge_cm)
                    offs[ok] = o
                    overlaps["%s %s %s" % (panel, var, s)] = nov
                for i, r in enumerate(g.itertuples()):
                    note = ""
                    if panel == "c" and ok[i] and v[i] <= P_FLOOR:
                        note = "at or below the axis floor %g, drawn at the floor tick" % P_FLOOR
                    if not ok[i] and not bool(r.fitted_any):
                        why = "no (no marginal fit: outside the copula work)"
                    else:
                        why = "no (missing value)"
                    add(panel=panel, quantity={"a": "threshold_probability_p", "b": "gpd_shape_xi", "c": "score_test_p_selected"}[panel],
                        pair=primary, variable=var, sea_r2=s, hyriv=int(r.hyriv), river_basin_name=str(r.river_basin_name), headline=int(r.headline),
                        value=v[i], x_plot=xp[i], y_plot=(y0 + offs[i] / UNIT_CM) if ok[i] else np.nan,
                        marker=("%s ring" % mk) if ring[i] else ("%s filled" % mk), unit="1",
                        drawn="yes" if ok[i] else why, note=note)
                # row summaries
                vv = v[ok]
                n_ok = int(ok.sum())
                if panel in ("a", "b"):
                    med = float(np.median(vv)) if n_ok else np.nan
                    add(panel=panel, quantity={"a": "threshold_probability_p", "b": "gpd_shape_xi"}[panel] + "_median", pair=primary, variable=var,
                        sea_r2=s, value=med, x_plot=med, y_plot=y0, unit="1", n=n_ok,
                        drawn="yes (median bar)" if n_ok >= MIN_N_SUMMARY else "no (fewer than %d mouths)" % MIN_N_SUMMARY)
                if panel == "b":
                    for q in (10, 90):
                        add(panel="b", quantity="gpd_shape_xi_p%d" % q, pair=primary, variable=var, sea_r2=s, value=pct(vv, q), x_plot=pct(vv, q),
                            y_plot=y0, unit="1", n=n_ok,
                            drawn="yes (percentile line)" if n_ok >= MIN_N_PCT else "no (fewer than %d mouths)" % MIN_N_PCT)
                    add(panel="b", quantity="gev_flag_count", pair=primary, variable=var, sea_r2=s,
                        value=float(np.nansum(g[cg].to_numpy(float))), unit="mouths", n=int(np.isfinite(g[cg].to_numpy(float)).sum()),
                        drawn="yes (ringed markers)", note="gev_flag 0 includes mouths where the GEV check could not be compared (driver 80 "
                                                            "writes int(bool(flagged)) and MC.gev_check sets flagged False when not comparable)")
                if panel == "c":
                    add(panel="c", quantity="score_test_p_selected_le_0p05_count", pair=primary, variable=var, sea_r2=s,
                        value=float((vv <= 0.05).sum()), unit="mouths", n=n_ok, drawn="no (count of the drawn markers left of the 0.05 line)")
            # companions, not drawn
            for r in g.itertuples():
                for q, col, unit in (("threshold_value_u", "uQ" if upper else "uH", unit_u), ("gpd_scale_sigma", "sigma_Q" if upper else "sigma_H", unit_u),
                                     ("cluster_rate_lambda", "lambda_Q" if upper else "lambda_H", "clusters per water year"),
                                     ("score_test_lowest_not_rejected_p", csl, "1"), ("score_test_agrees_cv", cagr, "1"), ("gev_flag", cg, "1")):
                    add(panel="not_drawn", quantity=q, pair=primary, variable=var, sea_r2=s, hyriv=int(r.hyriv), river_basin_name=str(r.river_basin_name),
                        value=float(getattr(r, col)) if pd.notna(getattr(r, col)) else np.nan, unit=unit, drawn="no")
    facts["swarm_overlaps"] = {k_: v_ for k_, v_ in overlaps.items() if v_}
    # floor of one cluster per water year (spec 4.1), recorded
    facts["floor_violations"] = {v: int((M["lambda_%s" % ("Q" if v == "Q" else "H")].to_numpy(float) < 1.0).sum()) for v in ("Q", "TWLd")}
    # ------------------------------------------------------------------ copulas (primary pair; per mouth and sample)
    jc = j[(j.pair.astype(str) == primary) & (j.level.astype(str) == lev0) & (j["sample"].astype(str).isin(["S_H", "S_Q"]))]
    kc = k[k.pair.astype(str) == primary]
    K = kc.merge(jc[["hyriv", "sample", "family", "family_alt", "theta", "theta2", "theta_lo", "theta_hi", "family_boot_share", "n_sample",
                     "tau_sample", "headline"]], on=["hyriv", "sample"], how="left", validate="one_to_one")
    assert len(K) == len(kc)
    mism = K[K.selected.astype(str) != K.family.astype(str)]
    facts["family_mismatch_copula_vs_jrp"] = int(len(mism))
    assert len(mism) == 0, "selected (copula table) differs from family (jrp table) at %d rows" % len(mism)
    tau_diff = np.nanmax(np.abs(K.tau.to_numpy(float) - K.tau_sample.to_numpy(float))) if len(K) else 0.0
    facts["max_abs_tau_copula_minus_tau_sample_jrp"] = float(tau_diff) if np.isfinite(tau_diff) else None
    K["tau_C"] = [copula_tau(f, t, t2) for f, t, t2 in zip(K.selected.astype(str), K.theta, K.theta2)]
    K["tau_C_lo"] = [copula_tau(f, t) if f != "independence" else np.nan for f, t in zip(K.selected.astype(str), K.theta_lo)]
    K["tau_C_hi"] = [copula_tau(f, t) if f != "independence" else np.nan for f, t in zip(K.selected.astype(str), K.theta_hi)]
    fitted_any = dict(zip(M.hyriv.astype("int64"), M["fitted_any"]))
    K["marginal_fit"] = [bool(fitted_any.get(int(h), False)) for h in K.hyriv]
    K["_o"] = K.sea_r2.map(order_key)
    K = K.sort_values(["_o", "sample", "hyriv"])
    lims["e"] = padded_limits(K.tau_C.to_numpy(float), lo_max=-0.05, hi_min=0.3)
    lims["f"] = P_AXIS
    fam_counts = {}
    for smp in ("S_Q", "S_H"):
        upper = smp == "S_Q"
        mk = "o" if upper else "s"
        for s in SEAS:
            g = K[(K.sea_r2 == s) & (K["sample"].astype(str) == smp)]
            y0 = row_y(lay, s, upper)
            edge_cm = edge_cm_of(s)
            # (d) counts by family; no copula: 'none' (not fitted: the mouth has marginal fits, n < 30 or no fit) and 'outside' (no
            # marginal fit either: outside the copula work under G2 REFRAME)
            sel_ = g.selected.astype(str)
            cnt = {f: int((sel_ == f).sum()) for f in FAMILIES}
            cnt["none"] = int(((~sel_.isin(FAMILIES)) & g.marginal_fit).sum())
            cnt["outside"] = int(((~sel_.isin(FAMILIES)) & ~g.marginal_fit).sum())
            fam_counts[(s, smp)] = cnt
            left = 0
            for f in FAMILIES + ("none", "outside"):
                add(panel="d", quantity="family_count", pair=primary, sample=smp, sea_r2=s, family=f, value=float(cnt[f]), x_plot=float(left),
                    y_plot=y0, lo=float(left), hi=float(left + cnt[f]), unit="mouths", n=int(len(g)), drawn="yes (bar segment)" if cnt[f] else "no (zero)")
                left += cnt[f]
            add(panel="d", quantity="structural_range_count", pair=primary, sample=smp, sea_r2=s,
                value=float((g.alternative.astype(str) != "none").sum()), unit="mouths", n=int(len(g)), drawn="no")
            add(panel="d", quantity="admissible_count", pair=primary, sample=smp, sea_r2=s, value=float(np.nansum(g.admissible.to_numpy(float))),
                unit="mouths", n=int(len(g)), drawn="no", note="sample tau significant against its N1 null at 0.05 (spec 4.5)")
            add(panel="d", quantity="tail_dependent_admitted_count", pair=primary, sample=smp, sea_r2=s,
                value=float((g.tail_class.astype(str) == "tail dependent admitted").sum()), unit="mouths", n=int(len(g)), drawn="no")
            # (e) tau of the fitted copula and (f) CvM p
            rej = np.array([pd.notna(x) and int(x) == 1 for x in g.cvm_bh_reject], bool)
            for panel, col, lim, logx in (("e", "tau_C", lims["e"], False), ("f", "cvm_p_mult", lims["f"], True)):
                v = g[col].to_numpy(float)
                ok = np.isfinite(v)
                xp = np.where(ok, np.maximum(v, P_FLOOR) if panel == "f" else v, np.nan)
                ring = rej if panel == "f" else np.zeros(v.size, bool)
                offs = np.full(v.size, np.nan)
                if ok.any():
                    dd = np.array([marker_d_cm(mk, bool(f_)) for f_ in ring[ok]])
                    o, nov = swarm_offsets(x_to_cm(xp[ok], lim, logx), dd, edge_cm)
                    offs[ok] = o
                    if nov:
                        facts["swarm_overlaps"]["%s %s %s" % (panel, smp, s)] = nov
                for i, r in enumerate(g.itertuples()):
                    if ok[i]:
                        why = "yes"
                    elif not bool(r.marginal_fit):
                        why = "no (outside the copula work: no marginal fit)"
                    else:
                        why = "no (not fitted)"
                    add(panel=panel, quantity="copula_tau_fitted" if panel == "e" else "cvm_p_multiplier", pair=primary, sample=smp, sea_r2=s,
                        hyriv=int(r.hyriv), river_basin_name=str(r.river_basin_name), headline=int(r.headline) if pd.notna(r.headline) else pd.NA,
                        family=str(r.selected), value=v[i], x_plot=xp[i], y_plot=(y0 + offs[i] / UNIT_CM) if ok[i] else np.nan,
                        marker=("%s ring" % mk) if ring[i] else ("%s filled" % mk),
                        lo=float(r.tau_C_lo) if panel == "e" else np.nan, hi=float(r.tau_C_hi) if panel == "e" else np.nan,
                        unit="1", n=int(r.n) if pd.notna(r.n) else pd.NA, drawn=why,
                        note=("lo and hi: tau of the family at theta_lo and theta_hi (90 %% bootstrap interval of theta over the replicates that "
                              "reselected the family, share %.3f); not drawn" % float(r.family_boot_share)) if (panel == "e" and np.isfinite(r.tau_C_lo)) else
                        ("at or below the axis floor %g, drawn at the floor tick" % P_FLOOR if (panel == "f" and ok[i] and v[i] <= P_FLOOR) else ""))
                vv = v[ok]
                n_ok = int(ok.sum())
                if panel == "e":
                    for q, val in (("median", float(np.median(vv)) if n_ok else np.nan), ("p10", pct(vv, 10)), ("p90", pct(vv, 90))):
                        need = MIN_N_SUMMARY if q == "median" else MIN_N_PCT
                        add(panel="e", quantity="copula_tau_fitted_%s" % q, pair=primary, sample=smp, sea_r2=s, value=val, x_plot=val, y_plot=y0,
                            unit="1", n=n_ok, drawn=("yes (%s)" % ("median bar" if q == "median" else "percentile line")) if n_ok >= need
                            else "no (fewer than %d mouths)" % need)
                else:
                    add(panel="f", quantity="cvm_bh_reject_count", pair=primary, sample=smp, sea_r2=s,
                        value=float(np.nansum(g.cvm_bh_reject.to_numpy(float))), unit="mouths", n=n_ok, drawn="yes (ringed markers)")
                    add(panel="f", quantity="cvm_p_mult_le_0p05_not_rejected_count", pair=primary, sample=smp, sea_r2=s,
                        value=float(((v <= 0.05) & ok & ~rej).sum()), unit="mouths", n=n_ok, drawn="no",
                        note="raw p at or below 0.05 but not rejected by the Benjamini-Hochberg filter (filled markers)")
            for r in g.itertuples():
                for q, val, unit in (("tau_sample", r.tau, "1"), ("tau_N1_p", r.tau_N1_p, "1"), ("family_boot_share", r.family_boot_share, "1"),
                                     ("theta", r.theta, "1"), ("theta2", r.theta2, "1"), ("delta_aic", r.delta_aic, "1"), ("cvm_Sn", r.cvm_Sn, "1"),
                                     ("cvm_p_parametric", r.cvm_p_param, "1")):
                    add(panel="not_drawn", quantity=q, pair=primary, sample=smp, sea_r2=s, hyriv=int(r.hyriv), river_basin_name=str(r.river_basin_name),
                        family=str(r.selected), value=float(val) if pd.notna(val) else np.nan, unit=unit, drawn="no",
                        note="alternative family %s" % r.alternative if str(r.alternative) != "none" else "")
    facts["family_counts"] = {"%s %s" % (s, smp): v for (s, smp), v in fam_counts.items()}
    facts["d_xmax"] = int(max(sum(v.values()) for v in fam_counts.values()))
    # ------------------------------------------------------------------ second pair (sensitivity), not drawn
    for pair in pairs:
        if pair == primary:
            continue
        m2 = marg[pair]
        for r in m2.itertuples():
            for q, col in (("threshold_probability_p", "uH_p"), ("gpd_shape_xi", "xi_H"), ("score_test_p_selected", "score_test_p_selected_H"),
                           ("gev_flag", "gev_flag_H")):
                add(panel="not_drawn_second_pair", quantity=q, pair=pair, variable=pair.split("_", 1)[1], sea_r2=r.sea_r2, hyriv=int(r.hyriv),
                    river_basin_name=str(r.river_basin_name), value=float(getattr(r, col)) if pd.notna(getattr(r, col)) else np.nan, unit="1",
                    drawn="no (pair %s is a sensitivity, spec 4.8)" % pair)
        k2 = k[k.pair.astype(str) == pair]
        j2 = j[(j.pair.astype(str) == pair) & (j.level.astype(str) == lev0)]
        K2 = k2.merge(j2[["hyriv", "sample", "theta", "theta2"]], on=["hyriv", "sample"], how="left")
        for r in K2.itertuples():
            for q, val in (("copula_tau_fitted", copula_tau(str(r.selected), r.theta, r.theta2)), ("cvm_p_multiplier", r.cvm_p_mult),
                           ("cvm_bh_reject", r.cvm_bh_reject)):
                add(panel="not_drawn_second_pair", quantity=q, pair=pair, sample=str(r.sample), sea_r2=r.sea_r2, hyriv=int(r.hyriv),
                    river_basin_name=str(r.river_basin_name), family=str(r.selected), value=float(val) if pd.notna(val) else np.nan, unit="1",
                    drawn="no (pair %s is a sensitivity, spec 4.8)" % pair)
    facts["lims"] = {k_: [float(v_[0]), float(v_[1])] for k_, v_ in lims.items()}
    facts["K"] = K
    facts["M"] = M
    df = pd.DataFrame(rows)
    return df, facts


# ------------------------------------------------------------------------------------------------ drawing helpers
def cm_to_fig(fig, x_cm, y_cm):
    W, H = fig.get_size_inches() * 2.54
    return x_cm / W, y_cm / H


def text_extent_cm(fig, t):
    e = t.get_window_extent(fig.canvas.get_renderer())
    return e.x0 / fig.dpi * 2.54, e.x1 / fig.dpi * 2.54, e.y0 / fig.dpi * 2.54, e.y1 / fig.dpi * 2.54


def sub_label(fig, x_right_cm, y_cm, base, sub, fs=None, fs_sub=None, drop_pt=2.0, gid=None, gap_cm=0.02):
    """Label with a subscript drawn as two Arial runs, both at least 7 pt (the subscript lowered by drop_pt), right-aligned at
    x_right_cm (as the raised and lowered runs of Tables S1 and 2). Returns the two Text artists."""
    fs = FI.FS_BASE if fs is None else fs
    fs_sub = FI.FS_MIN if fs_sub is None else fs_sub
    xf, yf = cm_to_fig(fig, x_right_cm, y_cm)
    tr = offset_copy(fig.transFigure, fig=fig, x=0.0, y=-drop_pt, units="points")
    ts = fig.text(xf, yf, sub, ha="right", va="center", fontsize=fs_sub, transform=tr, gid=gid)
    x0, _, _, _ = text_extent_cm(fig, ts)
    xb, _ = cm_to_fig(fig, x0 - gap_cm, y_cm)
    tb = fig.text(xb, yf, base, ha="right", va="center", fontsize=fs, gid=gid)
    return tb, ts


def fig_marker(fig, x_cm, y_cm, marker, size, face, edge="black", mew=MEW):
    xf, yf = cm_to_fig(fig, x_cm, y_cm)
    fig.add_artist(Line2D([xf], [yf], transform=fig.transFigure, marker=marker, markersize=size, markerfacecolor=face, markeredgecolor=edge,
                          markeredgewidth=mew, linestyle="none"))


def add_watermark(ax, fig, log):
    """Large light diagonal watermark over the panel, rotated along the panel diagonal and sized to stay inside the panel."""
    ren = fig.canvas.get_renderer()
    bb = ax.get_window_extent(ren)
    ang = math.degrees(math.atan2(bb.height, bb.width))
    fs = 14.0
    t = ax.text(0.5, 0.5, WATERMARK, transform=ax.transAxes, ha="center", va="center", rotation=ang, rotation_mode="anchor", fontsize=fs,
                color="#8C8C8C", alpha=0.38, zorder=30, gid=GID_WATERMARK, linespacing=1.1, multialignment="center", clip_on=False)
    for _ in range(4):
        e = t.get_window_extent(ren)
        sc = min(0.90 * bb.width / e.width, 0.90 * bb.height / e.height)
        fs = max(9.0, min(16.0, fs * sc))
        t.set_fontsize(round(fs * 2) / 2.0)
    e = t.get_window_extent(ren)
    inside = e.x0 >= bb.x0 and e.x1 <= bb.x1 and e.y0 >= bb.y0 and e.y1 <= bb.y1
    return dict(fontsize=float(t.get_fontsize()), angle_deg=round(ang, 1), inside_panel=bool(inside))


def style_panel(ax, lim, logx=False):
    ax.set_ylim(0.0, Y_TOP_U)
    ax.set_yticks([])
    if logx:
        ax.set_xscale("log")
    ax.set_xlim(*lim)
    ax.tick_params(axis="x", which="major", length=2.2, pad=1.5, labelsize=FI.FS_BASE, width=0.5)
    ax.tick_params(axis="x", which="minor", length=1.2, width=0.4)
    FI.box_panel(ax)


def vguides(ax, xs, colour=COL_GRID, lw=0.35, ls="-", z=0.6):
    for x in xs:
        ln = ax.plot([x, x], [0.0, Y_TOP_U], color=colour, linewidth=lw, linestyle=ls, zorder=z, solid_capstyle="butt")[0]
        ln.set_gid(MH.GID_BASEMAP)


def sel(vals, **kw):
    m = np.ones(len(vals), bool)
    for k_, v_ in kw.items():
        m &= (vals[k_].astype(str) == str(v_)).to_numpy()
    return vals[m]


def draw_swarm(ax, g, colour_of):
    """Markers of one panel from the values rows g (x_plot, y_plot, marker 'o filled', 's ring' ...): every marker keeps its colour
    (sea or family); a flagged marker ('ring') gets a black ring around it. Markers lie above the median bars and percentile lines.
    Returns the number of ringed markers."""
    n_ring = 0
    for r in g.itertuples():
        if not (np.isfinite(r.x_plot) and np.isfinite(r.y_plot)):
            continue
        mk, kind = str(r.marker).split()
        ms = MS_CIRCLE if mk == "o" else MS_SQUARE
        ax.scatter([r.x_plot], [r.y_plot], s=ms ** 2, marker=mk, c=colour_of(r), edgecolors="black", linewidths=MEW, zorder=3.0)
        if kind == "ring":
            mr = MS_RING_CIRCLE if mk == "o" else MS_RING_SQUARE
            ax.scatter([r.x_plot], [r.y_plot], s=mr ** 2, marker=mk, facecolors="none", edgecolors="black", linewidths=RING_LW, zorder=3.1)
            n_ring += 1
    return n_ring


def draw_summary(ax, vals, panel, qbase, key, lay):
    """Median bar (black, 1.1 pt; rows with at least MIN_N_SUMMARY mouths) and nearest-rank 10th to 90th percentile line (0.6 pt;
    rows with at least MIN_N_PCT mouths), both drawn BEHIND the markers (zorder below 3), so that no marker is hidden; the bar
    reaches MEDIAN_FRAC of the row height, beyond the swarm band, so its ends show above and below a pile. Returns (bars, lines)."""
    med = vals[(vals.panel == panel) & (vals.quantity == qbase + "_median") & vals.drawn.astype(str).str.startswith("yes")]
    n_lines = 0
    for r in med.itertuples():
        y = r.y_plot
        if panel in ("b", "e"):
            lo = vals[(vals.panel == panel) & (vals.quantity == qbase + "_p10") & (vals[key] == getattr(r, key)) & (vals.sea_r2 == r.sea_r2)
                      & vals.drawn.astype(str).str.startswith("yes")]
            hi = vals[(vals.panel == panel) & (vals.quantity == qbase + "_p90") & (vals[key] == getattr(r, key)) & (vals.sea_r2 == r.sea_r2)
                      & vals.drawn.astype(str).str.startswith("yes")]
            if len(lo) and len(hi):
                ax.plot([float(lo.x_plot.iloc[0]), float(hi.x_plot.iloc[0])], [y, y], color="black", linewidth=0.6, zorder=2.4,
                        solid_capstyle="butt")
                n_lines += 1
        hh = MEDIAN_FRAC * lay[r.sea_r2]["r"]
        ax.plot([r.x_plot, r.x_plot], [y - hh, y + hh], color="black", linewidth=1.1, zorder=2.5, solid_capstyle="butt")
    return len(med), n_lines


def minus_labels(ticks, fmt="%g"):
    """Tick labels with U+2212 for negative values (house practice of scripts 92, 97 and 99)."""
    return [(fmt % t).replace("-", MINUS) for t in ticks]


def segment_patch(xy, w, h, f, transform=None):
    """Bar segment of (d) (or its key swatch): the family colour with a black edge; 'none' (not fitted) white with grey hatching;
    'outside' (outside the copula work under G2 REFRAME) white with a dotted grey edge."""
    kw = dict(transform=transform) if transform is not None else {}
    if f == "none":
        return Rectangle(xy, w, h, facecolor="white", edgecolor=COL_REF, linewidth=0.35, hatch="//////", zorder=2.0, **kw)
    if f == "outside":
        return Rectangle(xy, w, h, facecolor="white", edgecolor=COL_REF, linewidth=0.6, linestyle=(0, (1.2, 1.0)), zorder=2.0, **kw)
    return Rectangle(xy, w, h, facecolor=FAMILY_COLOUR[f], edgecolor="black", linewidth=0.35, zorder=2.0, **kw)


def key_text(fig, arts, x, y, text):
    xf, yf = cm_to_fig(fig, x, y)
    t = fig.text(xf, yf, text, ha="left", va="center", fontsize=FI.FS_LEGEND)
    arts.append(t)
    return text_extent_cm(fig, t)[1]


def key_swatch(fig, arts, x, y, f, dry=False):
    """Swatch (0.30 x 0.20 cm) and label of a family (or 'none', 'outside'); dry: only the end position, nothing kept."""
    tmp = []
    xf, yf = cm_to_fig(fig, x, y - 0.10)
    wf, hf = cm_to_fig(fig, 0.30, 0.20)
    p_ = segment_patch((xf, yf), wf, hf, f, transform=fig.transFigure)
    fig.add_artist(p_)
    tmp.append(p_)
    end = key_text(fig, tmp, x + 0.38, y, FAMILY_LABEL[f])
    if dry:
        for a_ in tmp:
            a_.remove()
    else:
        arts.extend(tmp)
    return end


def key_median(fig, arts, x, y):
    xf0, yf0 = cm_to_fig(fig, x + 0.06, y - 0.13)
    xf1, yf1 = cm_to_fig(fig, x + 0.06, y + 0.13)
    ln = Line2D([xf0, xf1], [yf0, yf1], transform=fig.transFigure, color="black", linewidth=1.1, solid_capstyle="butt")
    fig.add_artist(ln)
    arts.append(ln)
    return key_text(fig, arts, x + 0.22, y, "Median (%d or more mouths)" % MIN_N_SUMMARY)


def key_pct(fig, arts, x, y):
    xf0, yf0 = cm_to_fig(fig, x, y)
    xf1, _ = cm_to_fig(fig, x + 0.45, y)
    ln = Line2D([xf0, xf1], [yf0, yf0], transform=fig.transFigure, color="black", linewidth=0.6, solid_capstyle="butt")
    fig.add_artist(ln)
    arts.append(ln)
    return key_text(fig, arts, x + 0.55, y, "10th to 90th percentile (%d or more)" % MIN_N_PCT)


def key_ring(fig, arts, x, y):
    for dx, mk, ms, mr in ((0.09, "o", MS_CIRCLE, MS_RING_CIRCLE), (0.33, "s", MS_SQUARE, MS_RING_SQUARE)):
        xf, yf = cm_to_fig(fig, x + dx, y)
        a1_ = Line2D([xf], [yf], transform=fig.transFigure, marker=mk, markersize=ms, markerfacecolor="white", markeredgecolor="black",
                     markeredgewidth=MEW, linestyle="none")
        a2_ = Line2D([xf], [yf], transform=fig.transFigure, marker=mk, markersize=mr, markerfacecolor="none", markeredgecolor="black",
                     markeredgewidth=RING_LW, linestyle="none")
        fig.add_artist(a1_)
        fig.add_artist(a2_)
        arts.extend([a1_, a2_])
    return key_text(fig, arts, x + 0.52, y, "Ring: GEV check flag (b), Benjamini-Hochberg rejection (f)")


def draw(fig, vals, facts, synthetic, log):
    lims = facts["lims"]
    lay = facts["layout"]
    axes = {}
    for (letter, x0, y0) in (("a", XS[0], Y1), ("b", XS[1], Y1), ("c", XS[2], Y1), ("d", XS[0], Y2), ("e", XS[1], Y2), ("f", XS[2], Y2)):
        axes[letter] = FI.add_axes_cm(fig, x0, y0, PW, PH)
    # (a) threshold probability
    ax = axes["a"]
    style_panel(ax, lims["a"])
    ax.xaxis.set_major_locator(FixedLocator(list(A_TICKS)))
    ax.xaxis.set_major_formatter(FixedFormatter(list(A_LABELS)))
    ax.xaxis.set_minor_locator(FixedLocator(list(CV_PROBS)))
    vguides(ax, [t for t in A_TICKS if t not in (0.90,)])
    g = vals[(vals.panel == "a") & (vals.quantity == "threshold_probability_p")]
    draw_swarm(ax, g, lambda r: FI.sea_colour(r.sea_r2))
    n_med_a, _ = draw_summary(ax, vals, "a", "threshold_probability_p", "variable", lay)
    # (b) GPD shape
    ax = axes["b"]
    style_panel(ax, lims["b"])
    tb = ticks_for(*lims["b"])
    ax.xaxis.set_major_locator(FixedLocator(tb))
    ax.xaxis.set_major_formatter(FixedFormatter(minus_labels(tb)))
    vguides(ax, [t for t in tb if abs(t) > 1e-9])
    vguides(ax, [0.0], colour=COL_REF, lw=0.5, ls=(0, (1.0, 1.2)), z=0.7)
    g = vals[(vals.panel == "b") & (vals.quantity == "gpd_shape_xi")]
    n_ring_b = draw_swarm(ax, g, lambda r: FI.sea_colour(r.sea_r2))
    n_med_b, n_pct_b = draw_summary(ax, vals, "b", "gpd_shape_xi", "variable", lay)
    # (c) score test p
    ax = axes["c"]
    style_panel(ax, lims["c"], logx=True)
    ax.xaxis.set_major_locator(FixedLocator(list(P_TICKS)))
    ax.xaxis.set_major_formatter(FixedFormatter(list(P_LABELS)))
    ax.xaxis.set_minor_formatter(NullFormatter())
    vguides(ax, [t for t in P_TICKS if t != 0.05])
    vguides(ax, [0.05], colour=COL_REF, lw=0.5, ls=(0, (3.0, 1.5)), z=0.7)
    g = vals[(vals.panel == "c") & (vals.quantity == "score_test_p_selected")]
    draw_swarm(ax, g, lambda r: FI.sea_colour(r.sea_r2))
    # (d) family counts
    ax = axes["d"]
    xmax = max(5, facts["d_xmax"])
    step = 5 if xmax > 12 else (2 if xmax > 5 else 1)
    dlim = (0.0, float(xmax) + max(0.6, 0.03 * xmax))
    style_panel(ax, dlim)
    td = [float(t) for t in np.arange(0, dlim[1] + 1e-9, step) if t <= dlim[1] - 0.05 * dlim[1]]
    ax.xaxis.set_major_locator(FixedLocator(td))
    ax.xaxis.set_major_formatter(FixedFormatter(["%d" % t for t in td]))
    vguides(ax, td[1:])
    g = vals[(vals.panel == "d") & (vals.quantity == "family_count") & vals.drawn.astype(str).str.startswith("yes")]
    seg_labels = []
    for r in g.itertuples():
        f = str(r.family)
        h = BAR_U
        ax.add_patch(segment_patch((r.lo, r.y_plot - h / 2), r.hi - r.lo, h, f))
        seg_labels.append((r, f))
    n_seg_lab = 0
    cm_per_unit_x = PW / (dlim[1] - dlim[0])
    for r, f in seg_labels:
        if f == "none":
            continue                      # no count over the hatching
        wcm = (r.hi - r.lo) * cm_per_unit_x
        col = FAMILY_COLOUR.get(f, "#FFFFFF")
        lum = float(np.dot(matplotlib.colors.to_rgb(col), [0.2126, 0.7152, 0.0722]))
        t = ax.text(0.5 * (r.lo + r.hi), r.y_plot, "%d" % int(r.value), ha="center", va="center", fontsize=FI.FS_MIN,
                    color="white" if lum < 0.40 else "black", zorder=3.0, gid=GID_INSIDE)
        x0, x1, y0_, y1_ = text_extent_cm(fig, t)
        if (x1 - x0) + 0.06 > wcm:
            t.remove()
        else:
            n_seg_lab += 1
    # (e) tau of the fitted copula
    ax = axes["e"]
    style_panel(ax, lims["e"])
    te = ticks_for(*lims["e"], cands=(0.1, 0.2, 0.25, 0.5))
    ax.xaxis.set_major_locator(FixedLocator(te))
    ax.xaxis.set_major_formatter(FixedFormatter(minus_labels(te)))
    vguides(ax, [t for t in te if abs(t) > 1e-9])
    vguides(ax, [0.0], colour=COL_REF, lw=0.5, ls=(0, (1.0, 1.2)), z=0.7)
    g = vals[(vals.panel == "e") & (vals.quantity == "copula_tau_fitted")]
    draw_swarm(ax, g, lambda r: FAMILY_COLOUR.get(str(r.family), "#FFFFFF"))
    n_med_e, n_pct_e = draw_summary(ax, vals, "e", "copula_tau_fitted", "sample", lay)
    # (f) CvM p: light guides at every tick, no 0.05 line (the filter is Benjamini-Hochberg across mouths, shown by the rings)
    ax = axes["f"]
    style_panel(ax, lims["f"], logx=True)
    ax.xaxis.set_major_locator(FixedLocator(list(P_TICKS)))
    ax.xaxis.set_major_formatter(FixedFormatter(list(P_LABELS)))
    ax.xaxis.set_minor_formatter(NullFormatter())
    vguides(ax, list(P_TICKS))
    g = vals[(vals.panel == "f") & (vals.quantity == "cvm_p_multiplier")]
    n_ring_f = draw_swarm(ax, g, lambda r: FAMILY_COLOUR.get(str(r.family), "#FFFFFF"))
    # sea labels, colour strips and row labels left of (a) and (d)
    for yb in (Y1, Y2):
        for s in SEAS:
            lo, hi = lay[s]["lo"], lay[s]["hi"]
            y_lo, y_hi = yb + lo * UNIT_CM, yb + hi * UNIT_CM
            xf, yf = cm_to_fig(fig, STRIP_X, y_lo)
            wf, hf = cm_to_fig(fig, STRIP_W, y_hi - y_lo)
            fig.add_artist(Rectangle((xf, yf), wf, hf, transform=fig.transFigure, facecolor=FI.sea_colour(s), edgecolor="black", linewidth=0.4))
            xf, yf = cm_to_fig(fig, SEA_TEXT_RIGHT, 0.5 * (y_lo + y_hi))
            fig.text(xf, yf, SEA_TEXT[s], ha="right", va="center", fontsize=FI.FS_BASE, linespacing=0.95)
    for s in SEAS:
        for upper, lab in ((True, "Q"), (False, "TWLd")):
            xf, yf = cm_to_fig(fig, SUBLABEL_RIGHT, Y1 + row_y(lay, s, upper) * UNIT_CM)
            fig.text(xf, yf, lab, ha="right", va="center", fontsize=FI.FS_BASE)
        for upper, sub in ((True, "Q"), (False, "H")):
            dy = (1.0 if upper else -1.0) * S_LABEL_SPREAD_PT / 72.0 * 2.54
            sub_label(fig, SUBLABEL_RIGHT, Y2 + row_y(lay, s, upper) * UNIT_CM + dy, "S", sub, fs=S_BASE_PT, fs_sub=FI.FS_MIN,
                      drop_pt=S_SUB_DROP_PT, gap_cm=S_SUB_GAP_CM)
    # letters and titles above the panels
    titles = {"a": "Threshold choice", "b": "GPD fit", "c": "Score test", "d": "Copula family (Q, TWLd)", "e": "Copula dependence",
              "f": "Copula goodness of fit"}
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    letters = {}
    for L, ax in axes.items():
        t = FI.panel_letter(ax, "(%s)" % L, x=0.0, y=1.0 + 0.14 / PH)
        t.set_va("bottom")
        t.update_bbox_position_size(ren)
        bb = t.get_bbox_patch().get_window_extent(ren)
        x1 = ax.transAxes.inverted().transform((bb.x1, bb.y1))[0]
        yb = ax.transAxes.inverted().transform((bb.x0, 0.5 * (bb.y0 + bb.y1)))[1]
        ax.text(x1 + 0.12 / PW, yb, titles[L], transform=ax.transAxes, ha="left", va="center", fontsize=FI.FS_LABEL, gid=MH.GID_LEGEND)
        letters[L] = t
    # x labels
    xlabels = {"a": r"Threshold probability $\mathit{p}$", "b": r"GPD shape $\mathit{\xi}$", "c": r"Score test $\mathit{p}$ at the threshold",
               "d": "Mouths", "e": r"Kendall $\mathit{\tau}$ of the fitted copula", "f": r"Multiplier Cramér-von Mises $\mathit{p}$"}
    for L, ax in axes.items():
        ax.set_xlabel(xlabels[L], fontsize=FI.FS_LABEL, labelpad=2.0)
    # keys below the panels, left-aligned at KEY_X0: line 1 the families (grouped by the upper tail dependence of the family), line
    # 2 the glyphs; 'not fitted' and 'outside the copula work' (only when present) go to the end of line 2 when they fit, else to a
    # third line, and the key lines move up (KEY_LINES_3)
    n_none = int(vals[(vals.panel == "d") & (vals.quantity == "family_count") & (vals.family == "none")].value.sum())
    n_out = int(vals[(vals.panel == "d") & (vals.quantity == "family_count") & (vals.family == "outside")].value.sum())
    extras = [f for f, n in (("none", n_none), ("outside", n_out)) if n]
    right = KEY_RIGHT_CM
    ys = KEY_LINES_2
    for attempt in range(2):
        arts = []
        x = KEY_X0
        for head, fams in (("No upper tail dependence:", NO_UPPER_TAIL), ("Upper tail dependence:", UPPER_TAIL)):
            x = key_text(fig, arts, x, ys[0], head) + 0.14
            for f in fams:
                x = key_swatch(fig, arts, x, ys[0], f) + 0.26
            x += 0.14
        legend_end = x - 0.40
        x = KEY_X0
        x = key_median(fig, arts, x, ys[1]) + 0.30
        if n_pct_b + n_pct_e:
            x = key_pct(fig, arts, x, ys[1]) + 0.30       # key entry only when a percentile line is drawn
        x = key_ring(fig, arts, x, ys[1])
        key_end = x
        x += 0.40
        line = 1
        fits = True
        for f in extras:
            x_try = key_swatch(fig, arts, x, ys[line], f, dry=True)
            if x_try > right:
                if attempt == 0:
                    fits = False
                    break
                line, x = 2, KEY_X0
            x = key_swatch(fig, arts, x, ys[line], f) + 0.26
            key_end = max(key_end, x - 0.26)
        if fits:
            break
        for a_ in arts:
            a_.remove()
        ys = KEY_LINES_3
    n_key_lines = 3 if ys is KEY_LINES_3 else 2
    wm = {}
    if synthetic:
        for L, ax in axes.items():
            wm[L] = add_watermark(ax, fig, log)
    log("drawn: (a) %d median bars, (b) %d median bars, %d percentile lines and %d ringed markers, (d) %d segment labels, (e) %d median "
        "bars and %d percentile lines, (f) %d ringed markers; key lines %d, family legend ends at %.2f cm, glyph key at %.2f cm; "
        "watermark %s" % (n_med_a, n_med_b, n_pct_b, n_ring_b, n_seg_lab, n_med_e, n_pct_e, n_ring_f, n_key_lines, legend_end, key_end,
                          wm or "none"))
    return axes, dict(n_med_a=n_med_a, n_med_b=n_med_b, n_pct_b=n_pct_b, n_ring_b=n_ring_b, n_seg_lab=n_seg_lab, n_med_e=n_med_e,
                      n_pct_e=n_pct_e, n_ring_f=n_ring_f, n_key_lines=n_key_lines, key_lines_y_cm=list(ys),
                      legend_end_cm=round(legend_end, 2), key_end_cm=round(key_end, 2), watermark=wm, d_lim=list(dlim), b_ticks=tb, e_ticks=te,
                      d_ticks=[int(t) for t in td], n_none=n_none, n_outside=n_out, letters=letters)


# ------------------------------------------------------------------------------------------------ layout checks
def _hide_watermarks(fig):
    ws = [t for t in fig.findobj(matplotlib.text.Text) if t.get_gid() == GID_WATERMARK]
    for t in ws:
        t.set_visible(False)
    return ws


def assert_no_text_overlap(fig, log, pad_px=1.0):
    """No two drawn texts overlap (the watermark excluded; it lies over every panel by design)."""
    ws = _hide_watermarks(fig)
    try:
        fig.canvas.draw()
        ren = fig.canvas.get_renderer()
        items = []
        for t in MH.live_texts(fig):
            e = t.get_window_extent(ren)
            if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
                continue
            if t.get_gid() == MH.GID_LETTER and t.get_bbox_patch() is not None:
                e = t.get_bbox_patch().get_window_extent(ren)
            items.append((t.get_text().replace("\n", " "), e))
        bad = []
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                a, b = items[i][1], items[j][1]
                if a.x0 < b.x1 + pad_px and b.x0 < a.x1 + pad_px and a.y0 < b.y1 + pad_px and b.y0 < a.y1 + pad_px:
                    bad.append((items[i][0], items[j][0]))
    finally:
        for t in ws:
            t.set_visible(True)
    log("text overlap test (watermark excluded): %d texts, %d overlapping pairs%s" % (len(items), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("overlapping texts: %s" % bad[:8])
    return dict(n_texts=len(items), n_overlaps=0, ok=True)


def texts_clear_of_panels(fig, axes, log, pad_px=1.0):
    """Every text outside the panels (letters, titles, sea names, row labels, keys, tick and axis labels) stays out of every data
    panel; texts placed inside a panel on purpose (segment counts of (d), gid GID_INSIDE; the watermark) are skipped."""
    ws = _hide_watermarks(fig)
    try:
        fig.canvas.draw()
        ren = fig.canvas.get_renderer()
        boxes = [ax.get_window_extent(ren) for ax in axes]
        bad = []
        for t in MH.live_texts(fig):
            if t.get_gid() in (GID_INSIDE, GID_WATERMARK):
                continue
            e = t.get_bbox_patch().get_window_extent(ren) if (t.get_gid() == MH.GID_LETTER and t.get_bbox_patch() is not None) else t.get_window_extent(ren)
            for b in boxes:
                if e.x0 < b.x1 - pad_px and b.x0 < e.x1 - pad_px and e.y0 < b.y1 - pad_px and b.y0 < e.y1 - pad_px:
                    bad.append(t.get_text().replace("\n", " ")[:30])
    finally:
        for t in ws:
            t.set_visible(True)
    log("texts clear of the data panels: %s" % ("ok" if not bad else bad[:6]))
    if bad:
        raise AssertionError("text inside a data panel: %s" % bad[:6])
    return dict(ok=True)


def markers_clear_of_frames(fig, axes, log):
    """Every marker lies inside its panel with at least 0.3 pt between the marker edge and the frame line."""
    fig.canvas.draw()
    out = {}
    px_pt = fig.dpi / 72.0
    for L, ax in axes.items():
        bb = ax.get_window_extent()
        worst = np.inf
        for coll in ax.collections:
            off = coll.get_offsets()
            if len(off) == 0:
                continue
            xy = ax.transData.transform(off)
            rad = 0.5 * np.sqrt(coll.get_sizes()[0]) * px_pt + 0.5 * float(np.max(coll.get_linewidths())) * px_pt
            lw_half = 0.5 * MH.SPINE_LW * px_pt
            m = np.min(np.concatenate([xy[:, 0] - bb.x0, bb.x1 - xy[:, 0], xy[:, 1] - bb.y0, bb.y1 - xy[:, 1]])) - rad - lw_half
            worst = min(worst, m / px_pt)
        out[L] = round(float(worst), 2) if np.isfinite(worst) else None
    ok = all(v is None or v >= 0.3 for v in out.values())
    log("markers clear of the frames (pt): %s -> %s" % (out, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("marker on a frame: %s" % out)
    return dict(min_clearance_pt=out, ok=ok)


def keys_inside_figure(fig, log, right_cm):
    """The two key lines end left of right_cm (inside the outer frame)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    worst = max(t.get_window_extent(ren).x1 / fig.dpi * 2.54 for t in fig.texts)
    ok = bool(worst <= right_cm)
    log("rightmost figure text ends at %.2f cm (limit %.2f cm): %s" % (worst, right_cm, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("figure text beyond %.2f cm" % right_cm)
    return dict(rightmost_cm=round(worst, 2), ok=ok)


# ------------------------------------------------------------------------------------------------ input guard, notes
@contextlib.contextmanager
def p3_inputs_allowed(allowed_paths):
    """Replace p2_figstyle_ijc.assert_allowed_inputs for the duration of the block (this process only; the module file is not
    edited): refuse p2_p2_*, p2_p3_*, realrun_* and p2_dependence_* as before, and admit a name with a gate G2 word (copula, jrp ...)
    only when it is one of allowed_paths (the two P3 tables read by this run and its own values table)."""
    orig = FI.assert_allowed_inputs
    allowed = {os.path.normcase(os.path.abspath(str(p))) for p in allowed_paths}

    def guard(paths):
        out = []
        for p in ([paths] if isinstance(paths, str) else list(paths)):
            b = os.path.basename(str(p)).lower()
            if b.startswith(FI.FORBIDDEN_PREFIXES) or b.startswith("p2_dependence_"):
                raise ValueError("input not allowed (P2 or P3 replicate cache, running computation's log or P2 table): %s" % p)
            if any(w in b for w in FI.FORBIDDEN_WORDS) and os.path.normcase(os.path.abspath(str(p))) not in allowed:
                raise ValueError("input not allowed in this figure (not one of its P3 tables): %s" % p)
            out.append(str(p))
        return out
    FI.assert_allowed_inputs = guard
    try:
        yield guard
    finally:
        FI.assert_allowed_inputs = orig


TALLY_MARK = "IJCTALLYPLACEHOLDER"
STYLE_WIDTHS_OLD = "(template widths 8.3 and 12 and 17 cm)"
STYLE_WIDTHS_NEW = "(IJC widths 8.3 and 17 cm, provisional, spec r9 retarget section, consequence 2; the style layer also accepts 12 cm)"


def write_notes_checked(rec, drawn, log, report, run_checker=True, **kw):
    """The house notes file (p2_figstyle_ijc.write_notes) rendered to a scratch copy outside the workspace, fixed (PNG size with
    thousands separators, style line with the spec widths), checked as a draft with the IJC checker (code/88 through FI.check_files),
    written once with the tally, and checked again on the delivered files (same counts asserted), as script 91 does."""
    final = rec["notes"]
    if os.path.exists(final):
        raise FileExistsError("never overwrite: %s" % final)
    stamp = time.strftime("%Y%m%d%H%M%S")
    tmp_dir = C.TOOL_CACHE_ROOT + "/ijc_fig08_notes_render/" + stamp
    os.makedirs(tmp_dir + "/render", exist_ok=False)
    os.makedirs(tmp_dir + "/draft", exist_ok=False)
    base = os.path.basename(final)
    tmp = "%s/render/%s" % (tmp_dir, base)
    FI.write_notes(dict(rec, notes=tmp), drawn, **kw)
    with open(tmp, encoding="utf-8") as f:
        txt = f.read()
    old = "%d x %d px" % (rec["png_px"][0], rec["png_px"][1])
    new = "%s x %s px" % (FI.fmt_thousands(rec["png_px"][0]), FI.fmt_thousands(rec["png_px"][1]))
    assert txt.count(old) == 1, (old, txt.count(old))
    txt = txt.replace(old, new)
    assert txt.count(STYLE_WIDTHS_OLD) == 1, "style line of the house writer changed"
    txt = txt.replace(STYLE_WIDTHS_OLD, STYLE_WIDTHS_NEW)
    assert "12.0 intermediate" not in txt and "intermediate width allowed" not in txt, "12.0 cm clause left in the notes"
    assert txt.count(TALLY_MARK) == 1, "tally placeholder missing"
    s0 = None
    if run_checker:
        draft = "%s/draft/%s" % (tmp_dir, base)
        with open(draft, "x", encoding="utf-8") as f:
            f.write(txt)
        _, _, s0 = FI.check_files([rec["png"], rec["pdf"], draft], write=False)
        tally = "%d fail, %d warn, %d pass, %d info" % (s0["fail"], s0["warn"], s0["pass"], s0["info"])
        log("IJC file checks of PNG, PDF and the draft notes %s: %s%s" % (draft, tally, ("; warn: %s" % s0["warn_rows"][:4]) if s0["warn_rows"] else ""))
    else:
        tally = "not run (--no-checker)"
    txt = txt.replace(TALLY_MARK, tally)
    FI.assert_text_rules([txt], "notes (final)", allow_turkey=True)
    with open(final, "x", encoding="utf-8") as f:
        f.write(txt)
    log("notes written once to %s" % final)
    if not run_checker:
        return final, None, None
    _, path, s1 = FI.check_files([rec["png"], rec["pdf"], final], out=report, write=True, log=log)
    got = tuple(s1[k_] for k_ in ("fail", "warn", "pass", "info"))
    want = tuple(s0[k_] for k_ in ("fail", "warn", "pass", "info"))
    assert got == want, "IJC checker tally of the delivered files %s differs from the tally in the notes %s" % (got, want)
    log("IJC file checks of the delivered PNG, PDF and notes: %s (same as the notes); report %s" % (tally, path))
    if s1["fail"]:
        raise AssertionError("IJC file checks failed on the delivered files: %s" % s1["fail_rows"][:6])
    return final, s1, str(path).replace("\\", "/")


DEFINITIONS = {
    "threshold_probability_p": "p of the marginal GPD threshold selected by cross-validation over the 20 candidates p = 0.900 to 0.995 "
                               "(Northrop et al. 2017; spec 4.1, G1-5); columns uQ_p (Q) and uH_p (TWLd) of p2_jrp_v1.csv",
    "gpd_shape_xi": "GPD shape xi of the maximum-likelihood fit (probability-weighted moments as fallback) on the declustered cluster "
                    "peaks above the selected threshold (spec 4.4); columns xi_Q and xi_H",
    "score_test_p_selected": "p of the Northrop and Coleman (2014) score test at the selected candidate (check beside the CV choice, "
                             "never the selector; code audit fix A12); columns score_test_p_selected_Q and _H",
    "gev_flag": "1 when the converted 10-year or 50-year GEV level of the water-year maxima (Langbein 1949) leaves the GPD "
                "profile-likelihood interval (spec 4.4); columns gev_flag_Q and gev_flag_H; drawn as a black ring around the marker in "
                "(b); 0 also where the check could not be compared (driver 80 writes int(bool(flagged)), and MC.gev_check sets "
                "flagged False when the GEV level or the profile interval is not finite), so 0 does not mean confirmed",
    "family_count": "number of mouths by the copula family selected by AIC (spec 4.5) in the conditional sample S_Q or S_H of the pair "
                    "(Q, TWLd); column selected of p2_jrp_copula_v1.csv (equal to family of p2_jrp_v1.csv, asserted); 'none' = not fitted "
                    "(the mouth has marginal fits but no copula: n < 30 or no fit); 'outside' = outside the copula work (no marginal fit "
                    "either: the mouth was not a Benjamini-Hochberg significant mouth or a headline river under G2 REFRAME); families "
                    "are grouped in the key by the upper tail dependence of the family itself (Gumbel, survival Clayton and Student t "
                    "have it), not by the sample tail class of spec 4.5 (column tail_class)",
    "copula_tau_fitted": "Kendall tau of the fitted copula: the closed-form tau of the selected family at theta (theta2 for Student t "
                         "unused by tau): independence 0, Gumbel 1 - 1/theta, survival Clayton theta/(theta + 2), Frank with the Debye "
                         "function, Gaussian and Student t (2/pi) arcsin(rho) (p2lib.marginals_copulas tau methods, copied); lo and hi "
                         "(not drawn) are the same function at theta_lo and theta_hi of p2_jrp_v1.csv",
    "cvm_p_multiplier": "p of the multiplier Cramér-von Mises S_n test of the selected family (Kojadinovic et al. 2011; spec 4.5), "
                        "column cvm_p_mult; the marker keeps the family colour and gets a black ring where cvm_bh_reject = 1 "
                        "(Benjamini-Hochberg filter at 0.05 across the mouths of the pair and sample); a raw p at or below 0.05 is not "
                        "a rejection, so no 0.05 line is drawn",
    "tau_sample": "sample Kendall tau of the conditional sample (spec 4.2 item 3), column tau of p2_jrp_copula_v1.csv; not drawn",
    "median_p10_p90": "median (numpy median) over the mouths of a row, drawn as a bar behind the markers where the row has at least "
                      "%d mouths; 10th and 90th percentiles by nearest rank (numpy percentile, method 'nearest': data values of the row, "
                      "no interpolation), drawn as a line behind the markers where the row has at least %d mouths; these are spreads "
                      "across mouths, not confidence intervals" % (MIN_N_SUMMARY, MIN_N_PCT),
    "marker": "o or s (circle Q or S_Q, square TWLd or S_H) and filled (the sea or family colour) or ring (the same marker with a "
              "black ring: gev_flag 1 in (b), cvm_bh_reject 1 in (f))",
    "x_plot": "x position drawn (equal to value except p at or below %g, drawn at the floor tick %g, labelled with the at-or-below "
              "sign, on the log axes of (c) and (f))" % (P_FLOOR, P_FLOOR),
    "y_plot": "y position drawn in row units (1 unit = %.4f cm): the row centre plus the beeswarm offset" % UNIT_CM,
}


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study, IJC figure 8: marginals and copulas (P3)")
    ap.add_argument("--root", default=REAL_ROOT_DEFAULT, help="real mode: folder of the P3 tables of driver 80 (default tables/)")
    ap.add_argument("--synthetic", action="store_true", help="layout preview on the P3 bench tables (BENCH_P3); writes only to "
                                                             "figures/IJC/_synthetic_previews")
    ap.add_argument("--synthetic-root", default=BENCH_P3, help="synthetic mode: the synthetic P3 folder (default BENCH_P3)")
    ap.add_argument("--scratch", action="store_true", help="synthetic development run: every output goes to <scratch>/ijc_fig08_dev")
    ap.add_argument("--no-checker", action="store_true")
    args = ap.parse_args(argv)
    mode = "synthetic" if args.synthetic else "real"
    if args.scratch and mode != "synthetic":
        print("refused: --scratch is for synthetic development runs only", flush=True)
        return 2
    root = args.synthetic_root if mode == "synthetic" else args.root
    # ---------------------------------------------------------------- inputs first: nothing is written before they pass
    try:
        inp = resolve_inputs(mode, root)
        jrp, cop = load_tables(inp)
    except Refused as e:
        print("[%s] %s refused (exit 2, nothing written): %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), SCRIPT, e), flush=True)
        return 2
    synthetic = mode == "synthetic"
    name = NAME_SYN if synthetic else NAME
    if args.scratch:
        out_dir = C.TOOL_CACHE_ROOT + "/ijc_fig08_dev"
        figures_dir = tables_dir = out_dir
        log_path = out_dir + "/%s_SYNTHETIC.log" % LOG_STEM
    elif synthetic:
        figures_dir = tables_dir = SYN_DIR
        log_path = SYN_DIR + "/%s_SYNTHETIC.log" % LOG_STEM
    else:
        figures_dir, tables_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        log_path = C.LOGS + "/%s.log" % LOG_STEM
    for d in {figures_dir, tables_dir, os.path.dirname(log_path)}:
        os.makedirs(d, exist_ok=True)
    log = C.logger(log_path)
    T0 = time.time()
    log("=== %s %s, %s mode (%s)" % (SCRIPT, VERSION_NOTE, mode, " ".join(sys.argv[1:])))
    log("inputs: %s (meta %s); %s (meta %s); gate.real %s; g2_decision %s; created %s; run configuration %s; revisions skipped (not "
        "an S00 run): %s" % (
        inp["jrp"]["csv"], os.path.basename(inp["jrp"]["meta"]), inp["copula"]["csv"], os.path.basename(inp["copula"]["meta"]),
        (inp["jrp"]["meta_obj"].get("gate") or {}).get("real"), inp["jrp"]["meta_obj"].get("g2_decision"), inp["jrp"]["meta_obj"].get("created"),
        (inp["jrp"]["meta_obj"].get("arguments") or {}).get("config"), "; ".join(inp["jrp"]["skipped"] + inp["copula"]["skipped"]) or "none"))
    # colour-vision check of the categorical colours before drawing
    cat = {FI.sea_display(s): FI.sea_colour(s) for s in SEAS}
    cat.update({FAMILY_LABEL[f]: FAMILY_COLOUR[f] for f in FAMILIES})
    cvd = p2_cvd.categorical_report(cat)
    log("categorical colours %d, CIEDE2000 minimum under simulated deficiency %.2f (pass at %.1f): %s" % (
        len(cat), cvd["worst"], p2_cvd.CATEGORICAL_PASS, "; ".join("%s %.1f (%s vs %s)" % (k_, cvd[k_]["min_de"], *cvd[k_]["pair"]) for k_ in p2_cvd.KINDS)))
    assert cvd["worst"] >= p2_cvd.CATEGORICAL_PASS, "categorical colours fail the CVD rule"

    k = FI.next_version(name, figures_dir=figures_dir)
    log("figure version v%d (first free) of %s in %s" % (k, name, figures_dir))
    df, facts = build_values(jrp, cop, inp, mode, log)
    K, M = facts.pop("K"), facts.pop("M")
    log("values: %s rows; configuration %s, pair %s (level_var %s), %d mouths with a marginal fit of %d rows (%s), headline rivers %d; "
        "swarm overlaps %s" % (
        FI.fmt_thousands(len(df)), facts["config_id"], facts["primary_pair"], facts["level_var"], facts["n_mouths"], facts["n_mouth_rows"],
        ", ".join("%s %d" % (FI.sea_display(s), n) for s, n in facts["mouths_by_sea"].items()), len(facts["headline_rivers"]),
        facts["swarm_overlaps"] or "none"))
    gate_text = ("SYNTHETIC TEST DATA: P3 bench tables of driver 80 on synthetic series (layout preview only); no real P2 or P3 result"
                 if synthetic else "P3 tables of the real run of driver 80 after the author's gate G2 decision (%s)" % inp["jrp"]["meta_obj"].get("g2_decision"))
    scope = ("marginal GPD thresholds, shapes, score-test and GEV checks of Q and TWLd, and the copulas of the samples S_Q and S_H of the "
             "primary pair (Q, TWLd) (family counts, Kendall tau of the fitted copula, multiplier Cramér-von Mises p and its "
             "Benjamini-Hochberg filter) of configuration %s; the pair (Q, S) and the not-drawn companions in panels not_drawn*" % facts["config_id"])
    inputs = {"p2_jrp_v1": inp["jrp"]["csv"], "p2_jrp_v1_meta": inp["jrp"]["meta"], "p2_jrp_copula_v1": inp["copula"]["csv"],
              "p2_jrp_copula_v1_meta": inp["copula"]["meta"]}
    extra_meta = dict(gate=gate_text, mode=mode, data_status=("SYNTHETIC TEST DATA: LAYOUT PREVIEW" if synthetic else "real"),
                      spec="%s: retarget and page-budget sections, 4.1, 4.4, 4.5, 4.8, 6" % SPEC, version_note=VERSION_NOTE,
                      p3_meta=dict(script=inp["jrp"]["meta_obj"].get("script"), version=inp["jrp"]["meta_obj"].get("version"),
                                   created=inp["jrp"]["meta_obj"].get("created"), g2_decision=inp["jrp"]["meta_obj"].get("g2_decision"),
                                   gate_real=(inp["jrp"]["meta_obj"].get("gate") or {}).get("real"),
                                   gev_flag_rate=inp["jrp"]["meta_obj"].get("gev_flag_rate"),
                                   headline_rivers=inp["jrp"]["meta_obj"].get("headline_rivers")),
                      facts={k_: v_ for k_, v_ in facts.items() if k_ not in ("family_counts",)}, family_counts=facts["family_counts"],
                      display_rules=dict(min_n_summary=MIN_N_SUMMARY, min_n_percentile=MIN_N_PCT, percentile_method=PCT_METHOD,
                                         p_floor=P_FLOOR, p_axis=list(P_AXIS), p_tick_labels=list(P_LABELS), a_axis=list(A_AXIS),
                                         row_unit_cm=round(UNIT_CM, 4), swarm_band_half_share_of_row=BAND_FRAC, median_half_share_of_row=MEDIAN_FRAC,
                                         row_min_units=ROW_MIN_U, bar_units=BAR_U,
                                         marker_pt=dict(circle=MS_CIRCLE, square=MS_SQUARE, ring_circle=MS_RING_CIRCLE, ring_square=MS_RING_SQUARE,
                                                        ring_line=RING_LW),
                                         family_colours=dict(FAMILY_COLOUR), primary_config=PRIMARY_CONFIG))
    allowed = [inp["jrp"]["csv"], inp["jrp"]["meta"], inp["copula"]["csv"], inp["copula"]["meta"]]
    stem_vals = "%s/p2_%s_values_v%d" % (tables_dir, name, k)
    allowed += [stem_vals + ".csv"] + ["%s_r%d.csv" % (stem_vals, n_) for n_ in range(2, 10)]
    with p3_inputs_allowed(allowed):
        vals_rec = FI.write_values(df, name, k, SCRIPT, scope, DEFINITIONS, inputs, tables_dir=tables_dir, extra=extra_meta,
                                  float_format="%.8g")
    log("values table %s (%s rows)" % (vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"])))
    vals = pd.read_csv(vals_rec["csv"], dtype={"panel": str, "quantity": str, "pair": str, "variable": str, "sample": str, "sea_r2": str,
                                                "family": str, "marker": str, "drawn": str}, keep_default_na=True)
    for c_ in ("variable", "sample", "family", "marker", "sea_r2", "drawn"):
        vals[c_] = vals[c_].fillna("")
    assert len(vals) == len(df)

    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT_CM)
    axes, dinfo = draw(fig, vals, facts, synthetic, log)
    letters = dinfo.pop("letters")
    FI.outer_frame(fig)
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = assert_no_text_overlap(fig, log)
    clear = texts_clear_of_panels(fig, list(axes.values()), log)
    mclear = markers_clear_of_frames(fig, axes, log)
    kin = keys_inside_figure(fig, log, 17.0 - 0.25)
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, expect_width_cm="full", metadata=dict(Author="Anonymous"))
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)
    for key in ("png", "pdf", "notes"):
        rec[key] = str(rec[key]).replace("\\", "/")

    # ---------------------------------------------------------------- notes (facts only)
    fc = facts["family_counts"]
    mb = facts["mouths_by_sea"]

    def med_line(panel, q, keycol, keyval):
        parts = []
        for s in SEAS:
            r = vals[(vals.panel == panel) & (vals.quantity == q) & (vals[keycol] == keyval) & (vals.sea_r2 == s)]
            if len(r):
                parts.append("%s %s (n %s)" % (FI.sea_display(s), "%.3f" % float(r.value.iloc[0]) if np.isfinite(r.value.iloc[0]) else "none",
                                               int(r.n.iloc[0]) if pd.notna(r.n.iloc[0]) else 0))
        return "; ".join(parts)

    drawn = []
    if synthetic:
        drawn.append("SYNTHETIC TEST DATA: LAYOUT PREVIEW. Every panel carries the diagonal watermark '%s' (Arial, grey #8C8C8C at "
                     "alpha 0.38, sized to stay inside the panel: %s). The numbers come from the P3 bench of driver 80 on synthetic "
                     "series (%s); they are not results of this study and must not be quoted" % (
                         WATERMARK_ONE_LINE, "; ".join("(%s) %.1f pt at %.1f degrees" % (L, w["fontsize"], w["angle_deg"]) for L, w in dinfo["watermark"].items()),
                         inp["root"]))
    drawn.append("layout: 17.0 x %.1f cm, two rows of three panels (%.2f x %.2f cm; row 1 from y %.2f cm, row 2 from y %.2f cm; columns from x "
                 "%s cm); letters (a) to (f) boxed above the panels with titles 'Threshold choice', 'GPD fit', 'Score test', 'Copula family "
                 "(Q, TWLd)', 'Copula dependence', 'Copula goodness of fit'" % (HEIGHT_CM, PW, PH, Y1, Y2, ", ".join("%.2f" % x for x in XS)))
    drawn.append("rows: one band per sea (Black Sea at the top, then Sea of Marmara, Aegean Sea, Mediterranean Sea; sea names and a sea "
                 "colour strip left of (a) and (d)); in each band an upper row Q (row 1) or S_Q (row 2) and a lower row TWLd (row 1) or "
                 "S_H (row 2), labelled left of (a) and (d) (S at %.1f pt with the subscript as a lowered %.1f pt Arial run; H in S_H is "
                 "the level variable TWLd of the pair (Q, TWLd), spec 4.1 and 4.5); markers placed by a one-dimensional beeswarm with "
                 "their marker edges inside +-%.2f of the row height around the row centre (each marker with its own diameter, a ringed "
                 "marker with its ring; y_plot of the values table); row heights proportional to the square root of the number of mouths "
                 "of the sea with a marginal fit (floor %.2f units, 1 unit = %.4f cm): %s" % (
                     S_BASE_PT, FI.FS_MIN, BAND_FRAC, ROW_MIN_U, UNIT_CM,
                     ", ".join("%s %.3f" % (FI.sea_display(s_), facts["layout"][s_]["r"]) for s_ in SEAS)))
    drawn.append("data: configuration %s (member %s, window %s, mouth set %s), primary pair %s (level_var %s), %d mouths with a marginal "
                 "fit (%s) of %d mouth rows (%d without a marginal fit, outside the copula work); headline rivers %d (%s); P3 tables "
                 "written by %s version %s on %s, gate.real %s, g2_decision %s; table revisions skipped because their run was not %s: %s" % (
                     facts["config_id"], M.member.iloc[0], M.window.iloc[0], M.mouth_set.iloc[0], facts["primary_pair"], facts["level_var"],
                     facts["n_mouths"], ", ".join("%s %d" % (FI.sea_display(s), n) for s, n in mb.items()), facts["n_mouth_rows"],
                     facts["mouths_without_marginal_fit"], len(facts["headline_rivers"]),
                     ", ".join("%s (%s)" % (h["river"], h["sea"]) for h in facts["headline_rivers"]), inp["jrp"]["meta_obj"].get("script"),
                     inp["jrp"]["meta_obj"].get("version"), inp["jrp"]["meta_obj"].get("created"),
                     (inp["jrp"]["meta_obj"].get("gate") or {}).get("real"), inp["jrp"]["meta_obj"].get("g2_decision"), PRIMARY_CONFIG,
                     "; ".join(inp["jrp"]["skipped"] + inp["copula"]["skipped"]) or "none"))
    drawn.append("(a) selected threshold probability p (columns uQ_p, uH_p) of every mouth, filled circle Q and filled square TWLd in the sea "
                 "colour (black edge %.2f pt; circle %.1f pt, square %.1f pt); x axis %.4f to %.4f, tick labels %s, minor ticks at the 20 CV "
                 "candidates 0.900 to 0.995 (the grid ends are the minor ticks at the two ends; no guide line), light grey guides at the "
                 "ticks 0.925 to 0.975; black median bar (1.1 pt, behind the markers, %.2f of the row height each side) where a row has at "
                 "least %d mouths (%d bars). Medians Q: %s. Medians TWLd: %s" % (
                     MEW, MS_CIRCLE, MS_SQUARE, A_AXIS[0], A_AXIS[1], ", ".join(A_LABELS), MEDIAN_FRAC, MIN_N_SUMMARY, dinfo["n_med_a"],
                     med_line("a", "threshold_probability_p_median", "variable", "Q"), med_line("a", "threshold_probability_p_median", "variable", "TWLd")))
    drawn.append("(b) GPD shape xi (xi_Q, xi_H), same markers; black ring (%.1f pt circle, %.1f pt square, %.1f pt line) around the marker "
                 "where gev_flag = 1 (%d ringed; gev_flag 0 includes mouths where the check could not be compared, see the definitions); "
                 "x axis %.3f to %.3f, ticks %s (minus sign U+2212), dotted line at 0; median bar (3 or more mouths, %d rows) and black "
                 "nearest-rank 10th to 90th percentile line (0.6 pt, behind the markers; %d or more mouths, %d rows). Medians Q: %s. "
                 "Medians TWLd: %s" % (
                     MS_RING_CIRCLE, MS_RING_SQUARE, RING_LW, dinfo["n_ring_b"], facts["lims"]["b"][0], facts["lims"]["b"][1],
                     ", ".join(minus_labels(dinfo["b_ticks"])), dinfo["n_med_b"], MIN_N_PCT, dinfo["n_pct_b"],
                     med_line("b", "gpd_shape_xi_median", "variable", "Q"), med_line("b", "gpd_shape_xi_median", "variable", "TWLd")))
    n_c_floor = int(((vals.panel == "c") & vals.note.astype(str).str.startswith("at or below")).sum())
    n_c_rej = {v: int(((vals.panel == "c") & (vals.quantity == "score_test_p_selected") & (vals.variable == v) & (vals.value <= 0.05)).sum()) for v in ("Q", "TWLd")}
    n_c_nan = {v: int(((vals.panel == "c") & (vals.quantity == "score_test_p_selected") & (vals.variable == v) & vals.value.isna()).sum()) for v in ("Q", "TWLd")}
    drawn.append("(c) score-test p at the selected candidate (score_test_p_selected_Q and _H), log axis %g to %g, tick labels %s (the first "
                 "tick is the floor: values at or below %g are drawn on it), dashed line at 0.05; p at or below 0.05: Q %d, TWLd %d mouths; "
                 "not computable or no marginal fit (not drawn): Q %d, TWLd %d; at or below the floor: %d" % (
                     P_AXIS[0], P_AXIS[1], ", ".join(P_LABELS), P_FLOOR, n_c_rej["Q"], n_c_rej["TWLd"], n_c_nan["Q"], n_c_nan["TWLd"], n_c_floor))
    fam_all = FAMILIES + ("none", "outside")
    drawn.append("(d) stacked horizontal bars (height %.2f row units, black edge 0.35 pt) of the number of mouths by selected family, order "
                 "independence, Frank, Gaussian, Gumbel, survival Clayton, Student t, then not fitted (white, grey hatching; %d samples) "
                 "and outside the copula work (white, dotted grey edge; %d samples); x axis 0 to %g mouths, ticks %s; count written inside "
                 "a segment (7 pt, white on dark colours; none over the hatching) where it fits (%d labels). Counts (%s): %s" % (
                     BAR_U, dinfo["n_none"], dinfo["n_outside"], round(dinfo["d_lim"][1], 2), ", ".join(str(t) for t in dinfo["d_ticks"]),
                     dinfo["n_seg_lab"], ", ".join(FAMILY_LABEL[f] for f in fam_all),
                     "; ".join("%s %s" % (key_, " ".join(str(v_[f]) for f in fam_all)) for key_, v_ in fc.items())))
    drawn.append("(e) Kendall tau of the fitted copula (derived from theta, see the definitions; independence counts as 0 in the medians "
                 "and percentiles), face in the family colour, circle S_Q, square S_H; x axis %.3f to %.3f, ticks %s (minus sign U+2212), "
                 "dotted line at 0; median bar (%d rows) and percentile line (%d rows) as in (b). Medians S_Q: %s. Medians S_H: %s. "
                 "Largest difference between the copula column tau and the jrp column tau_sample: %s" % (
                     facts["lims"]["e"][0], facts["lims"]["e"][1], ", ".join(minus_labels(dinfo["e_ticks"])), dinfo["n_med_e"], dinfo["n_pct_e"],
                     med_line("e", "copula_tau_fitted_median", "sample", "S_Q"), med_line("e", "copula_tau_fitted_median", "sample", "S_H"),
                     "%.2e" % facts["max_abs_tau_copula_minus_tau_sample_jrp"] if facts["max_abs_tau_copula_minus_tau_sample_jrp"] is not None else "none"))
    n_f_floor = int(((vals.panel == "f") & vals.note.astype(str).str.startswith("at or below")).sum())
    n_f_raw = int(vals[(vals.panel == "f") & (vals.quantity == "cvm_p_mult_le_0p05_not_rejected_count")].value.sum())
    drawn.append("(f) multiplier Cramér-von Mises p (cvm_p_mult), family colour, circle S_Q, square S_H, log axis %g to %g, tick labels %s, "
                 "light grey guides at the ticks and no 0.05 line (the goodness-of-fit filter is Benjamini-Hochberg across the mouths of "
                 "a pair and sample, not a raw 0.05 cut); black ring where cvm_bh_reject = 1 (%d ringed, family colour kept); raw p at "
                 "or below 0.05 but not rejected (filled): %d; at or below the floor: %d" % (
                     P_AXIS[0], P_AXIS[1], ", ".join(P_LABELS), dinfo["n_ring_f"], n_f_raw, n_f_floor))
    drawn.append("keys below the panels, left-aligned at %.2f cm, %d lines (centres %s cm): 'No upper tail dependence:' Independence "
                 "(%s), Frank (%s), Gaussian (%s), 'Upper tail dependence:' Gumbel (%s), Survival Clayton (%s), Student t (%s) (grouped by "
                 "the upper tail dependence of the family, not by the sample tail class of spec 4.5); the median bar glyph 'Median (%d or "
                 "more mouths)', %s, a ringed circle and square 'Ring: GEV check flag (b), Benjamini-Hochberg rejection (f)'%s" % (
                     KEY_X0, dinfo["n_key_lines"], ", ".join("%.2f" % y_ for y_ in dinfo["key_lines_y_cm"]),
                     *[FAMILY_COLOUR[f] for f in FAMILIES], MIN_N_SUMMARY,
                     ("the percentile line glyph '10th to 90th percentile (%d or more)'" % MIN_N_PCT) if (dinfo["n_pct_b"] + dinfo["n_pct_e"])
                     else "no percentile line glyph (no row has %d or more mouths, so no percentile line is drawn)" % MIN_N_PCT,
                     "".join(", '%s'" % FAMILY_LABEL[f] for f, n_ in (("none", dinfo["n_none"]), ("outside", dinfo["n_outside"])) if n_)))
    drawn.append("not drawn, in the values table: threshold values u, GPD scale sigma, cluster rates lambda (floor of one cluster per water "
                 "year violated: Q %d, TWLd %d mouths), score-test lowest candidate not rejected and its agreement with the CV choice, the "
                 "sample tau and its N1 p, theta, theta2, the bootstrap interval of the fitted-copula tau, the family bootstrap share, delta "
                 "AIC, S_n, the parametric Cramér-von Mises p (headline rivers), structural-range, admissible and tail-dependent counts, and "
                 "the second pair %s" % (facts["floor_violations"]["Q"], facts["floor_violations"]["TWLd"],
                                         ", ".join(p for p in facts["pairs"] if p != facts["primary_pair"]) or "none"))
    drawn.append("values table of every drawn number: %s (%s rows, SHA-256 %s) with meta %s" % (
        vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"]), vals_rec["sha256"][:16], vals_rec["meta"]))
    counts = dict(mouths=facts["n_mouths"], mouth_rows=facts["n_mouth_rows"], headline_rivers=len(facts["headline_rivers"]), panels=6,
                  values_rows=vals_rec["n_rows"], ringed_markers_b_gev_flag=dinfo["n_ring_b"], ringed_markers_f_bh_reject=dinfo["n_ring_f"],
                  segment_labels_d=dinfo["n_seg_lab"], not_fitted_samples=dinfo["n_none"], outside_copula_work_samples=dinfo["n_outside"])
    for s in SEAS:
        counts["mouths_%s" % s.replace(" ", "_").lower()] = mb[s]
    counts = {k_: FI.fmt_thousands(v_) for k_, v_ in counts.items()}
    colours = dict(cat)
    report_dir = figures_dir if (synthetic or args.scratch) else C.REVIEW
    report = C.fresh(os.path.join(report_dir, "p2_ijc_fig_checks_%s_v%d.csv" % (name, rec["version"]))).replace("\\", "/")
    at_save = rec["ijc_checks"]
    extra = dict(data_status=("SYNTHETIC TEST DATA: LAYOUT PREVIEW (P3 bench of driver 80 on synthetic series; not a result)" if synthetic
                              else "real P3 tables of driver 80"),
                 widths_ijc_cm="8.3 single column and 17.0 full width, provisional (spec r9, retarget section, consequence 2); spec r9 "
                               "names no intermediate width (the style layer and the checker also accept 12.0 cm; not used here)",
                 widths_status="provisional pending the author: 8.3 cm single column and 17.0 cm full width "
                               "(design_spec_paper2_2026-09-11_r9.md, section Layout revision, "
                               "consequence 2)",
                 ijc_file_checks="PNG, PDF and this notes file: %s (code/88_p2_ijc_fig_checks.py through FI.check_files; report %s; run by "
                                 "the script on a draft of this file that differs only in this count, then repeated on the delivered "
                                 "files with the same counts); PNG and PDF only, at export: %d fail, %d warn, %d pass, %d info" % (
                                     TALLY_MARK, report, at_save["fail"], at_save["warn"], at_save["pass"], at_save["info"]),
                 version_note=VERSION_NOTE,
                 frame_clearance=json.dumps(frame), text_overlaps=json.dumps(overlap), texts_clear_of_panels=json.dumps(clear),
                 markers_clear_of_frames=json.dumps(mclear), keys_inside=json.dumps(kin),
                 swarm_overlaps=json.dumps(facts["swarm_overlaps"]) if facts["swarm_overlaps"] else "none (every marker has a free place)",
                 colour_note="seas: the house Tol muted sea colours; families (v2): greys in lightness steps for the families "
                             "without upper tail dependence (independence #DDDDDD, Frank #999999, Gaussian #555555) and three warm hues "
                             "for the families with it (Gumbel orange #E08214, survival Clayton dark red #730606, Student t purple "
                             "#984EA3), none of them a member colour (MERRA-2 teal, ERA5 olive, GloFAS v4 wine) or the surge rose of "
                             "Figures 3 and 13; CIEDE2000 minimum %.1f under every simulated deficiency over the 10 categorical colours" % cvd["worst"],
                 input_guard="p2_figstyle_ijc.assert_allowed_inputs replaced during write_values and write_notes by the guard of this "
                             "script (P3 tables of this run admitted; p2_p2_*, p2_p3_*, realrun_* and p2_dependence_* refused)",
                 schema="columns read (asserted): JRP_COLS and COP_COLS of the script, from jrp_rows and copula_rows of "
                        "code/80_p2_run_jrp.py v6; table meta created %s" % inp["jrp"]["meta_obj"].get("created"),
                 terms_for_the_caption="p (threshold probability of the marginal GPD threshold, CV over 0.900 to 0.995); xi (GPD "
                                       "shape); score test (Northrop and Coleman 2014); GEV check flag (Langbein 1949 conversion, 10-year "
                                       "and 50-year levels; ring); S_Q and S_H (conditional samples on the peaks of Q and of TWLd, spec "
                                       "4.1; H is TWLd here, not the surge S); pair (Q, TWLd); families grouped by upper tail dependence; "
                                       "Kendall tau of the fitted copula (closed form at theta, 0 for independence); multiplier "
                                       "Cramér-von Mises test (Kojadinovic et al. 2011) with the Benjamini-Hochberg filter at 0.05 "
                                       "(ring); p floor 0.0005; medians (rows of 3 or more mouths) and nearest-rank 10th to 90th "
                                       "percentiles (rows of 10 or more) across mouths, not confidence intervals; not fitted and outside "
                                       "the copula work (G2 REFRAME) when present",
                 runtime_s=round(time.time() - T0, 1))
    with p3_inputs_allowed(allowed):
        notes, s_files, rep_path = write_notes_checked(
            rec, drawn, log, report, run_checker=not args.no_checker,
            data_files=[inp["jrp"]["csv"], inp["copula"]["csv"]], counts=counts, colours=colours, colormaps=[], layout_checks=None,
            script=SCRIPT, extra=extra, values=vals_rec)
    log("notes %s; PNG %s (%s x %s px), PDF %s (%s bytes), text %.1f to %.1f pt; checker report %s; %.1f s" % (
        notes, rec["png"], FI.fmt_thousands(rec["png_px"][0]), FI.fmt_thousands(rec["png_px"][1]), rec["pdf"], FI.fmt_thousands(rec["pdf_bytes"]),
        rec["fs_min_drawn"], rec["fs_max_drawn"], rep_path, time.time() - T0))
    log("=== done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
