"""102_p2_ijc_figS03_robustness_matrix.py  Supplementary Figure S3 of this study (compound flood drivers at the river mouths of Türkiye)
for the paper: robustness matrix of the one-factor-at-a-time sensitivity grid of
spec 4.8 against the primary configuration S00. Script version v4 (26 September 2026).

Purpose
  One matrix at the full IJC width of 17.0 cm (provisional width, spec r9 retarget section, consequence 2), height at most 22 cm.
  Rows: the sensitivity configurations S01 to S42 of the code grid (p2lib.runner.sensitivity_grid), grouped by factor in the order
  of the grid (member and window, resampling unit, station, water level, threshold, lag window, declustering, joint count, seasonal
  adjustment, screen, null (S27, S28 and S42), copula, amplification pair, mouths, sea labels and Marmara). The code factors 'sea
  labels' (S40) and 'Marmara' (S41) are drawn as one group, 'Sea labels and Marmara', as in the one row of spec 4.8 and the 15
  factors of Supplementary Figure S1 (the values table keeps the code factor). Columns: the sea summaries of the materiality rule of
  spec 4.8 as the code writes them into p2_sensitivity_v1.csv, each for the scopes Black Sea, Sea of Marmara, Aegean Sea,
  Mediterranean Sea and All seas (house names and colours, the order and the aggregate name of Tables 2 and 3; table labels Black
  Sea, Marmara, Aegean, Mediterranean, national): pooled E (N1), pooled E_storm (N3), pooled adjusted tau, BH-significant share (N1), BH-significant share (N3), and,
  once the P3 run has completed the table (driver 80, meta sensitivity_rows_complete true), the joint return period column group
  median A_null. With a P2 table only (driver 79) the five P2 groups are drawn and the layout computes the column width for six
  groups as soon as median_A_null rows are present (tested with --synthetic --with-p3).
  Cell colour: the change against S00 as a multiple of the materiality threshold of spec 4.8 (code: p2lib.inference.materiality,
  MATERIALITY ratio 0.20, tau 0.05, share 0.10): x = diff / (0.20 |primary|) for pooled E, pooled E_storm and median A_null, where
  diff is the linear difference sensitivity minus primary (column diff; the rule compares |diff| with 20 % of the primary ratio);
  x = diff / 0.05 for pooled adjusted tau; x = diff / 0.10 for the BH-significant shares. Seven classes of the Scientific colour map
  vik (Crameri 2018): x below -2, -2 to -1, -1 to -0.5, -0.5 to 0.5, 0.5 to 1, 1 to 2, above 2 (upper bounds inclusive in |x|), so
  that the colour alone shows whether the threshold part of the rule is met (|x| > 1).
  Markers: a black dot with a white rim where the verdict of the table is material (column material, the rule of spec 4.8: paired
  90 % water-year bootstrap interval of the change excludes 0, of log(sensitivity / primary) for the ratio statistics, and the change
  exceeds the threshold; BH share: more than 10 percentage points); an open ring where the interval excludes 0 but the change stays
  within the threshold. The verdict is recomputed from diff, diff_lo, diff_hi and primary and must equal the column material (else
  the script stops). A rerun row (rerun 1, full B) replaces the screen row (rerun 0) of the same configuration, statistic and scope.
  Cell states besides a value: no value (a statistic of the configuration without a row or a number for that scope: white cell with
  one grey diagonal), not computed (the configuration has no row of that statistic group at all: grey hatching) and absent (the
  configuration has no row in the table: no cells, a short grey text across the matrix saying why, in reader terms: not run with
  the reason of the table (S12: no skew surge series), joint return periods not yet computed (before P3), used only in the H4b
  trend test (S14), headline rivers only (S31), an amplification level evaluated only at the headline rivers, all with the
  extrapolation flag (S34, counted in the jrp table; v4), or no sensitivity result).
  Left columns: factor, configuration id with an asterisk for an unpaired comparison (another window or resampling unit: S01, S02,
  S04, S05; code rule text 'unpaired'), a short level label (full code label in the values table; S03 and S04 name the number of
  set-A mouths with a GloFAS v4 cell, counted in the outlet master table of the mode) and B, the bootstrap replicates of the
  configuration run (column B_used, the BOOT count). The replicates behind each interval (B_common: the replicates common to S00
  and the configuration, at most B_secondary for adjusted tau) are kept per cell in the values table and summarised in the notes.
  Key: colour classes, markers and cell states in the empty corner above the left columns, beside the columns they explain; below
  the matrix only the definitions (materiality threshold and rule, S00 with the primary level of every factor, pooled summaries and
  nulls, B, the asterisk, and the mouth sets of S03 and S04 against S00). No figure text cites the design spec (checked).
  Synthetic mode draws the light diagonal watermark "SYNTHETIC TEST DATA: LAYOUT PREVIEW" over the matrix (the one panel), once in
  each of n equal horizontal bands of the matrix (n = ceil(matrix height / matrix width), 2 here), so the watermark also crosses
  the filled rows near the top.
  No caption and no interpretation are written; the notes file records facts only.

Inputs (read only; nothing is written when an input check fails)
  real (default, --root tables): <root>/p2_sensitivity_v1*.csv with its _meta.json. The file whose meta holds
      sensitivity_rows_complete true (driver 80; the real name will be p2_sensitivity_v1_r2.csv) is taken when it exists, else the
      driver 79 copy whose meta names phase P2 (sensitivity_rows_complete false; P2 columns only). Refused (exit 2) when no such file
      exists, when a meta is missing, or when a meta says synthetic_input true.
  synthetic (--synthetic): <P2_ROOT>/bench/bench_20260911_20260914_170347/p2/
      p2_sensitivity_v1.csv (driver 79 v4, runner v6: the current schema, 25 columns; S01 to S04 and S15 screened and rerun, 150
      rows); with --with-p3 the median_A_null rows of bench/bench_20260911_20260914_130616/p3/p2_sensitivity_v1.csv (driver 80 v4:
      S32, S33, S34) are appended for a layout test of the joint return period columns (the P2 rows of that file come from driver 79
      v3 and are not used). Refused when a meta does not say synthetic_input true.
  outlet master (both modes, P1 table, not a P2 or P3 output): the file the runner pairs with the series (p2lib.runner.input_paths):
      real <P2_ROOT>/tables/p2_outlets_master_v4.csv (p2_config OUTPUTS
      OUTLETS_MASTER_V4), synthetic bench/bench_20260911_20260914_170347/input/p2_outlets_master_v4.csv; columns set_a_pre_g1 and
      glofas_paired give the set-A count and the GloFAS v4 subset of S03 and S04 (runner mouth set glofas_paired = set A and
      glofas_paired). Real 59 and 34 (Table 2), bench 15 and 10.
  jrp table (v4; only when the sensitivity table holds median_A_null rows): the P3 table of the same driver 80 run, read for the
      mouth counts behind the median A_null values (the rule of driver 80 median_logA: pair, sample combined, level, A_null finite
      and above 0, extrapolation_flag 0), the text of an absent derived row (S34) and the replicate counts of the derived rows (meta
      B_counts_applied, levers_applied). real: the latest revision of <root>/p2_jrp_v1*.csv of an S00 run with gate.real true and
      synthetic_input false; synthetic --with-p3: bench/bench_20260911_20260914_130616/p3/p2_jrp_v1.csv (synthetic_input true).
      Every drawn S00 reference and every drawn S32, S33 and S34 value recomputed from it must equal the sensitivity table (else the
      script stops). The file name holds a gate G2 word ('jrp'), so p2_figstyle_ijc.assert_allowed_inputs is replaced for this
      process only by a guard that admits this one table and its meta (as script 103 does; the module file is not edited).
  code (read, not edited): p2lib.runner.sensitivity_grid (rows, factor, level, phase, switch, derived), p2lib.runner.PRIMARY
      (paired rule), p2lib.inference.MATERIALITY, SHARE_TOL and BAND_LEVEL (thresholds). p2lib is imported with its loggers routed to
      the log of this script, so nothing is appended to logs/p2lib_*.log of the running computation.
Outputs (never overwritten; the first free version number k is taken)
  real: figures/IJC/figS03_robustness_matrix_ijc_v<k>.png (300 dpi), .pdf (vector, Arial embedded) and _v<k>_notes.md;
      tables/IJC/figvalues/p2_figS03_robustness_matrix_ijc_values_v<k>.csv with _meta.json (every drawn cell and row text);
      review/p2_ijc_fig_checks_figS03_robustness_matrix_ijc_v<k>.csv (IJC checker); logs/102_p2_ijc_figS03_robustness_matrix.log
  synthetic: only in figures/IJC/_synthetic_previews/: figS03_robustness_matrix_ijc_SYNTHETIC_v<k>.png, .pdf, _notes.md,
      p2_figS03_robustness_matrix_ijc_SYNTHETIC_values_v<k>.csv with _meta.json, p2_ijc_fig_checks_figS03_robustness_matrix_ijc_
      SYNTHETIC_v<k>.csv and 102_p2_ijc_figS03_robustness_matrix_SYNTHETIC.log (with --with-p3 the stem is
      figS03_robustness_matrix_ijc_p3layout_SYNTHETIC). Every output path passes guard_out (SYNTHETIC in every synthetic file name,
      never in a real one). --scratch sends a synthetic run to <p2_config.TOOL_CACHE_ROOT>/ijc_figS03_dev instead (development).
Spec sections
  design_spec_paper2_2026-09-11_r10.md: retarget to the IJC (widths, consequence 2), author decision on the page budget (the
  robustness matrix goes to the supplement), 4.2 and 4.3 (E, E_storm, adjusted tau, BH at FDR 0.10, pooled sea summaries, nulls
  N1, N2, N3, N3b), 4.6 (A_null), 4.8 (sensitivity grid and materiality), 4.9 (screening at B 199 and reruns), 6 (supplement item
  full sensitivity matrix; house figure rules). Index figures/IJC/README_IJC_figures_v5.md section 3 (robustness matrix, slot 8 of
  versions 1 to 3, moved to the supplement; label S3 provisional). Schema: review/p2_p3_table_schema_map_v1.md.
Spec and code (the code is followed where they differ; also written into the notes)
  1. Spec 4.8 names three sea summaries (pooled log E, pooled adjusted tau, median log A_null) plus the BH-significant share; the
     code (driver 79 v4, verification round V1) also writes pooled E_storm against the N3-kind null and the BH share under the N3-kind
     null. Drawn: all five P2 statistics of the code.
  2. Spec 4.8 asks for a paired water-year bootstrap interval; the code pairs only configurations with the primary window and
     resampling unit and uses index-wise differences of independent replicate arrays otherwise (rule text 'unpaired'; S01, S02, S04,
     S05). Drawn with an asterisk.
  3. For the ratio statistics the code writes diff as the linear difference and diff_lo, diff_hi as bounds of log(sensitivity /
     primary) (diff_scale 'log ratio'); the colour uses diff against 20 % of the primary ratio, the markers use the log band.
  4. The code compares S03 and S04 (GloFAS v4 at the set-A mouths with a GloFAS v4 cell) with S00 over all set-A mouths, so their
     change mixes the member and the mouth set (said in the key); S14 (H4b) and S31 (Heffernan and Tawn) never get a row in
     p2_sensitivity_v1.csv.
  5. S41 (Marmara inside the contrasts) changes the analysis only in the sea contrasts, but it is a screened configuration
     (runner.planned_B: ('screen', B_screen) for every id but S00 to S04): its null means (pooled E, pooled E_storm) and BH local
     p-values (BH shares) come from its own 199 replicates against 999 for S00, drawn with the primary's seeds (paired_with). Its
     row therefore shows small Monte Carlo changes, not zeros; pooled adjusted tau keeps the S00 point value. (v1 of this script
     wrongly said its sea summaries equal S00 by construction.)
  6. (v4) Driver 80 takes each median A_null over the mouths without the extrapolation flag at its own pair and level, so a derived
     row compares medians over different mouth sets: S32 (the (Q, S) pair at the 1-year level) and S33 (the 2-year level) against
     S00 (the primary pair at the 1-year level). The key states the counts (real run: S00 47 of 59 mouths, S32 39, S33 11, the
     last only in the Aegean and Mediterranean Seas); the notes add the S33 change on the common mouth set (point values). Driver
     80 writes B_used = min(B_secondary, BOOT) for every derived row and B_common as the replicate array length, NaN replicates
     included; the figure draws the replicates behind the interval instead: B_secondary for S32 (the (Q, S) pair only in
     replicates b < B_secondary, meta levers_applied p3_qs_b199), BOOT of the S00 run for S33 and S34 (the primary pair in every
     replicate).
Usage
  python -B code/102_p2_ijc_figS03_robustness_matrix.py --synthetic            (preview, P2 columns)
  python -B code/102_p2_ijc_figS03_robustness_matrix.py --synthetic --with-p3  (preview, P2 and joint return period columns)
  python -B code/102_p2_ijc_figS03_robustness_matrix.py [--root tables]        (real mode, after the P2 run; the orchestrator)
  options: --no-checker (skip the IJC file checker on the delivered files), --scratch (synthetic development run in the scratch folder)
  Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1 (also set here before numpy is imported).
Versions
  v1 (25 September 2026): first version (batch 2 of the IJC figures, synthetic previews while the real P2 run is in progress).
  v2 (25 September 2026, review 1; v1 kept as code/_prev/102_p2_ijc_figS03_robustness_matrix_pre_review1_2026-09-25.py): no figure
     text cites the spec ('Material', 'Materiality threshold'; asserted); S03 and S04 labelled by their mouth count ('GloFAS v4 W1,
     34 mouths'), not 'paired', and a key sentence on their mouth set against S00; S00 defined in the key with the primary level of
     every factor; key title 'Change against S00 in multiples of the threshold'; B keyed as the replicates of the configuration run,
     B_common per cell in the values table and the notes; colour classes, markers and cell states moved to the empty top-left
     corner; absent-row texts and the S12 skip reason in reader terms; 'Sea labels' and 'Marmara' merged into one factor group (15
     groups); 'All seas' last, as in Tables 2 and 3; the watermark drawn in two bands so it crosses the filled rows; the S41
     statement corrected (item 5 above).
  v3 (26 September 2026, P3 layout; v2 kept as code/_prev/102_p2_ijc_figS03_robustness_matrix_pre_p3layout_2026-09-26.py): the real
     run of 26 September 2026 11:12 on the complete table p2_sensitivity_v1_r2.csv (driver 80 v7) stopped at the layout assertion
     (header 'Estorm (N3)', 1.372 cm at 7.5 pt, against a group of 1.42 cm less 0.06 cm: six groups and the B column '1,000' leave
     columns of 0.285 cm). The group headers now take up to three lines, bottom-aligned on the spanner: Pooled / E / (N1), Pooled /
     E_storm / (N3), Pooled / adjusted / tau, BH share / (N1), BH share / (N3), Median / A_null (the widest line is then 'BH share',
     1.09 cm); the header grows by one line pitch (0.33 cm), the figure stays below 22 cm; font sizes, margins, column rules and the
     key are unchanged. Rows absent after P3 get reader texts from code or meta evidence instead of 'no sensitivity result': a switch
     configuration without its data set (p2lib.runner.switch_available false; S13) 'not run: no monthly mean sea level series'; a P3
     configuration outside meta p3_sensitivities.requested (S09) 'joint return periods: not run for this configuration'; an
     amplification-pair row of the derived loop of driver 80 absent while another row of that loop is present (S34) 'no mouth free of
     the extrapolation flag' (driver 80 writes a derived row per scope only where the median A_null over the unflagged mouths is
     finite). The values table adds row_reason_key and row_reason_evidence. When a row has P2 and median A_null cells with different
     B (S10, S11: B of the dependence run, median A_null from the joint return period screening run), the second key paragraph says
     so. The notes list the rows with median A_null cells, their no-value scopes, the hatched rows and the S00 reference per scope.
  v4 (26 September 2026, review 2; v3 kept as code/_prev/102_p2_ijc_figS03_robustness_matrix_pre_review2_2026-09-26.py): the jrp
     table of the same driver 80 run is read (Inputs; process-local input guard). The mouth counts behind the median A_null values
     are counted with the rule of driver 80 median_logA and every drawn S00 reference and derived value is recomputed from them
     (must equal the table). New key sentence: 'Median A_null over the mouths without the extrapolation flag, all seas (seas in
     column order): S00 47 of 59 (18, 3, 10, 16), S32 39 (11, 2, 10, 16), S33 11 (0, 0, 5, 6).' (the S33 All seas cell, the only
     material median A_null cell, compares 11 Aegean and Mediterranean mouths at the 2-year level with 47 mouths at the 1-year
     level; spec and code item 6). The seas are named once by the column order so that the key keeps 10 lines and the figure
     stays below 22 cm (21.96 cm; the four sea names would take an eleventh line, 22.26 cm). B column of the derived rows: the replicates behind the interval (S32
     B_secondary 199, S33 BOOT 1,000 of the S00 run) with the key clause 'S32 and S33 from the S00 run, the (Q, S) pair in its
     first 199 replicates'; values table columns B_row_table, B_row_source and B_interval. 'B 199' reads 'B = 199'. S34 text from
     the jrp table: '10-year level at the 3 headline rivers only, all with the extrapolation flag' (reason key
     derived_headline_flagged, evidence counted, no longer inferred from absent rows). Notes: mouth counts per row and scope, the S33
     change on the common mouth set, the replicate counts of the derived rows. The index reference is README_IJC_figures_v5.md.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import glob
import json
import time
import argparse
import contextlib

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
sys.dont_write_bytecode = True
sys.path.insert(0, _P2 + "/code")

import numpy as np                  # noqa: E402
import pandas as pd                 # noqa: E402
import matplotlib                   # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt     # noqa: E402
from matplotlib.patches import Rectangle, Polygon   # noqa: E402

import p2_config as C               # noqa: E402
import p2_figstyle_ijc as FI        # noqa: E402
import p2_map_helpers as MH         # noqa: E402

NAME_REAL = "figS03_robustness_matrix_ijc"
SYN_TAG = "SYNTHETIC"
NAME_SYN = NAME_REAL + "_" + SYN_TAG
NAME_SYN_P3 = NAME_REAL + "_p3layout_" + SYN_TAG
SCRIPT = "102_p2_ijc_figS03_robustness_matrix.py"
SCRIPT_VERSION = ("v4 (26 September 2026, review 2: mouth counts behind the median A_null of S00, S32 and S33 in the key, "
                  "replicates behind the derived rows in the B column, S34 text counted in the jrp table)")
LOGSTEM = "102_p2_ijc_figS03_robustness_matrix"
PREVIEW_DIR = FI.FIGURES_IJC + "/_synthetic_previews"
TABLE = "p2_sensitivity_v1.csv"
TABLE_RE = re.compile(r"^p2_sensitivity_v1(?:_r(\d+))?\.csv$")
BENCH_P2_RUN = "bench_20260911_20260914_170347"
BENCH_P3_RUN = "bench_20260911_20260914_130616"
BENCH_P2 = C.BENCH + "/" + BENCH_P2_RUN + "/p2/" + TABLE
BENCH_P3 = C.BENCH + "/" + BENCH_P3_RUN + "/p3/" + TABLE
# v4: the jrp table of the same driver 80 run (mouth counts behind the median A_null values, S34 text, replicates of the derived rows)
JRP_STEM = "p2_jrp_v1"
JRP_RE = re.compile(r"^p2_jrp_v1(?:_r(\d+))?\.csv$")
BENCH_P3_JRP = C.BENCH + "/" + BENCH_P3_RUN + "/p3/" + JRP_STEM + ".csv"
DRIVER80 = "80_p2_run_jrp.py"
JRP_COLS = ("config_id", "hyriv", "sea", "pair", "sample", "level", "A_null", "extrapolation_flag", "headline")
JRP_SAMPLE = "combined"      # driver 80 sens_rows_from(sample=2): p2lib.jrp SAMPLES[2]
JRP_LEVEL_PRIMARY = "1yr"    # lev_p = 0: p2lib.jrp LEVELS[0]
PRIMARY_ID = "S00"
# derived rows of driver 80 (lines 843 to 845): (index of the pair in meta pairs, level of p2lib.jrp LEVELS) of the sensitivity side;
# the primary side is always (pair 0, 1yr)
DERIVED_SPEC = {"primary_qs_pair": (1, "1yr"), "primary_2yr": (0, "2yr"), "primary_10yr": (0, "10yr")}
LEVEL_WORDS = {"1yr": "1-year", "2yr": "2-year", "10yr": "10-year", "50yr": "50-year"}
MASTER_NAME = "p2_outlets_master_v4.csv"
BENCH_MASTER = C.BENCH + "/" + BENCH_P2_RUN + "/input/" + MASTER_NAME       # beside the bench series (p2lib.runner.input_paths)
REAL_MASTER = C.OUTPUTS["OUTLETS_MASTER_V4"]                                # the master of the real run (p2lib.runner.input_paths)
WATERMARK = "SYNTHETIC TEST DATA: LAYOUT PREVIEW"
WATERMARK_LINES = ("SYNTHETIC TEST DATA:", "LAYOUT PREVIEW")
GID_WATERMARK = "p2_synthetic_watermark"
GID_RICH = "p2_rich_"
GID_ABSENT = "p2_absent_row"
REQUIRED_COLS = ("config_id", "member", "window", "mouth_set", "resampling_unit", "station", "level_var", "factor", "level", "statistic",
                 "scope", "primary", "sensitivity", "diff", "diff_lo", "diff_hi", "rule", "material", "B_used", "rerun")
OPTIONAL_COLS = ("diff_scale", "paired", "B_common", "null_kind", "n3_variant")

# ------------------------------------------------------------------------------------------------ what is drawn
# statistic groups: key of column 'statistic', materiality kind of p2lib.inference.materiality, phase, header lines (top to bottom)
# as runs (text, kind) with kind '' (upright), 'it' (italic statistical symbol) or 'sub' (subscript, 7.0 pt, lowered). v3: up to
# three lines, bottom-aligned on the spanner (the null in brackets or the symbol on the bottom line, 'Pooled' on the top line of the
# three pooled groups), so that 'E_storm (N3)' (1.37 cm at 7.5 pt) no longer has to fit one line of a group of 1.42 cm when the
# joint return period group narrows the columns
GROUPS = [
    dict(key="pooled_E", kind="ratio", phase="P2", name="pooled E (N1)",
         head=([("Pooled", "")], [("E", "it")], [("(N1)", "")])),
    dict(key="pooled_E_storm", kind="ratio", phase="P2", name="pooled E_storm (N3)",
         head=([("Pooled", "")], [("E", "it"), ("storm", "sub")], [("(N3)", "")])),
    dict(key="pooled_tau_adj", kind="tau", phase="P2", name="pooled adjusted tau",
         head=([("Pooled", "")], [("adjusted", "")], [("\u03c4", "it")])),
    dict(key="bh_share_N1", kind="share", phase="P2", name="BH-significant share (N1)",
         head=([("BH share", "")], [("(N1)", "")])),
    dict(key="bh_share_N3", kind="share", phase="P2", name="BH-significant share (N3)",
         head=([("BH share", "")], [("(N3)", "")])),
    dict(key="median_A_null", kind="ratio", phase="P3", name="median A_null",
         head=([("Median", "")], [("A", "it"), ("null", "sub")])),
]
HEAD_FIT_PAD = 0.06          # each header line stays this far inside its group width (0.03 cm each side, the spanner inset)
GROUP_KEYS = [g["key"] for g in GROUPS]
SCOPES = [("Black Sea", "Black Sea"), ("Marmara", "Sea of Marmara"), ("Aegean", "Aegean Sea"), ("Mediterranean", "Mediterranean Sea"),
          ("national", "All seas")]       # order and aggregate name of Tables 2 and 3 (scripts 96 and 101: 'All seas' last)
SCOPE_KEYS = [s for s, _ in SCOPES]
# drawn factor groups: the code factors 'sea labels' (S40) and 'Marmara' (S41) form one group, as the one row 'Sea labels; Marmara'
# of spec 4.8 and the 15 factors of Supplementary Figure S1
FACTOR_DRAWN = {"Marmara": "sea labels"}
FACTOR_LINES = {"member and window": ("Member and", "window"), "resampling unit": ("Resampling unit",), "station": ("Station",),
                "water level": ("Water level",), "threshold": ("Threshold",), "lag window": ("Lag window",),
                "declustering": ("Declustering",), "joint count": ("Joint count",), "seasonal adjustment": ("Seasonal adjustment",),
                "screen": ("Screen",), "null": ("Null",), "copula": ("Copula",), "amplification pair": ("Amplification", "pair"),
                "mouths": ("Mouths",), "sea labels": ("Sea labels", "and Marmara")}
# short level labels (the code label of p2lib.runner.sensitivity_grid is kept in the values table); S03 and S04 are set at run time
# from the outlet master ('GloFAS v4 W1, <n> mouths'): the word 'paired' would clash with the asterisk of the unpaired interval
LEVEL_SHORT = {
    "S10": [("ST, plain tide", "")],
    "S11": [("ST, corrected tide", "")], "S12": [("skew surge", "")], "S13": [("TWLd plus monthly MSL", "")],
    "S17": [("time-varying ", ""), ("u", "it"), ("Q", "sub")], "S19": [("\u22121 to +1 d", "")], "S20": [("\u22123 to +3 d", "")],
    "S21": [("r", "it"), ("H", "sub"), (" 1 d", "")], "S22": [("r", "it"), ("H", "sub"), (" 5 d", "")],
    "S23": [("Q e-folding, 3 to 10 d", "")], "S24": [("N", "it"), ("SH", "sub")], "S31": [("Heffernan and Tawn", "")],
    "S34": [("10-year, illustrative", "")], "S36": [("set C", "")], "S39": [("lagoon variant", "")],
    "S41": [("Marmara in the contrasts", "")]}
GLOFAS_LEVEL = {"S03": "GloFAS v4 W1, %s mouths", "S04": "GloFAS v4 W2, %s mouths"}
ABSENT_TEXT = {"H4b": "used only in the H4b trend test",
               "headline_ht": "headline rivers only, no sea summary",
               "p3_pending": "joint return periods: not yet computed",
               "p3_not_requested": "joint return periods: not run for this configuration",
               "derived_no_value": "no mouth free of the extrapolation flag",
               "derived_headline_flagged": "%s level at the %s headline rivers only, all with the extrapolation flag",
               "synthetic": "not in the synthetic bench table",
               "missing": "no sensitivity result"}
# derived P3 rows that driver 80 writes from the S00 run in one loop (S32 (Q, S) pair, S33 2-year, S34 10-year amplification pair):
# a row is written per scope only where the median A_null over the mouths without the extrapolation flag is finite (driver 80
# median_logA and sens_rows_from), so an amplification-pair row that is absent while another row of the loop is present has no
# such mouth in any scope
DERIVED_LOOP = {"primary_qs_pair", "primary_2yr", "primary_10yr"}
DERIVED_LEVEL = {"primary_2yr", "primary_10yr"}
# reader wording of the skip reasons of p2lib.runner.switch_available (matched on the data set named in the reason)
SKIP_TEXT = (("skew surge", "not run: no skew surge series"), ("monthly mean sea level", "not run: no monthly mean sea level series"))
# words that must not appear in any drawn text (design documents and pipeline names are not for the reader)
FORBIDDEN_DRAWN = re.compile(r"\bspec\b|p2_config|B_used|B_common|sensitivity row|input table|trend table|copula table|\bP3 run\b",
                             re.IGNORECASE)

# ------------------------------------------------------------------------------------------------ colours, sizes, layout (cm)
INK = FI.NEUTRALS["text"]                         # #111111
GREY_TEXT = FI.NEUTRALS["reference"]              # #555555
SEP_COLOUR = FI.NEUTRALS["grid"]                  # #c8c8c8
HATCH_COLOUR = "#9a9a9a"
NOVAL_COLOUR = "#8c8c8c"
SPAN_COLOUR = "#333333"
COL_WM, WM_ALPHA = "#7f7f7f", 0.30
CMAP_NAME = "vik"
BIN_COLOURS = FI.cmap_levels_hex(CMAP_NAME, 7)    # centres of 7 equal bins of vik (the notes record the map name)
BIN_EDGES = (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0)
BIN_LABELS = ("x < \u22122", "\u22122 to \u22121", "\u22121 to \u22120.5", "\u22120.5 to 0.5", "0.5 to 1", "1 to 2", "x > 2")
EPS_X = 1e-8
FS_ROW = FI.FS_BASE          # 7.5 pt: factor, id, level, B, group headers, left headers
FS_SMALL = FI.FS_MIN         # 7.0 pt: scope labels, absent-row texts, key
FS_SUB = FI.FS_MIN           # 7.0 pt: subscripts (drawn as their own text, never below 7.0 pt)
SUB_DROP_EM = 0.22           # subscript baseline below the text baseline, in em of the base size (text boxes of adjacent rows stay apart)
CAP_CENTRE_EM = 0.345        # baseline offset that centres capitals on a row centre
W_CM = FI.WIDTH_FULL_CM      # 17.0 (provisional)
X_LEFT = 0.32                # left margin inside the outer frame
X_RIGHT = 0.30
TOP_CM = 0.26
BOTTOM_CM = 0.22
GAP_COL = 0.12               # between the left columns
GAP_TO_MATRIX = 0.20
ROW_CM = 0.32                # row pitch
FACTOR_GAP = 0.10            # gap between factor groups
GROUP_GAP = 0.10             # gap between statistic groups
HEAD_LINE = 0.33             # pitch of the two group header lines
SPAN_GAP = 0.09              # header line 2 baseline to the spanner line
SCOPE_GAP = 0.07             # spanner to the top of the scope labels
CHIP_CM = 0.17
CHIP_GAP = 0.05
LEFTHEAD_BASE = 0.10         # baseline of Factor, Configuration, B above the matrix top
KEY_LINE = 0.33              # pitch of the rows of the corner key (title, bar, ticks, three entry rows)
KEY_CLEAR = 0.25             # corner key to the first scope column (right) and to the left headers (below)
KEY_COL_GAP = 0.30           # between the two entry columns of the corner key
SWATCH_W, SWATCH_H = 0.36, 0.26
SWATCH_TEXT_GAP = 0.10
PAR_GAP = 0.30               # matrix bottom to the centre of the first definition line
PAR_LINE = 0.30              # pitch of the definition lines
PAR_BREAK = 0.08             # extra space between the two definition paragraphs
BAR_H = 0.26
BAR_BIN_W = 0.70
BAR_TRI_W = 0.40
MIN_COL_CM = 0.28
CELL_EDGE_LW = 0.6
DOT = dict(s=15.0, lw=0.5)
RING = dict(s=17.0, lw=0.75, halo=1.8)
KEY_TITLE = "Change against S00 in multiples of the threshold"
KEY_ENTRIES = [[("material", [("Material", "")]), ("interval", [("Interval excludes 0 only", "")]),
                ("unpaired", [("*: unpaired interval", "")])],
               [("no_value", [("No value for the scope", "")]), ("not_computed", [("Statistic not computed", "")]),
                ("absent", [("Grey text: no sea summary", "")])]]


class Refused(Exception):
    """An input check failed; nothing was written."""


def _under(path, folder):
    a = os.path.normcase(os.path.abspath(str(path)))
    b = os.path.normcase(os.path.abspath(str(folder)))
    return a == b or a.startswith(b + os.sep)


def guard_out(path, synthetic, scratch=False):
    """Every output path of the run: synthetic outputs only inside figures/IJC/_synthetic_previews (or the scratch folder with
    --scratch) with SYNTHETIC in the file name; real outputs never there and never with SYNTHETIC in the name. Returns the path."""
    b = os.path.basename(str(path))
    if synthetic:
        where = C.TOOL_CACHE_ROOT + "/ijc_figS03_dev" if scratch else PREVIEW_DIR
        if not _under(path, where) or SYN_TAG not in b:
            raise RuntimeError("synthetic output outside %s or without %s in the name: %s" % (where, SYN_TAG, path))
    else:
        if _under(path, PREVIEW_DIR) or SYN_TAG in b or _under(path, C.TOOL_CACHE_ROOT):
            raise RuntimeError("real output inside the synthetic preview folder, the scratch folder or named SYNTHETIC: %s" % path)
    return str(path).replace("\\", "/")


# ------------------------------------------------------------------------------------------------ reading (no write)
def _meta_path(csv_path):
    return re.sub(r"\.csv$", "_meta.json", csv_path)


def _read_meta(csv_path):
    mp = _meta_path(csv_path)
    if not os.path.isfile(mp):
        raise Refused("meta file missing for %s (expected %s)" % (csv_path, mp))
    with open(mp, encoding="utf-8") as f:
        return json.load(f)


def pick_real(root):
    """The real sensitivity table in root: the latest file whose meta holds sensitivity_rows_complete true (driver 80), else the
    latest driver 79 copy (meta phase P2). Raises Refused when there is none. Only file names and metas are read here."""
    cands = []
    for p in glob.glob(os.path.join(root, "p2_sensitivity_v1*.csv")):
        m = TABLE_RE.match(os.path.basename(p))
        if m:
            cands.append((int(m.group(1) or 1), p.replace("\\", "/")))
    if not cands:
        raise Refused("real input table missing: %s/%s (driver 79 writes it at the end of the P2 run; the complete copy of driver 80 "
                      "follows after gate G2)" % (root.replace("\\", "/"), TABLE))
    cands.sort()
    metas = {p: _read_meta(p) for _, p in cands}
    complete = [p for _, p in cands if metas[p].get("sensitivity_rows_complete") is True]
    p2 = [p for _, p in cands if metas[p].get("phase") == "P2" or "79_p2_run_dependence" in str(metas[p].get("script", ""))]
    path = complete[-1] if complete else (p2[-1] if p2 else None)
    if path is None:
        raise Refused("no sensitivity table in %s names driver 79 (phase P2) or carries sensitivity_rows_complete true: %s" % (
            root, [p for _, p in cands]))
    return path, metas[path], ("complete (driver 80)" if complete else "P2 copy (driver 79)")


def check_meta(path, meta, synthetic):
    si = meta.get("synthetic_input")
    real_gate = (meta.get("gate") or {}).get("real")
    if synthetic and si is not True:
        raise Refused("synthetic mode needs a meta with synthetic_input true: %s holds %r" % (path, si))
    if not synthetic and (si is not False or real_gate is not True):
        raise Refused("real mode needs a meta with synthetic_input false and gate.real true: %s holds %r and %r" % (path, si, real_gate))


def read_table(path):
    df = pd.read_csv(path, dtype={"config_id": str, "statistic": str, "scope": str, "factor": str, "level": str, "rule": str},
                     keep_default_na=True)
    miss = [c for c in REQUIRED_COLS if c not in df.columns]
    if miss:
        raise Refused("columns missing in %s: %s (schema of p2lib.runner / driver 79)" % (path, miss))
    for c in OPTIONAL_COLS:
        if c not in df.columns:
            df[c] = np.nan
    df["rerun"] = pd.to_numeric(df["rerun"], errors="coerce").fillna(0).astype(int)
    return df


@contextlib.contextmanager
def p3_inputs_allowed(allowed_paths):
    """v4: replace p2_figstyle_ijc.assert_allowed_inputs for the duration of the block (this process only; the module file is not
    edited, as in script 103): refuse p2_p2_*, p2_p3_*, realrun_* and p2_dependence_* as before, and admit a name with a gate G2
    word (jrp ...) only when it is one of allowed_paths (the jrp table of this run and its meta)."""
    orig = FI.assert_allowed_inputs
    allowed = {os.path.normcase(os.path.abspath(str(p))) for p in allowed_paths}

    def guard(paths):
        out = []
        for p in ([paths] if isinstance(paths, str) else list(paths)):
            b = os.path.basename(str(p)).lower()
            if b.startswith(FI.FORBIDDEN_PREFIXES) or b.startswith("p2_dependence_"):
                raise ValueError("input not allowed (P2 or P3 replicate cache, running computation's log or P2 table): %s" % p)
            if any(w in b for w in FI.FORBIDDEN_WORDS) and os.path.normcase(os.path.abspath(str(p))) not in allowed:
                raise ValueError("input not allowed in this figure (not its jrp table): %s" % p)
            out.append(str(p))
        return out
    FI.assert_allowed_inputs = guard
    try:
        yield guard
    finally:
        FI.assert_allowed_inputs = orig


def _jrp_run_config(path, meta):
    cfg = (meta.get("arguments") or {}).get("config") if isinstance(meta.get("arguments"), dict) else None
    if cfg:
        return {str(cfg)}
    return set(pd.read_csv(path, usecols=["config_id"], dtype={"config_id": str})["config_id"].unique())


def pick_jrp(root):
    """v4: the latest revision of <root>/p2_jrp_v1*.csv written by an S00 run of driver 80 (meta arguments.config or the config_id
    values); raises Refused when there is none or a meta is missing."""
    cands = []
    for p in glob.glob(os.path.join(root, JRP_STEM + "*.csv")):
        m = JRP_RE.match(os.path.basename(p))
        if m:
            cands.append((int(m.group(1) or 1), p.replace("\\", "/")))
    if not cands:
        raise Refused("the sensitivity table holds median_A_null rows but no %s.csv exists in %s (the mouth counts behind the median "
                      "A_null values come from it)" % (JRP_STEM, root))
    skipped = []
    for _, p in sorted(cands, reverse=True):
        meta = _read_meta(p)
        if PRIMARY_ID in _jrp_run_config(p, meta):
            return p, meta, skipped
        skipped.append(os.path.basename(p))
    raise Refused("no revision of %s.csv in %s comes from an %s run: %s" % (JRP_STEM, root, PRIMARY_ID, skipped))


def read_jrp(path, meta, synthetic):
    """v4: the columns of the jrp table used here, after the meta checks (driver 80; synthetic_input and gate.real as the mode)."""
    if not str(meta.get("script", "")).replace("\\", "/").endswith(DRIVER80):
        raise Refused("%s: the meta names script %r, not code/%s" % (path, meta.get("script"), DRIVER80))
    si = meta.get("synthetic_input")
    real_gate = (meta.get("gate") or {}).get("real") if isinstance(meta.get("gate"), dict) else None
    if synthetic and si is not True:
        raise Refused("synthetic mode needs a jrp meta with synthetic_input true: %s holds %r" % (path, si))
    if not synthetic and (si is not False or real_gate is not True):
        raise Refused("real mode needs a jrp meta with synthetic_input false and gate.real true: %s holds %r and %r" % (path, si, real_gate))
    df = pd.read_csv(path, usecols=lambda c: c in JRP_COLS, dtype={"config_id": str, "sea": str, "pair": str, "sample": str, "level": str})
    miss = [c for c in JRP_COLS if c not in df.columns]
    if miss:
        raise Refused("columns missing in %s: %s" % (path, miss))
    if set(df["config_id"]) != {PRIMARY_ID}:
        raise Refused("%s holds rows of %s, not only %s" % (path, sorted(set(df["config_id"])), PRIMARY_ID))
    for c in ("A_null", "extrapolation_flag", "headline"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def read_inputs(args):
    """Paths, metas and the rows of the sensitivity table(s) for the mode; raises Refused before anything is written."""
    synthetic = bool(args.synthetic)
    if synthetic:
        if args.root is not None:
            raise Refused("--root applies to the real mode only; --synthetic reads %s" % BENCH_P2)
        paths = [BENCH_P2] + ([BENCH_P3] if args.with_p3 else [])
        for p in paths:
            if not os.path.isfile(p):
                raise Refused("synthetic bench table missing: %s" % p)
            if not _under(p, C.BENCH):
                raise Refused("synthetic mode reads only the bench folder: %s" % p)
        metas = [_read_meta(p) for p in paths]
        for p, m in zip(paths, metas):
            check_meta(p, m, True)
        df = read_table(BENCH_P2)
        df["source"] = "p2"
        kind = "synthetic P2 copy (driver 79 v4, %s)" % BENCH_P2_RUN
        if args.with_p3:
            d3 = read_table(BENCH_P3)
            d3 = d3[d3["statistic"] == "median_A_null"].copy()
            d3["source"] = "p3"
            df = pd.concat([df, d3], ignore_index=True)
            kind += " plus the median_A_null rows of the P3 copy (driver 80 v4, %s)" % BENCH_P3_RUN
    else:
        if args.with_p3:
            raise Refused("--with-p3 is a synthetic layout test; the real mode takes the P3 rows from the complete table")
        root = args.root or "tables"
        root = root if os.path.isabs(root) else os.path.join(C.P2, root)
        if not os.path.isdir(root):
            raise Refused("root folder missing: %s" % root)
        if _under(root, C.BENCH) or _under(root, C.TOOL_CACHE_ROOT):
            raise Refused("real mode refuses bench and scratch folders: %s" % root)
        path, meta, kind = pick_real(root)
        check_meta(path, meta, False)
        paths, metas = [path], [meta]
        df = read_table(path)
        df["source"] = np.where(df["statistic"] == "median_A_null", "p3", "p2")
    master = read_master(synthetic)
    # v4: the jrp table of the same driver 80 run when median_A_null rows are drawn
    jrp = None
    if (df["statistic"] == "median_A_null").any():
        if synthetic:
            jpath = BENCH_P3_JRP
            if not os.path.isfile(jpath) or not _under(jpath, C.BENCH):
                raise Refused("synthetic bench jrp table missing: %s" % jpath)
            jmeta = _read_meta(jpath)
        else:
            jpath, jmeta, jskipped = pick_jrp(root)
        jpath = jpath.replace("\\", "/")
        jrp = dict(path=jpath, meta_path=_meta_path(jpath), meta=jmeta, df=read_jrp(jpath, jmeta, synthetic))
    allowed = [jrp["path"], jrp["meta_path"]] if jrp else []
    with p3_inputs_allowed(allowed):
        FI.assert_allowed_inputs(paths + [master["path"]] + ([jrp["path"]] if jrp else []))
    # the P3 sensitivities requested from driver 80 (meta p3_sensitivities.requested of the complete copy; None when unknown)
    p3_requested = None
    for m in metas:
        req = (m.get("p3_sensitivities") or {}).get("requested") if isinstance(m.get("p3_sensitivities"), dict) else None
        if isinstance(req, list):
            p3_requested = [str(c) for c in req]
    return dict(paths=[p.replace("\\", "/") for p in paths], metas=metas, df=df, kind=kind, master=master, p3_requested=p3_requested,
                jrp=jrp)


def _flag(series):
    s = series.astype(str).str.strip().str.lower()
    bad = sorted(set(s) - {"1", "0", "true", "false", "1.0", "0.0"})
    if bad:
        raise Refused("outlet master flag column holds values other than 0 and 1: %s" % bad[:5])
    return s.isin(("1", "true", "1.0")).to_numpy()


def read_master(synthetic):
    """Set-A and GloFAS v4 counts of the outlet master the runner pairs with the series of the mode (P1 table): set A =
    set_a_pre_g1, the S03 and S04 mouth set = set A and glofas_paired (p2lib.runner mouth set 'glofas_paired')."""
    path = BENCH_MASTER if synthetic else REAL_MASTER
    if not os.path.isfile(path):
        raise Refused("outlet master missing: %s" % path)
    if synthetic and not _under(path, C.BENCH):
        raise Refused("synthetic mode reads the bench master only: %s" % path)
    if not synthetic and (_under(path, C.BENCH) or _under(path, C.TOOL_CACHE_ROOT)):
        raise Refused("real mode refuses a bench or scratch master: %s" % path)
    m = pd.read_csv(path, usecols=lambda c: c in ("hyriv", "set_a_pre_g1", "glofas_paired"))
    if not {"set_a_pre_g1", "glofas_paired"} <= set(m.columns):
        raise Refused("outlet master lacks set_a_pre_g1 or glofas_paired: %s" % path)
    a = _flag(m["set_a_pre_g1"])
    g = _flag(m["glofas_paired"])
    return dict(path=path.replace("\\", "/"), n_set_a=int(a.sum()), n_glofas_set_a=int((a & g).sum()), n_rows=int(len(m)))


# ------------------------------------------------------------------------------------------------ p2lib (after the input checks)
def import_library(item_log):
    """Import p2lib.runner and p2lib.inference with every p2lib logger routed to the item log (p2lib is not edited)."""
    orig = C.logger
    routed = []

    def routed_logger(logfile):
        base = os.path.basename(str(logfile))
        if base.startswith("p2lib_"):
            def lg(msg, _b=base):
                routed.append(_b)
                item_log("[%s, routed] %s" % (_b, msg))
            return lg
        return orig(logfile)

    assert "p2lib.runner" not in sys.modules, "p2lib imported before its loggers were routed"
    C.logger = routed_logger
    try:
        from p2lib import runner as R
        from p2lib import inference as I
    finally:
        C.logger = orig
    return R, I, routed


# ------------------------------------------------------------------------------------------------ cells
def factor_drawn(code_factor):
    return FACTOR_DRAWN.get(code_factor, code_factor)


def row_order(R):
    """Grid configurations grouped by drawn factor in the order of first appearance (S42 joins the null group; S40 and S41 form the
    group 'sea labels'). Returns (rows, drawn factors)."""
    grid = R.sensitivity_grid()
    factors = []
    for c in grid:
        f = factor_drawn(c.factor)
        if f not in factors:
            factors.append(f)
    rows = []
    for f in factors:
        rows += [c for c in grid if factor_drawn(c.factor) == f]
    return rows, factors


def skip_text(reason):
    """Reader wording of a skip reason written by driver 79 (p2lib.runner.switch_available)."""
    for key, txt in SKIP_TEXT:
        if key in reason:
            return txt
    r = re.split(r" in p2_config", reason)[0]
    return "not run: " + re.sub(r"^skipped:\s*", "", r)


def is_paired(cfg, R):
    return cfg.window == R.PRIMARY.window and cfg.resampling_unit == R.PRIMARY.resampling_unit


def verdict(kind, row, I):
    """The rule of spec 4.8 (p2lib.inference.materiality) recomputed from one table row; x = change / threshold."""
    thr_ratio, thr_tau, thr_share = I.MATERIALITY["ratio"], I.MATERIALITY["tau"], I.MATERIALITY["share"]
    p, s, d, lo, hi = (float(row[k]) if pd.notna(row[k]) else np.nan for k in ("primary", "sensitivity", "diff", "diff_lo", "diff_hi"))
    excl0 = bool(np.isfinite(lo) and np.isfinite(hi) and (lo > 0 or hi < 0))
    if kind == "share":
        thr = thr_share
        exceed = bool(np.isfinite(d) and abs(d) > thr_share + I.SHARE_TOL)
        material = exceed
        excl0 = False
    elif kind == "tau":
        thr = thr_tau
        exceed = bool(np.isfinite(d) and abs(d) > thr_tau)
        material = excl0 and exceed
    else:
        thr = thr_ratio * abs(p) if np.isfinite(p) else np.nan
        exceed = bool(np.isfinite(d) and np.isfinite(thr) and abs(d) > thr)
        material = excl0 and exceed
    x = d / thr if (np.isfinite(d) and np.isfinite(thr) and thr > 0) else np.nan
    return dict(primary=p, sensitivity=s, diff=d, diff_lo=lo, diff_hi=hi, threshold=thr, x=x, excludes_zero=excl0, exceeds=exceed,
                material=bool(material))


def colour_bin(x):
    if not np.isfinite(x):
        return None
    a = abs(x)
    k = 0 if a <= 0.5 + EPS_X else (1 if a <= 1.0 + EPS_X else (2 if a <= 2.0 + EPS_X else 3))
    return 3 + k if x > 0 else 3 - k


def jrp_summary(jrp, grid_rows, thr_ratio):
    """v4: from the jrp table of the driver 80 run, per row (S00 and the derived rows S32, S33, S34) and scope, the mouths with a row
    and the mouths behind the median A_null (the rule of driver 80 median_logA: pair, sample combined, level, A_null finite and above
    0, extrapolation_flag 0) with that median; the headline rivers at each level; the comparison of each derived row with S00 on the
    common mouth set (All seas, point values only); the replicates behind the derived rows (meta B_counts_applied, levers_applied).
    Nothing is drawn from here that the sensitivity table does not also hold (build_cells checks the medians)."""
    df, meta = jrp["df"], jrp["meta"]
    pairs = [str(p) for p in (meta.get("pairs") or list(dict.fromkeys(df["pair"])))]
    levels = set(df["level"])
    if JRP_LEVEL_PRIMARY not in levels:
        raise ValueError("level %s missing in %s" % (JRP_LEVEL_PRIMARY, jrp["path"]))
    c = df[df["sample"] == JRP_SAMPLE]
    if c.empty:
        raise ValueError("no rows of sample %s in %s" % (JRP_SAMPLE, jrp["path"]))

    def use_mask(d):
        return ((d["extrapolation_flag"] == 0) & np.isfinite(d["A_null"]) & (d["A_null"] > 0)).to_numpy()

    def gmed(v):
        v = np.asarray(v, np.float64)
        return float(np.exp(np.median(np.log(v)))) if v.size else np.nan

    def rows_of(pair, level):
        d = c[(c["pair"] == pair) & (c["level"] == level)]
        if d["hyriv"].duplicated().any():
            raise ValueError("duplicate mouths in %s at pair %s, level %s, sample %s" % (jrp["path"], pair, level, JRP_SAMPLE))
        return d.set_index("hyriv")

    spec = {PRIMARY_ID: (pairs[0], JRP_LEVEL_PRIMARY)}
    for cfg in grid_rows:
        if cfg.derived in DERIVED_SPEC:
            pi, lev = DERIVED_SPEC[cfg.derived]
            if pi < len(pairs) and lev in levels:
                spec[cfg.config_id] = (pairs[pi], lev)
    counts, used = {}, {}
    for cid, (pair, lev) in spec.items():
        d = rows_of(pair, lev)
        used[cid] = set(int(h) for h in d.index[use_mask(d)])
        out = {}
        for sk in SCOPE_KEYS:
            ds = d if sk == "national" else d[d["sea"] == sk]
            u = ds[use_mask(ds)]
            out[sk] = dict(n_rows=int(len(ds)), n_used=int(len(u)), n_headline=int((ds["headline"] == 1).sum()), median=gmed(u["A_null"]))
        counts[cid] = out
    prim = rows_of(*spec[PRIMARY_ID])
    common = {}
    for cid, (pair, lev) in spec.items():
        if cid == PRIMARY_ID:
            continue
        both = sorted(used[cid] & used[PRIMARY_ID])
        if not both:
            common[cid] = None
            continue
        d = rows_of(pair, lev)
        ap, as_ = prim.loc[both, "A_null"].to_numpy(np.float64), d.loc[both, "A_null"].to_numpy(np.float64)
        vp, vs = gmed(ap), gmed(as_)
        seas = d.loc[both, "sea"].value_counts().to_dict()
        common[cid] = dict(n=len(both), n_sensitivity=len(used[cid]), n_primary=len(used[PRIMARY_ID]), primary=vp, sensitivity=vs,
                           diff=vs - vp, x_common=(vs - vp) / (thr_ratio * vp),
                           x_s00_threshold=(vs - vp) / (thr_ratio * counts[PRIMARY_ID]["national"]["median"]),
                           median_ratio=float(np.median(as_ / ap)), seas={str(k): int(v) for k, v in seas.items()})
    bc = meta.get("B_counts_applied") or {}
    if bc.get("B_boot") is None or bc.get("B_secondary") is None:
        raise ValueError("meta B_counts_applied of %s lacks B_boot or B_secondary" % jrp["path"])
    B_boot, B_sec = int(bc["B_boot"]), int(bc["B_secondary"])
    qs_lever = str((meta.get("levers_applied") or {}).get("p3_qs_b199", ""))
    qs_limited = ("second pair in b < %d" % B_sec) in qs_lever
    B_eff = {}
    for cid, (pair, lev) in spec.items():
        if cid == PRIMARY_ID:
            continue
        if pair != pairs[0] and qs_limited:
            B_eff[cid] = (min(B_sec, B_boot), "B_secondary of the S00 run: the (Q, S) pair only in replicates b < %d (meta levers_applied "
                                              "p3_qs_b199 '%s'); column B_common counts the replicate array, NaN replicates included" % (
                                                  B_sec, qs_lever))
        else:
            B_eff[cid] = (B_boot, "BOOT of the S00 run (meta B_counts_applied B_boot): the primary pair in every replicate")
    head = meta.get("headline_rivers")
    return dict(path=jrp["path"], pairs=pairs, spec=spec, counts=counts, common=common, B_boot=B_boot, B_sec=B_sec, B_eff=B_eff,
                B_used_expected=min(B_sec, B_boot), qs_lever=qs_lever, n_headline_meta=len(head) if isinstance(head, list) else None)


def build_cells(inp, R, I, synthetic, log):
    """Rows and cells of the matrix: returns (rows, groups present, cells list, facts)."""
    df = inp["df"]
    grid_rows, factors = row_order(R)
    grid_ids = {c.config_id for c in grid_rows}
    unknown_ids = sorted(set(df["config_id"]) - grid_ids)
    if unknown_ids:
        raise ValueError("configurations in the table but not in p2lib.runner.sensitivity_grid: %s" % unknown_ids)
    stats = set(df["statistic"]) - set(GROUP_KEYS) - {"all"}
    if stats:
        raise ValueError("statistics not drawn by this figure: %s (schema changed?)" % sorted(stats))
    scopes = set(df["scope"]) - set(SCOPE_KEYS) - {"all"}
    if scopes:
        raise ValueError("scopes not drawn by this figure: %s" % sorted(scopes))
    has_p3 = bool((df["statistic"] == "median_A_null").any())
    groups = [g for g in GROUPS if g["phase"] == "P2" or has_p3]
    p3_requested = inp.get("p3_requested")
    derived_ids = [c.config_id for c in grid_rows if c.derived in DERIVED_LOOP]
    derived_present = [c for c in derived_ids if ((df["config_id"] == c) & (df["statistic"] == "median_A_null")).any()]
    derived_loop_ran = bool(derived_present)
    J = None
    if has_p3:
        if not inp.get("jrp"):
            raise ValueError("median_A_null rows drawn without the jrp table of the run (read_inputs should have refused)")
        J = jrp_summary(inp["jrp"], grid_rows, I.MATERIALITY["ratio"])
    rows, cells = [], []
    n_checked, mismatches = 0, []
    for ri, cfg in enumerate(grid_rows):
        cid = cfg.config_id
        sub = df[df["config_id"] == cid]
        skipped = sub[sub["scope"] == "all"]
        vals = sub[sub["scope"] != "all"]
        paired = is_paired(cfg, R)
        if "paired" in vals and vals["paired"].notna().any():
            tp = set(int(v) for v in vals["paired"].dropna())
            if tp != {int(paired)}:
                raise ValueError("paired column of %s (%s) differs from the code rule (%s)" % (cid, tp, paired))
        if cid in GLOFAS_LEVEL:
            if cfg.mouth_set != "glofas_paired":
                raise ValueError("%s no longer uses the mouth set glofas_paired (code changed?): %s" % (cid, cfg.mouth_set))
            level_runs = [(GLOFAS_LEVEL[cid] % FI.fmt_thousands(inp["master"]["n_glofas_set_a"]), "")]
        else:
            level_runs = LEVEL_SHORT.get(cid, [(cfg.level, "")])
        row = dict(ri=ri, config_id=cid, factor=cfg.factor, factor_drawn=factor_drawn(cfg.factor), level=cfg.level, phase=cfg.phase,
                   switch=cfg.switch, derived=cfg.derived, paired=paired, level_runs=level_runs,
                   B=None, rerun_used=False, state="values", text="", groups={})
        if vals.empty:
            row["state"] = "absent"
            if not skipped.empty:
                row["reason_table"] = str(skipped["rule"].iloc[0])
                row["text"] = skip_text(row["reason_table"])
                row["text_key"] = "skipped"
            elif cfg.phase == "H4b":
                row["text"], row["text_key"] = ABSENT_TEXT["H4b"], "H4b"
            elif cfg.derived == "headline_ht":
                row["text"], row["text_key"] = ABSENT_TEXT["headline_ht"], "headline_ht"
            elif cfg.phase in ("P3", "derived") and not has_p3:
                row["text"], row["text_key"] = ABSENT_TEXT["p3_pending"], "p3_pending"
            elif synthetic:
                row["text"], row["text_key"] = ABSENT_TEXT["synthetic"], "synthetic"
            elif cfg.switch and not R.switch_available(cfg)[0]:
                # v3: a switch configuration without its data set (p2lib.runner.switch_available) cannot run in any phase
                row["reason_evidence"] = "p2lib.runner.switch_available: " + R.switch_available(cfg)[1]
                row["text"], row["text_key"] = skip_text(R.switch_available(cfg)[1]), "switch_unavailable"
            elif cfg.phase == "P3" and has_p3 and p3_requested is not None and cid not in p3_requested:
                # v3: a P3 configuration left out of the sensitivities requested from driver 80 (meta p3_sensitivities.requested)
                row["reason_evidence"] = "meta p3_sensitivities.requested of the input: %s" % ", ".join(p3_requested)
                row["text"], row["text_key"] = ABSENT_TEXT["p3_not_requested"], "p3_not_requested"
            elif cfg.derived in DERIVED_LEVEL and has_p3 and J is not None and cid in J["counts"]:
                # v4: counted in the jrp table (v3 inferred it from the rows driver 80 wrote for the other derived rows): the mouths
                # with a row at this level, the headline rivers among them and those without the extrapolation flag
                n = J["counts"][cid]["national"]
                pair, lev = J["spec"][cid]
                row["reason_evidence"] = ("%s, level %s, pair %s, sample %s: %d mouths with a row, %d of them headline rivers (p2lib.jrp "
                                          "evaluates the 10-year and 50-year levels at the headline rivers only), %d without the "
                                          "extrapolation flag; driver 80 wrote rows of its derived loop for %s" % (
                                              os.path.basename(J["path"]), lev, pair, JRP_SAMPLE, n["n_rows"], n["n_headline"],
                                              n["n_used"], ", ".join(derived_present) if derived_present else "no configuration"))
                if n["n_used"] > 0:
                    raise ValueError("%s has %d mouths without the extrapolation flag at level %s in the jrp table but no row in the "
                                     "sensitivity table" % (cid, n["n_used"], lev))
                if n["n_rows"] > 0 and n["n_headline"] == n["n_rows"]:
                    row["text"] = ABSENT_TEXT["derived_headline_flagged"] % (LEVEL_WORDS.get(lev, lev), FI.fmt_thousands(n["n_rows"]))
                    row["text_key"] = "derived_headline_flagged"
                else:
                    row["text"], row["text_key"] = ABSENT_TEXT["derived_no_value"], "derived_no_value"
            elif cfg.derived in DERIVED_LEVEL and has_p3 and derived_loop_ran:
                # v3 wording, kept for a derived row the jrp table cannot place (no such level in the table)
                row["reason_evidence"] = ("driver 80 wrote rows of its derived loop (%s) but none for this "
                                       "configuration: no scope with a mouth free of the extrapolation flag at this level" %
                                       ", ".join(derived_present))
                row["text"], row["text_key"] = ABSENT_TEXT["derived_no_value"], "derived_no_value"
            else:
                row["text"], row["text_key"] = ABSENT_TEXT["missing"], "missing"
                log("WARNING: configuration %s (phase %s) has no row in the real table" % (cid, cfg.phase))
            rows.append(row)
            continue
        Bs = []
        for gi, g in enumerate(groups):
            gsub = vals[vals["statistic"] == g["key"]]
            gstate = "computed" if not gsub.empty else "not_computed"
            row["groups"][g["key"]] = gstate
            for si, (sk, sname) in enumerate(SCOPES):
                cell = dict(ri=ri, config_id=cid, factor=cfg.factor, level=cfg.level, group=g["key"], group_index=gi, kind=g["kind"],
                            scope=sk, scope_display=sname, scope_index=si, state=gstate, rerun=np.nan, B_used=np.nan, B_common=np.nan,
                            paired=int(paired), null_kind="", n3_variant="", diff_scale="", rule="", material_table=np.nan, source="",
                            B_interval=np.nan, n_mouths_primary=np.nan, n_mouths_sensitivity=np.nan)
                if gstate == "computed":
                    rr = gsub[gsub["scope"] == sk]
                    if rr.empty:
                        cell["state"] = "no_value"
                    else:
                        r1 = rr[rr["rerun"] == 1]
                        pick = r1 if not r1.empty else rr[rr["rerun"] == 0]
                        if len(pick) != 1:
                            raise ValueError("%d rows for %s %s %s rerun %s" % (len(pick), cid, g["key"], sk, not r1.empty))
                        r = pick.iloc[0]
                        v = verdict(g["kind"], r, I)
                        if not np.isfinite(v["diff"]):
                            cell["state"] = "no_value"
                        if np.isfinite(v["primary"]) and np.isfinite(v["sensitivity"]) and np.isfinite(v["diff"]):
                            if not np.isclose(v["diff"], v["sensitivity"] - v["primary"], rtol=1e-6, atol=1e-9):
                                raise ValueError("diff of %s %s %s is not sensitivity minus primary" % (cid, g["key"], sk))
                        mt = int(r["material"]) if pd.notna(r["material"]) else None
                        n_checked += 1
                        if mt is None or mt != int(v["material"]):
                            mismatches.append((cid, g["key"], sk, mt, int(v["material"])))
                        cell.update(v)
                        cell.update(rerun=int(r["rerun"]), B_used=float(r["B_used"]) if pd.notna(r["B_used"]) else np.nan,
                                    B_common=float(r["B_common"]) if pd.notna(r["B_common"]) else np.nan,
                                    null_kind=str(r["null_kind"]) if pd.notna(r["null_kind"]) else "",
                                    n3_variant=str(r["n3_variant"]) if pd.notna(r["n3_variant"]) else "",
                                    diff_scale=str(r["diff_scale"]) if pd.notna(r["diff_scale"]) else "", rule=str(r["rule"]),
                                    material_table=mt, source=str(r["source"]))
                        if int(r["rerun"]) == 1:
                            row["rerun_used"] = True
                        if g["phase"] == "P2" and pd.notna(r["B_used"]):
                            Bs.append(int(r["B_used"]))
                        elif pd.notna(r["B_used"]):
                            row.setdefault("B_p3", set()).add(int(r["B_used"]))
                if cell["state"] == "computed":
                    cell["bin"] = colour_bin(cell["x"])
                    cell["marker"] = "material" if cell["material"] else ("interval" if cell["excludes_zero"] else "")
                cells.append(cell)
        if Bs:
            if len(set(Bs)) != 1:
                raise ValueError("B_used differs within the P2 rows drawn for %s: %s" % (cid, sorted(set(Bs))))
            row["B"] = Bs[0]
        elif row.get("B_p3"):
            row["B"] = max(row["B_p3"])
        rows.append(row)
    if mismatches:
        raise ValueError("materiality verdict recomputed from the table differs from column material in %d cells: %s" % (
            len(mismatches), mismatches[:6]))
    log("verdicts recomputed for %d cells: all equal to column material" % n_checked)
    for c in cells:
        if c["state"] == "computed":
            c["B_interval"] = c["B_common"]
    # v3: rows whose drawn B (the dependence run) differs from the B of their median A_null rows (the joint return period run)
    b_mixed = [(r["config_id"], sorted(r["B_p3"])) for r in rows
               if r["state"] == "values" and r.get("B_p3") and r["B"] is not None and set(r["B_p3"]) != {r["B"]}]
    jrp_key, n_med_checked = None, 0
    if J is not None:
        # v4: every drawn S00 reference and every drawn derived value recomputed from the jrp table must equal the sensitivity table;
        # a derived scope without a row must have no unflagged mouth on one side (driver 80 sens_rows_from)
        bad = []
        for c in cells:
            if c["group"] != "median_A_null":
                continue
            ref = J["counts"][PRIMARY_ID][c["scope"]]
            der = J["counts"].get(c["config_id"]) if c["config_id"] != PRIMARY_ID else None
            if c["state"] == "computed":
                c["n_mouths_primary"] = ref["n_used"]
                n_med_checked += 1
                if not np.isclose(c["primary"], ref["median"], rtol=1e-6, atol=0.0):
                    bad.append((c["config_id"], c["scope"], "primary", c["primary"], ref["median"]))
                if der is not None:
                    c["n_mouths_sensitivity"] = der[c["scope"]]["n_used"]
                    n_med_checked += 1
                    if not np.isclose(c["sensitivity"], der[c["scope"]]["median"], rtol=1e-6, atol=0.0):
                        bad.append((c["config_id"], c["scope"], "sensitivity", c["sensitivity"], der[c["scope"]]["median"]))
            elif c["state"] == "no_value" and der is not None:
                c["n_mouths_primary"] = ref["n_used"]
                c["n_mouths_sensitivity"] = der[c["scope"]]["n_used"]
                if der[c["scope"]]["n_used"] > 0 and ref["n_used"] > 0:
                    bad.append((c["config_id"], c["scope"], "no row although both sides have unflagged mouths", ref["n_used"],
                                der[c["scope"]]["n_used"]))
        if bad:
            raise ValueError("median A_null of the sensitivity table differs from the jrp table (%s): %s" % (J["path"], bad[:6]))
        log("median A_null recomputed from %s with the rule of driver 80 median_logA: %d values (S00 references and derived rows) "
            "equal the sensitivity table" % (J["path"], n_med_checked))
        # v4: B of the derived rows = the replicates behind their interval (driver 80 writes min(B_secondary, BOOT) into B_used)
        for r in rows:
            if r["state"] != "values" or r["config_id"] not in J["B_eff"]:
                continue
            if r["B"] is None or int(r["B"]) != J["B_used_expected"]:
                raise ValueError("B_used of the derived row %s is %s, not min(B_secondary, BOOT) = %d of the jrp meta (driver 80 changed?)" % (
                    r["config_id"], r["B"], J["B_used_expected"]))
            r["B_table"] = r["B"]
            r["B"], r["B_source"] = J["B_eff"][r["config_id"]]
            for c in cells:
                if c["ri"] == r["ri"] and c["state"] == "computed" and c["group"] == "median_A_null" and np.isfinite(c["B_common"]):
                    c["B_interval"] = min(float(c["B_common"]), float(r["B"]))
            log("derived row %s: B drawn %s (%s), B_used of the table %s" % (r["config_id"], FI.fmt_thousands(r["B"]), r["B_source"],
                                                                           FI.fmt_thousands(r["B_table"])))
        derived_rows = [r["config_id"] for r in rows if r["state"] == "values" and r["config_id"] in J["B_eff"]]
        qs_rows = [cid for cid in derived_rows if J["spec"][cid][0] != J["pairs"][0]]
        jrp_key = dict(counts=J["counts"], derived_rows=derived_rows, qs_rows=qs_rows,
                       qs_B={cid: J["B_eff"][cid][0] for cid in qs_rows})
    facts = dict(factors=factors, has_p3=has_p3, n_checked=n_checked, grid_rows=grid_rows, b_mixed=b_mixed,
                 p3_requested=p3_requested, derived_present=derived_present, jrp=J, jrp_key=jrp_key, n_med_checked=n_med_checked)
    return rows, groups, cells, facts


# ------------------------------------------------------------------------------------------------ text measurement and drawing
class Meter:
    """Text widths in cm at the export dpi (a measuring figure; nothing is saved)."""
    def __init__(self):
        self.fig = plt.figure(figsize=(W_CM / 2.54, 4.0 / 2.54), dpi=FI.DPI)
        self.ren = self.fig.canvas.get_renderer()
        self.cache = {}

    def w(self, s, fs, kind=""):
        key = (s, float(fs), kind)
        if key not in self.cache:
            t = self.fig.text(0, 0, s, fontsize=fs, fontstyle="italic" if kind == "it" else "normal")
            self.cache[key] = t.get_window_extent(self.ren).width / FI.DPI * 2.54
            t.remove()
        return self.cache[key]

    def runs_w(self, runs, fs):
        return sum(self.w(s, FS_SUB if k == "sub" else fs, k) for s, k in runs)

    def close(self):
        plt.close(self.fig)


def merge_runs(runs):
    out = []
    for s, k in runs:
        if out and out[-1][1] == k:
            out[-1] = (out[-1][0] + s, k)
        else:
            out.append((s, k))
    return out


def wrap_runs(M, runs, fs, max_w):
    """Greedy line breaking of rich runs at spaces (a subscript stays with its symbol); returns a list of lines of runs."""
    words, cur = [], []
    for s, k in runs:
        parts = s.split(" ")
        for i, p in enumerate(parts):
            if i > 0 and cur:
                words.append(cur)
                cur = []
            if p:
                cur.append((p, k))
    if cur:
        words.append(cur)
    space = M.w("a a", fs) - M.w("aa", fs)
    lines, line, lw = [], [], 0.0
    for wd in words:
        ww = M.runs_w(wd, fs)
        add = ww if not line else space + ww
        if line and lw + add > max_w:
            lines.append(line)
            line, lw = [wd], ww
        else:
            line.append(wd)
            lw += add
    if line:
        lines.append(line)
    out = []
    for ln in lines:
        rr = []
        for j, wd in enumerate(ln):
            if j > 0:
                rr.append((" ", ""))
            rr += wd
        out.append(merge_runs(rr))
    return out


class Painter:
    """Draws in centimetres on one axes that covers the whole figure (axis off)."""
    def __init__(self, fig, H):
        self.fig, self.H = fig, H
        self.ax = fig.add_axes([0, 0, 1, 1])
        self.ax.set_xlim(0, W_CM)
        self.ax.set_ylim(0, H)
        self.ax.axis("off")
        self.ax.set_autoscale_on(False)
        self.M = Meter()
        self.n_rich = 0

    def runs(self, x, y, runs, fs, ha="left", color=INK, zorder=5):
        """Rich runs on one baseline at (x, y) cm; subscripts at 7.0 pt, lowered by SUB_DROP_EM of the base size."""
        widths = [self.M.w(s, FS_SUB if k == "sub" else fs, k) for s, k in runs]
        tot = sum(widths)
        cx = x - tot / 2.0 if ha == "center" else (x - tot if ha == "right" else x)
        gid = GID_RICH + str(self.n_rich)
        self.n_rich += 1
        out = []
        for (s, k), w in zip(runs, widths):
            size = FS_SUB if k == "sub" else fs
            dy = -SUB_DROP_EM * fs / 72.0 * 2.54 if k == "sub" else 0.0
            t = self.ax.text(cx, y + dy, s, fontsize=size, fontstyle="italic" if k == "it" else "normal", ha="left", va="baseline",
                             color=color, zorder=zorder, gid=gid)
            out.append(t)
            cx += w
        return out, tot

    def baseline(self, y_centre, fs):
        return y_centre - CAP_CENTRE_EM * fs / 72.0 * 2.54


# ------------------------------------------------------------------------------------------------ layout and drawing
def _and(items):
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def key_texts(master, b_mixed=(), jrp_key=None):
    """The two definition paragraphs below the matrix as rich runs (wrapped at draw time): (1) materiality threshold and rule;
    (2) S00 with the primary level of every factor (spec 4.8, column Primary; p2lib.runner.RunConfig defaults), pooled summaries and
    nulls, B, the asterisk and the mouth sets of S03 and S04 against S00 (counts from the outlet master of the mode); v4 with the
    P3 columns: the B of the derived rows (from the S00 run; the (Q, S) pair in its first B_secondary replicates) and the mouths behind
    the median A_null of S00 and of the derived rows (counted in the jrp table)."""
    thr = [("Materiality threshold: 20 % of the S00 value for pooled ", ""), ("E", "it"), (", ", ""), ("E", "it"),
           ("storm", "sub"), (" and median ", ""), ("A", "it"), ("null", "sub"), (", 0.05 for adjusted ", ""), ("\u03c4", "it"),
           (", 10 percentage points for the BH share (share of BH-significant mouths; Benjamini and Hochberg, FDR 0.10). Material: "
            "the paired 90 % water-year bootstrap interval of the change (of log(sensitivity / S00) for ", ""), ("E", "it"), (", ", ""),
           ("E", "it"), ("storm", "sub"), (" and ", ""), ("A", "it"), ("null", "sub"),
           (") excludes 0 and the change exceeds the threshold; for the BH share the threshold alone.", "")]
    s00 = [("S00 (primary): MERRA-2 W1; water years; station P1; S for dependence, TWLd for return periods; fixed p95; lag window "
            "\u22123 to +10 d; ", ""), ("r", "it"), ("H", "sub"), (" 3 d and Q intervals; ", ""), ("N", "it"), ("J", "sub"),
           (" one-to-one; day-of-year PIT; whole-date screen; nulls N1 and N3; AIC copula selection; 1-year amplification pair; set A; "
            "sea labels by station coordinates, Marmara outside the contrasts. Pooled: block-weighted summary of a sea or of all seas; "
            "N1 and N3: the nulls of the pooled statistic and of the BH test (S27 uses N2 in place of N1, S28 N3b in place of N3). B: "
            "bootstrap replicates of the configuration run (full-B reruns replace screening runs", "")]
    if b_mixed:
        # v3: a row with P2 and P3 cells draws the B of its dependence run; its median A_null comes from the joint return period run
        bvals = sorted({b for _, bs in b_mixed for b in bs})
        s00 += [("; median ", ""), ("A", "it"), ("null", "sub"),
                (" of %s from a run with B = %s" % (_and([c for c, _ in b_mixed]), _and([FI.fmt_thousands(b) for b in bvals])), "")]
    if jrp_key and jrp_key["derived_rows"]:
        # v4: the derived rows come from the S00 run; the (Q, S) pair only in its first B_secondary replicates
        txt = "; %s from the S00 run" % _and(jrp_key["derived_rows"])
        if jrp_key["qs_rows"]:
            txt += ", the (Q, S) pair in its first %s replicates" % _and(sorted({FI.fmt_thousands(b) for b in jrp_key["qs_B"].values()}))
        s00 += [(txt, "")]
    s00 += [("). *: other window or resampling unit. S03, S04: GloFAS v4 at the %s set-A mouths with a GloFAS v4 cell, against S00 "
             "at all %s." % (FI.fmt_thousands(master["n_glofas_set_a"]), FI.fmt_thousands(master["n_set_a"])), "")]
    if jrp_key:
        # v4: the mouths behind each median A_null (driver 80 takes each over the mouths without the extrapolation flag at its own
        # pair and level); the seas of the derived rows in the order of the S00 list
        cp = jrp_key["counts"][PRIMARY_ID]
        seas = [(sk, name) for sk, name in SCOPES if sk != "national"]
        txt = " over the mouths without the extrapolation flag, all seas (seas in column order): S00 %s of %s (%s)" % (
            FI.fmt_thousands(cp["national"]["n_used"]), FI.fmt_thousands(cp["national"]["n_rows"]),
            ", ".join(FI.fmt_thousands(cp[sk]["n_used"]) for sk, _ in seas))
        for cid in jrp_key["derived_rows"]:
            cd = jrp_key["counts"][cid]
            txt += ", %s %s (%s)" % (cid, FI.fmt_thousands(cd["national"]["n_used"]),
                                     ", ".join(FI.fmt_thousands(cd[sk]["n_used"]) for sk, _ in seas))
        s00 += [(" Median ", ""), ("A", "it"), ("null", "sub"), (txt + ".", "")]
    return [thr, s00]


def corner_key_layout(M, x_m0, y_mtop, H):
    """Positions (cm) of the key in the empty corner above the left columns: title on the baseline of the first group header line,
    then the colour bar, its tick labels and three rows of two entry columns. Asserts that the block stays left of the first scope
    column and above the left headers, each by at least KEY_CLEAR."""
    y_h1 = H - TOP_CM - 0.26
    y_c0 = y_h1 + CAP_CENTRE_EM * FS_SMALL / 72.0 * 2.54          # centre of row 0 (its baseline is y_h1)
    y_row = [y_c0 - k * KEY_LINE for k in range(6)]
    col_w = []
    for col in KEY_ENTRIES:
        ws = []
        for state, runs in col:
            tw = M.runs_w(runs, FS_SMALL)
            ws.append(tw + (SWATCH_W + SWATCH_TEXT_GAP if state in ("material", "interval", "no_value", "not_computed") else 0.0))
        col_w.append(max(ws))
    x_col = [X_LEFT, X_LEFT + col_w[0] + KEY_COL_GAP]
    bar_right = X_LEFT + 2 * BAR_TRI_W + 5 * BAR_BIN_W
    right = max(X_LEFT + M.w(KEY_TITLE, FS_SMALL), bar_right, x_col[1] + col_w[1])
    x_limit = x_m0 - KEY_CLEAR
    if right > x_limit:
        raise AssertionError("corner key %.2f cm wide ends at %.2f cm, beyond %.2f cm (first scope column %.2f cm)" % (
            right - X_LEFT, right, x_limit, x_m0))
    bottom = y_row[5] - 0.5 * KEY_LINE
    lefthead_top = y_mtop + LEFTHEAD_BASE + 0.72 * FS_ROW / 72.0 * 2.54
    if bottom < lefthead_top + KEY_CLEAR:
        raise AssertionError("corner key reaches %.2f cm, the left headers top at %.2f cm" % (bottom, lefthead_top))
    return dict(y_title_base=y_h1, y_row=y_row, x_col=x_col, col_w=col_w, bar_right=bar_right, right=right, x_limit=x_limit,
                bottom=bottom, clear_right=x_limit + KEY_CLEAR - right, clear_below=bottom - lefthead_top)


def layout(rows, groups, facts, M, master):
    """Positions (cm) of every column, row and key element; the figure height follows from them."""
    # left columns, measured
    fac_w = max(M.w(line, FS_ROW) for f in facts["factors"] for line in FACTOR_LINES.get(f, (f[:1].upper() + f[1:],)))
    fac_w = max(fac_w, M.w("Factor", FS_ROW))
    id_w = max(M.runs_w([(r["config_id"], ""), ("*", "")], FS_ROW) for r in rows)
    lev_w = max(max(M.runs_w(r["level_runs"], FS_ROW) for r in rows), M.w("Configuration", FS_ROW) - id_w - GAP_COL)
    b_w = max([M.w(FI.fmt_thousands(r["B"]), FS_ROW) for r in rows if r["B"] is not None] + [M.w("B", FS_ROW)])
    x_fac = X_LEFT
    x_id = x_fac + fac_w + GAP_COL + 0.06
    x_lev = x_id + id_w + 0.06
    x_b1 = x_lev + lev_w + GAP_COL + b_w
    x_m0 = x_b1 + GAP_TO_MATRIX
    x_m1 = W_CM - X_RIGHT
    G = len(groups)
    cw = (x_m1 - x_m0 - (G - 1) * GROUP_GAP) / (5.0 * G)
    if cw < MIN_COL_CM:
        raise AssertionError("column width %.3f cm below %.2f cm" % (cw, MIN_COL_CM))
    head_fit = []                                     # every header line stays within its group spanner (0.03 cm inset each side)
    for g in groups:
        for line in g["head"]:
            lw = M.runs_w(line, FS_ROW)
            head_fit.append(("".join(t for t, _ in line), lw, 5 * cw - HEAD_FIT_PAD - lw))
            if lw > 5 * cw - HEAD_FIT_PAD:
                raise AssertionError("header %r (%.3f cm) wider than its group (%.2f cm) less %.2f cm" % (
                    "".join(t for t, _ in line), lw, 5 * cw, HEAD_FIT_PAD))
    col_x = {}
    for gi, g in enumerate(groups):
        for si in range(5):
            col_x[(gi, si)] = x_m0 + gi * (5 * cw + GROUP_GAP) + si * cw
    # header heights: n_head lines at the pitch HEAD_LINE, bottom-aligned on the spanner (v3; v2 had two lines)
    n_head = max(len(g["head"]) for g in groups)
    scope_h = max(M.w(n, FS_SMALL) for _, n in SCOPES)
    head_h = TOP_CM + 0.26 + (n_head - 1) * HEAD_LINE + SPAN_GAP + SCOPE_GAP + scope_h + CHIP_GAP + CHIP_CM + CHIP_GAP
    # rows
    n_gaps = len(facts["factors"]) - 1
    mat_h = len(rows) * ROW_CM + n_gaps * FACTOR_GAP
    # below the matrix: the wrapped definition paragraphs only (colour classes, markers and cell states sit in the top-left corner)
    key_w = x_m1 - X_LEFT
    paras = [wrap_runs(M, p, FS_SMALL, key_w) for p in key_texts(master, facts.get("b_mixed", ()), facts.get("jrp_key"))]
    n_par_lines = sum(len(p) for p in paras)
    key_h = PAR_GAP + (n_par_lines - 1) * PAR_LINE + (len(paras) - 1) * PAR_BREAK + 0.14
    H = round(head_h + mat_h + key_h + BOTTOM_CM, 2)
    y_mtop = H - head_h
    corner = corner_key_layout(M, x_m0, y_mtop, H)
    return dict(x_fac=x_fac, x_id=x_id, x_lev=x_lev, x_b1=x_b1, x_m0=x_m0, x_m1=x_m1, cw=cw, col_x=col_x, fac_w=fac_w, id_w=id_w,
                lev_w=lev_w, b_w=b_w, scope_h=scope_h, head_h=head_h, mat_h=mat_h, key_h=key_h, H=H, y_mtop=y_mtop,
                y_mbot=y_mtop - mat_h, paras=paras, n_par_lines=n_par_lines, corner=corner, n_head=n_head, head_fit=head_fit)


def row_centres(rows, L):
    ys, gap, prev = {}, 0, None
    for r in rows:
        if prev is not None and r["factor_drawn"] != prev:
            gap += 1
        ys[r["ri"]] = L["y_mtop"] - (len(ys) + 0.5) * ROW_CM - gap * FACTOR_GAP
        prev = r["factor_drawn"]
    return ys


def draw_cell(P, x, y0, w, h, cell):
    ax = P.ax
    st = cell["state"]
    if st == "computed":
        ax.add_patch(Rectangle((x, y0), w, h, facecolor=BIN_COLOURS[cell["bin"]], edgecolor="white", lw=CELL_EDGE_LW, zorder=2.0))
        xc, yc = x + w / 2.0, y0 + h / 2.0
        if cell["marker"] == "material":
            ax.scatter([xc], [yc], s=DOT["s"], marker="o", facecolor=INK, edgecolor="white", linewidths=DOT["lw"], zorder=4.0)
        elif cell["marker"] == "interval":
            ax.scatter([xc], [yc], s=RING["s"], marker="o", facecolor="none", edgecolor="white", linewidths=RING["halo"], zorder=3.9)
            ax.scatter([xc], [yc], s=RING["s"], marker="o", facecolor="none", edgecolor=INK, linewidths=RING["lw"], zorder=4.0)
    elif st == "no_value":
        ax.add_patch(Rectangle((x, y0), w, h, facecolor="white", edgecolor="white", lw=CELL_EDGE_LW, zorder=2.0))
        ax.plot([x + 0.06 * w, x + 0.94 * w], [y0 + 0.08 * h, y0 + 0.92 * h], color=NOVAL_COLOUR, lw=0.5, zorder=2.1,
                solid_capstyle="butt")
        ax.add_patch(Rectangle((x, y0), w, h, facecolor="none", edgecolor=SEP_COLOUR, lw=0.4, zorder=2.2))
    elif st == "not_computed":
        ax.add_patch(Rectangle((x, y0), w, h, facecolor="white", edgecolor=HATCH_COLOUR, lw=0.0, hatch="//////", zorder=2.0))
        ax.add_patch(Rectangle((x, y0), w, h, facecolor="none", edgecolor="white", lw=CELL_EDGE_LW, zorder=2.1))


def key_swatch(P, x, yc, state):
    w, h = SWATCH_W, SWATCH_H
    cell = dict(state=state, bin=3, marker="")
    if state == "material":
        cell = dict(state="computed", bin=4, marker="material")
    elif state == "interval":
        cell = dict(state="computed", bin=4, marker="interval")
    draw_cell(P, x, yc - h / 2.0, w, h, cell)
    return w


def watermark_bands(L):
    """n equal horizontal bands of the matrix, n = ceil(matrix height / matrix width), top band first: (x0, x1, y0, y1) in cm."""
    x0, x1, y0, y1 = L["x_m0"], L["x_m1"], L["y_mbot"], L["y_mtop"]
    n = max(1, int(np.ceil((y1 - y0) / (x1 - x0))))
    h = (y1 - y0) / n
    return [(x0, x1, y1 - (k + 1) * h, y1 - k * h) for k in range(n)]


def add_watermarks(P, L):
    """Light diagonal watermark over the matrix (the one panel), once per band of watermark_bands, each along its band's lower-left
    to upper-right diagonal, bold, grey at 30 % opacity, above the cells; one size for all bands: the largest from 30 pt down whose
    rotated extent stays inside every band with a 4 % margin. Returns (texts, size, angles, bands)."""
    ax, fig = P.ax, P.fig
    bands = watermark_bands(L)
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    to_px = ax.transData.transform
    for fs in np.arange(30.0, 11.5, -0.5):
        texts, angles, ok = [], [], True
        for (x0, x1, y0, y1) in bands:
            ang = float(np.degrees(np.arctan2(y1 - y0, x1 - x0)))
            (px0, py0), (px1, py1) = to_px((x0, y0)), to_px((x1, y1))
            t = ax.text((x0 + x1) / 2.0, (y0 + y1) / 2.0, "\n".join(WATERMARK_LINES), rotation=ang, rotation_mode="anchor",
                        ha="center", va="center", multialignment="center", fontsize=float(fs), fontweight="bold", color=COL_WM,
                        alpha=WM_ALPHA, zorder=6.0, gid=GID_WATERMARK, linespacing=1.15)
            texts.append(t)
            angles.append(ang)
            e = t.get_window_extent(ren)
            mx, my = 0.04 * (px1 - px0), 0.04 * (py1 - py0)
            if not (e.x0 >= px0 + mx and e.x1 <= px1 - mx and e.y0 >= py0 + my and e.y1 <= py1 - my):
                ok = False
                break
        if ok:
            return texts, float(fs), angles, bands
        for t in texts:
            t.remove()
    raise AssertionError("watermark does not fit the bands of the matrix")


def draw(rows, groups, cells, facts, synthetic, log, master):
    FI.apply_paper_style()
    M = Meter()
    L = layout(rows, groups, facts, M, master)
    M.close()
    if L["H"] > FI.MAX_HEIGHT_CM:
        raise AssertionError("figure height %.2f cm exceeds %.1f cm" % (L["H"], FI.MAX_HEIGHT_CM))
    fig = FI.new_figure("full", L["H"])
    P = Painter(fig, L["H"])
    ax = P.ax
    cw, ys = L["cw"], row_centres(rows, L)
    # ---- header: statistic groups, spanners, scope chips and names
    y_h1 = L["H"] - TOP_CM - 0.26                  # baseline of the top header line
    y_hb = y_h1 - (L["n_head"] - 1) * HEAD_LINE    # baseline of the bottom header line (every group ends on it)
    y_span = y_hb - SPAN_GAP
    y_chip0 = L["y_mtop"] + CHIP_GAP
    for gi, g in enumerate(groups):
        gx0 = L["col_x"][(gi, 0)]
        gx1 = gx0 + 5 * cw
        n = len(g["head"])
        for j, line in enumerate(g["head"]):          # bottom-aligned: the last line on y_hb
            P.runs((gx0 + gx1) / 2.0, y_hb + (n - 1 - j) * HEAD_LINE, line, FS_ROW, ha="center")
        ax.plot([gx0 + 0.03, gx1 - 0.03], [y_span, y_span], color=SPAN_COLOUR, lw=0.5, solid_capstyle="butt", zorder=3)
        for si, (sk, sname) in enumerate(SCOPES):
            xc = L["col_x"][(gi, si)] + cw / 2.0
            chip = min(CHIP_CM, cw - 0.08)
            face = "white" if sk == "national" else FI.sea_colour(sk)
            ax.add_patch(Rectangle((xc - chip / 2.0, y_chip0), chip, chip, facecolor=face, edgecolor=SPAN_COLOUR if sk == "national" else face,
                                   lw=0.5, zorder=3))
            ax.text(xc, y_chip0 + chip + CHIP_GAP, sname, rotation=90, ha="center", va="bottom", fontsize=FS_SMALL, color=INK, zorder=5,
                    rotation_mode="default")
    # left headers
    y_lh = L["y_mtop"] + LEFTHEAD_BASE
    ax.text(L["x_fac"], y_lh, "Factor", fontsize=FS_ROW, ha="left", va="baseline", color=INK)
    ax.text(L["x_id"], y_lh, "Configuration", fontsize=FS_ROW, ha="left", va="baseline", color=INK)
    ax.text(L["x_b1"], y_lh, "B", fontsize=FS_ROW, ha="right", va="baseline", color=INK)
    # ---- rows
    by_row = {}
    for c in cells:
        by_row.setdefault(c["ri"], []).append(c)
    # factor labels centred on their rows; separators in the gaps
    for f in facts["factors"]:
        rr = [r for r in rows if r["factor_drawn"] == f]
        yc = (ys[rr[0]["ri"]] + ys[rr[-1]["ri"]]) / 2.0
        lines = FACTOR_LINES.get(f, (f[:1].upper() + f[1:],))
        if len(lines) > len(rr):
            lines = (" ".join(lines),)
        n = len(lines)
        for j, line in enumerate(lines):
            yl = yc + ((n - 1) / 2.0 - j) * ROW_CM
            ax.text(L["x_fac"], P.baseline(yl, FS_ROW), line, fontsize=FS_ROW, ha="left", va="baseline", color=INK)
        if f != facts["factors"][0]:
            y_sep = ys[rr[0]["ri"]] + ROW_CM / 2.0 + FACTOR_GAP / 2.0
            ax.plot([L["x_fac"], L["x_m1"]], [y_sep, y_sep], color=SEP_COLOUR, lw=0.4, zorder=1.5, solid_capstyle="butt")
    for r in rows:
        yc = ys[r["ri"]]
        yb = P.baseline(yc, FS_ROW)
        P.runs(L["x_id"], yb, [(r["config_id"], "")] + ([] if r["paired"] else [("*", "")]), FS_ROW)
        P.runs(L["x_lev"], yb, r["level_runs"], FS_ROW)
        if r["B"] is not None:
            ax.text(L["x_b1"], yb, FI.fmt_thousands(r["B"]), fontsize=FS_ROW, ha="right", va="baseline", color=INK)
        y0 = yc - ROW_CM / 2.0
        if r["state"] == "absent":
            ax.text((L["x_m0"] + L["x_m1"]) / 2.0, P.baseline(yc, FS_SMALL), r["text"], fontsize=FS_SMALL, ha="center", va="baseline",
                    color=GREY_TEXT, zorder=5, gid=GID_ABSENT)
            continue
        for c in by_row.get(r["ri"], []):
            draw_cell(P, L["col_x"][(c["group_index"], c["scope_index"])], y0, cw, ROW_CM, c)
    # ---- key in the top-left corner: title, colour classes and tick labels, then markers and cell states in two columns of three
    K = L["corner"]
    x = X_LEFT
    ax.text(x, K["y_title_base"], KEY_TITLE, fontsize=FS_SMALL, ha="left", va="baseline", color=INK)
    yb0 = K["y_row"][1] - BAR_H / 2.0             # bar centred on key row 1
    yb_top = yb0 + BAR_H
    bx = x + BAR_TRI_W
    ax.add_patch(Polygon([[x, yb0 + BAR_H / 2.0], [bx, yb0], [bx, yb_top]], closed=True, facecolor=BIN_COLOURS[0], edgecolor="none",
                         zorder=2))
    for k in range(1, 6):
        ax.add_patch(Rectangle((bx + (k - 1) * BAR_BIN_W, yb0), BAR_BIN_W, BAR_H, facecolor=BIN_COLOURS[k], edgecolor="none", zorder=2))
    bx1 = bx + 5 * BAR_BIN_W
    ax.add_patch(Polygon([[bx1, yb0], [bx1 + BAR_TRI_W, yb0 + BAR_H / 2.0], [bx1, yb_top]], closed=True, facecolor=BIN_COLOURS[6],
                         edgecolor="none", zorder=2))
    ax.add_patch(Polygon([[x, yb0 + BAR_H / 2.0], [bx, yb0], [bx1, yb0], [bx1 + BAR_TRI_W, yb0 + BAR_H / 2.0], [bx1, yb_top],
                          [bx, yb_top]], closed=True, facecolor="none", edgecolor=SPAN_COLOUR, lw=0.5, zorder=3))
    tick_lab = ("\u22122", "\u22121", "\u22120.5", "0.5", "1", "2")
    y_tl = P.baseline(K["y_row"][2], FS_SMALL) + 0.02
    for k, lab in enumerate(tick_lab):
        tx = bx + k * BAR_BIN_W
        ax.plot([tx, tx], [yb0 - 0.05, yb0], color=SPAN_COLOUR, lw=0.5, zorder=3, solid_capstyle="butt")
        ax.text(tx, y_tl, lab, fontsize=FS_SMALL, ha="center", va="baseline", color=INK)
    assert abs((bx1 + BAR_TRI_W) - K["bar_right"]) < 1e-9
    # entries: two columns of three rows below the colour classes
    for ci, col in enumerate(KEY_ENTRIES):
        ex = K["x_col"][ci]
        for rj, (state, runs) in enumerate(col):
            yc = K["y_row"][3 + rj]
            if state in ("material", "interval", "no_value", "not_computed"):
                sw = key_swatch(P, ex, yc, state)
                P.runs(ex + sw + SWATCH_TEXT_GAP, P.baseline(yc, FS_SMALL), runs, FS_SMALL)
            else:
                P.runs(ex, P.baseline(yc, FS_SMALL), runs, FS_SMALL, color=GREY_TEXT if state == "absent" else INK)
    # ---- definitions below the matrix
    yl = L["y_mbot"] - PAR_GAP                    # centre of the first definition line
    for pi, para in enumerate(L["paras"]):
        if pi:
            yl -= PAR_BREAK
        for line in para:
            P.runs(X_LEFT, P.baseline(yl, FS_SMALL), line, FS_SMALL)
            yl -= PAR_LINE
    FI.outer_frame(fig)
    wm = None
    if synthetic:
        wm = add_watermarks(P, L)
        log("watermark %r over the matrix in %d bands: %.1f pt at %s degrees" % (
            WATERMARK, len(wm[0]), wm[1], ", ".join("%.1f" % a for a in wm[2])))
    P.M.close()
    return fig, P, L, ys, wm


# ------------------------------------------------------------------------------------------------ checks
def assert_no_text_overlap(fig, log, pad_px=1.0):
    """No two drawn texts overlap; the watermark is left out (it lies over the matrix by design) and the runs of one rich text abut
    by construction (one gid)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    items = []
    for t in MH.live_texts(fig):
        if t.get_gid() == GID_WATERMARK:
            continue
        items.append((t.get_text().replace("\n", " "), t.get_window_extent(ren), t.get_gid() or ""))
    bad = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            if items[i][2] and items[i][2] == items[j][2] and items[i][2].startswith(GID_RICH):
                continue
            a, b = items[i][1], items[j][1]
            if a.x0 < b.x1 + pad_px and b.x0 < a.x1 + pad_px and a.y0 < b.y1 + pad_px and b.y0 < a.y1 + pad_px:
                bad.append((items[i][0], items[j][0]))
    log("text overlap test: %d texts, %d overlapping pairs%s" % (len(items), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("overlapping texts: %s" % bad[:8])
    return dict(n_texts=len(items), n_overlaps=0, ok=True)


def assert_texts_clear_of_cells(fig, P, L, log, pad_px=0.5):
    """Texts other than the absent-row texts and the watermark stay outside the matrix area (headers, labels, key)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    (px0, py0), (px1, py1) = P.ax.transData.transform((L["x_m0"], L["y_mbot"])), P.ax.transData.transform((L["x_m1"], L["y_mtop"]))
    bad = []
    for t in MH.live_texts(fig):
        if t.get_gid() in (GID_WATERMARK, GID_ABSENT):
            continue
        e = t.get_window_extent(ren)
        if e.x0 < px1 - pad_px and px0 < e.x1 - pad_px and e.y0 < py1 - pad_px and py0 < e.y1 - pad_px:
            bad.append(t.get_text())
    log("texts clear of the matrix cells: %s" % ("ok" if not bad else bad[:6]))
    if bad:
        raise AssertionError("text inside the matrix: %s" % bad[:6])
    return dict(ok=True)


def watermark_check(fig, P, L, rows, ys, log):
    """Synthetic mode: one watermark per band of watermark_bands, each reading WATERMARK and inside its band (so inside the matrix);
    every run of consecutive rows with values has at least one row centre inside the extent of a watermark."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    bands = watermark_bands(L)
    w = [t for t in P.ax.texts if t.get_gid() == GID_WATERMARK]
    assert len(w) == len(bands), "watermarks %d, bands %d" % (len(w), len(bands))
    inv = P.ax.transData.inverted()
    ext = []
    for t, (x0, x1, y0, y1) in zip(w, bands):
        assert t.get_text().replace("\n", " ") == WATERMARK, "watermark text"
        e = t.get_window_extent(ren)
        (ex0, ey0), (ex1, ey1) = inv.transform((e.x0, e.y0)), inv.transform((e.x1, e.y1))
        assert ex0 >= x0 and ex1 <= x1 and ey0 >= y0 and ey1 <= y1, "watermark outside its band"
        ext.append((ey0, ey1))
    runs_, cur = [], []
    for r in rows:
        if r["state"] == "values":
            cur.append(r["ri"])
        elif cur:
            runs_.append(cur)
            cur = []
    if cur:
        runs_.append(cur)
    crossed = [any(any(a <= ys[ri] <= b for a, b in ext) for ri in run) for run in runs_]
    assert all(crossed), "a block of rows with values lies outside every watermark: %s" % [
        [r["config_id"] for r in rows if r["ri"] in run] for run, c in zip(runs_, crossed) if not c]
    n_under = sum(1 for r in rows if r["state"] == "values" and any(a <= ys[r["ri"]] <= b for a, b in ext))
    n_val = sum(1 for r in rows if r["state"] == "values")
    log("watermark check: %d watermarks, one per band, each inside its band, %.1f pt; %d blocks of rows with values all crossed; %d of "
        "%d rows with values inside a watermark extent: ok" % (len(w), w[0].get_fontsize(), len(runs_), n_under, n_val))
    return dict(ok=True, n_watermarks=len(w), size_pt=w[0].get_fontsize(), value_blocks_crossed=len(runs_), value_rows_under=n_under,
                value_rows=n_val)


def assert_reader_text(fig, log):
    """No drawn text cites the design spec or uses a pipeline name (FORBIDDEN_DRAWN)."""
    bad = [t.get_text() for t in MH.live_texts(fig) if FORBIDDEN_DRAWN.search(t.get_text())]
    log("reader text check (no 'spec', p2_config, B_used, B_common, table names or P3 run in drawn text): %s" % ("ok" if not bad else bad))
    if bad:
        raise AssertionError("drawn text cites the spec or a pipeline name: %s" % bad[:6])
    return dict(ok=True)


# ------------------------------------------------------------------------------------------------ values table
DEFINITIONS = {
    "row_index": "row of the matrix from the top (0 = S01); rows follow p2lib.runner.sensitivity_grid grouped by factor",
    "config_id": "configuration of the sensitivity grid (spec 4.8; code p2lib.runner.sensitivity_grid)",
    "factor": "factor of the grid (code label)",
    "factor_drawn": "factor group drawn (the code factors 'sea labels' and 'Marmara' form the one group 'sea labels', drawn 'Sea labels "
                    "and Marmara', as the one row of spec 4.8)",
    "level": "level of the grid (code label; the figure may show a shorter label)",
    "level_drawn": "level label drawn in the figure", "phase": "phase of the configuration in the code (P2, P3, P2P3, H4b, derived)",
    "row_state": "values (at least one statistic group has rows) or absent (no row of the configuration in the table)",
    "row_text": "grey text drawn across the matrix for an absent row (reader wording; a skipped configuration keeps the table reason "
                "in row_reason_table)",
    "row_reason_table": "rule text of the skipped row of the table (statistic 'all', scope 'all'), empty otherwise",
    "row_reason_key": "why an absent row has no cells (v3): skipped (skip row of the table), H4b, headline_ht, p3_pending (before P3), "
                      "switch_unavailable (p2lib.runner.switch_available false: no data set registered), p3_not_requested (a P3 "
                      "configuration not in meta p3_sensitivities.requested of the input), derived_no_value (an amplification-pair "
                      "row of the derived loop of driver 80 absent while another row of that loop is present: no scope with a mouth "
                      "free of the extrapolation flag), derived_headline_flagged (v4: counted in the jrp table, the level is "
                      "evaluated at the headline rivers only and all of them carry the extrapolation flag), synthetic, missing",
    "row_reason_evidence": "code, meta or jrp table evidence behind row_reason_key (v3, v4), empty for the other keys",
    "B_row": "B drawn in the left column: B_used of the P2 rows drawn (the BOOT count of the configuration run; a rerun row replaces "
             "its screen row), else of the P3 rows; v4: for the derived rows of the S00 run (S32, S33, S34) the replicates behind their "
             "interval instead (B_row_source); the replicates behind each interval are B_interval",
    "B_row_table": "v4, derived rows only: B_used of the table (driver 80 writes min(B_secondary, BOOT) for every derived row), replaced "
                   "in the drawing by B_row",
    "B_row_source": "v4, derived rows only: where B_row comes from (meta B_counts_applied and levers_applied of the jrp table)",
    "B_interval": "v4: bootstrap replicates with a value behind the interval of the cell: B_common, except the (Q, S) pair of S32, "
                  "computed only in replicates b < B_secondary (B_common counts the replicate array length, NaN replicates included)",
    "n_mouths_primary": "v4, median_A_null cells: mouths behind the S00 median of the scope (jrp table: primary pair, sample combined, "
                        "1-year level, A_null finite and above 0, extrapolation_flag 0; the rule of driver 80 median_logA)",
    "n_mouths_sensitivity": "v4, median_A_null cells of the derived rows (S32, S33, S34): mouths behind the median of the configuration, "
                            "counted in the same way at its pair and level; empty for S10, S11, S29 and S30, whose own runs write no "
                            "mouth-level table",
    "paired": "1 when the configuration has the primary window and resampling unit (p2lib.runner.PRIMARY; the code pairs the bootstrap "
              "replicates), 0 otherwise (unpaired interval, asterisk after the id)",
    "group": "statistic of column 'statistic' of p2_sensitivity_v1.csv: pooled_E (against the N1-kind null), pooled_E_storm (against "
             "the N3-kind null), pooled_tau_adj, bh_share_N1, bh_share_N3, median_A_null (P3)",
    "scope": "scope of the table (Black Sea, Marmara, Aegean, Mediterranean, national); scope_display the house name drawn (national "
             "drawn as 'All seas', last, as in Tables 2 and 3)",
    "cell_state": "computed (a number), no_value (group computed but no row or number for the scope), not_computed (no row of the "
                  "group for the configuration)",
    "primary": "sea summary of S00 (column primary)", "sensitivity": "sea summary of the configuration (column sensitivity)",
    "diff": "sensitivity minus primary, linear (column diff)",
    "diff_lo": "lower bound of the 90 % water-year bootstrap interval (column diff_lo); of log(sensitivity / primary) for pooled_E, "
               "pooled_E_storm and median_A_null (diff_scale log ratio), of the difference for pooled_tau_adj, empty for the shares",
    "diff_hi": "upper bound, as diff_lo",
    "threshold": "materiality threshold of spec 4.8 in the units of diff: 0.20 |primary| (ratio statistics), 0.05 (adjusted tau), "
                 "0.10 (shares; the code adds a tolerance of 1e-9)",
    "x": "drawn quantity: diff / threshold (change against S00 as a multiple of the threshold)",
    "colour_class": "0 to 6: x < -2, -2 to -1, -1 to -0.5, |x| <= 0.5, 0.5 to 1, 1 to 2, x > 2 (upper bounds inclusive in |x|)",
    "colour_hex": "fill of the cell (Scientific colour map vik, 7 classes)",
    "excludes_zero": "1 when diff_lo > 0 or diff_hi < 0 (not defined for the shares)",
    "exceeds_threshold": "1 when |diff| > threshold",
    "material_table": "column material of the table", "material_recomputed": "the rule of spec 4.8 recomputed here (must equal)",
    "marker": "material (black dot), interval (open ring: interval excludes 0, change within the threshold) or none",
    "rerun": "rerun flag of the row drawn (1: full-B rerun replacing the screen)",
    "B_used": "column B_used of the row drawn (BOOT count of the configuration run)",
    "B_common": "column B_common of the row drawn: bootstrap replicates behind the interval, common to S00 and the configuration "
                "(min of the two replicate arrays; pooled adjusted tau uses at most B_secondary replicates; empty for the shares, which "
                "have no interval)",
    "null_kind": "null family of the row (N1, N2, N3, N3b; empty for tau and median_A_null)",
    "n3_variant": "N3 reading of the configuration (per_replicate, per_water_year for S42)", "rule": "rule text of the table",
    "source": "p2 (driver 79 rows) or p3 (driver 80 median_A_null rows)", "col_index": "column of the matrix from the left (0 based)",
    "x_cm, y_cm": "lower left corner of the cell in the figure (cm from the lower left corner)"}


def values_table(rows, groups, cells, L, ys):
    out = []
    cmap = {c["ri"]: [] for c in cells}
    for c in cells:
        cmap[c["ri"]].append(c)
    for r in rows:
        base = dict(row_index=r["ri"], config_id=r["config_id"], factor=r["factor"], factor_drawn=r["factor_drawn"], level=r["level"],
                    level_drawn="".join(s for s, _ in r["level_runs"]), phase=r["phase"], row_state=r["state"], row_text=r["text"],
                    row_reason_table=r.get("reason_table", ""), row_reason_key=r.get("text_key", ""),
                    row_reason_evidence=r.get("reason_evidence", ""), B_row=r["B"] if r["B"] is not None else np.nan,
                    B_row_table=r.get("B_table", np.nan), B_row_source=r.get("B_source", ""), paired=int(r["paired"]))
        if r["state"] == "absent":
            out.append(dict(base, group="", scope="", scope_display="", cell_state="absent", y_cm=round(ys[r["ri"]] - ROW_CM / 2.0, 4)))
            continue
        for c in cmap.get(r["ri"], []):
            x_cm = L["col_x"][(c["group_index"], c["scope_index"])]
            rec = dict(base, group=c["group"], scope=c["scope"], scope_display=c["scope_display"], cell_state=c["state"],
                       col_index=c["group_index"] * 5 + c["scope_index"], x_cm=round(x_cm, 4), y_cm=round(ys[r["ri"]] - ROW_CM / 2.0, 4),
                       n_mouths_primary=c["n_mouths_primary"], n_mouths_sensitivity=c["n_mouths_sensitivity"])
            if c["state"] == "computed":
                rec.update(primary=c["primary"], sensitivity=c["sensitivity"], diff=c["diff"], diff_lo=c["diff_lo"], diff_hi=c["diff_hi"],
                           diff_scale=c["diff_scale"], threshold=c["threshold"], x=c["x"], colour_class=c["bin"],
                           colour_hex=BIN_COLOURS[c["bin"]], excludes_zero=int(c["excludes_zero"]), exceeds_threshold=int(c["exceeds"]),
                           material_table=c["material_table"], material_recomputed=int(c["material"]), marker=c["marker"] or "none",
                           rerun=c["rerun"], B_used=c["B_used"], B_common=c["B_common"], B_interval=c["B_interval"],
                           null_kind=c["null_kind"], n3_variant=c["n3_variant"], rule=c["rule"], source=c["source"])
            out.append(rec)
    cols = ["row_index", "config_id", "factor", "factor_drawn", "level", "level_drawn", "phase", "row_state", "row_text",
            "row_reason_table", "row_reason_key", "row_reason_evidence", "B_row", "B_row_table", "B_row_source", "paired", "group",
            "scope", "scope_display", "cell_state", "col_index", "x_cm", "y_cm", "primary",
            "sensitivity", "diff", "diff_lo", "diff_hi", "diff_scale", "threshold", "x", "colour_class", "colour_hex", "excludes_zero",
            "exceeds_threshold", "material_table", "material_recomputed", "marker", "rerun", "B_used", "B_common", "B_interval",
            "n_mouths_primary", "n_mouths_sensitivity", "null_kind", "n3_variant", "source", "rule"]
    df = pd.DataFrame(out)
    for c in cols:
        if c not in df.columns:
            df[c] = np.nan
    for c in ("B_row", "B_row_table", "paired", "col_index", "colour_class", "excludes_zero", "exceeds_threshold", "material_table",
              "material_recomputed", "rerun", "B_used", "B_common", "B_interval", "n_mouths_primary", "n_mouths_sensitivity"):
        df[c] = pd.to_numeric(df[c], errors="coerce").round().astype("Int64")
    return df[cols]


# ------------------------------------------------------------------------------------------------ notes with the checker tally
TALLY_MARK = "IJCTALLYPLACEHOLDER"
STYLE_WIDTHS_OLD = "(template widths 8.3 and 12 and 17 cm)"
STYLE_WIDTHS_NEW = "(IJC widths 8.3 and 17 cm, provisional, spec r9 retarget section, consequence 2; the style layer also accepts 12 cm)"


def write_notes_checked(rec, drawn, log, report, synthetic, scratch, run_checker=True, **kw):
    """p2_figstyle_ijc.write_notes rendered first to a scratch copy (p2_config.TOOL_CACHE_ROOT, outside the workspace); the PNG size
    gets thousands separators and the style line the IJC widths; with run_checker the IJC file checks run on the PNG, the PDF and a
    draft of the notes, the tally replaces the placeholder, the final notes are written once (mode 'x') and the checks run again on
    the delivered files, writing the report; the counts must equal the tally. Returns (notes path, summary or None, report or None)."""
    final = guard_out(rec["notes"], synthetic, scratch)
    if os.path.exists(final):
        raise FileExistsError("never overwrite: %s" % final)
    stamp = time.strftime("%Y%m%d%H%M%S")
    tmp_dir = C.TOOL_CACHE_ROOT + "/ijc_figS03_notes_render/" + stamp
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
    assert txt.count(TALLY_MARK) == (1 if run_checker else 0), "tally placeholder count"
    s0 = None
    if run_checker:
        draft = "%s/draft/%s" % (tmp_dir, base)
        with open(draft, "x", encoding="utf-8") as f:
            f.write(txt)
        _, _, s0 = FI.check_files([rec["png"], rec["pdf"], draft], write=False)
        tally = "%d fail, %d warn, %d pass, %d info" % (s0["fail"], s0["warn"], s0["pass"], s0["info"])
        log("IJC file checks of PNG, PDF and the draft notes: %s%s" % (tally, ("; warn: %s" % s0["warn_rows"][:4]) if s0["warn_rows"] else ""))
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
    got = tuple(s1[k] for k in ("fail", "warn", "pass", "info"))
    want = tuple(s0[k] for k in ("fail", "warn", "pass", "info"))
    assert got == want, "IJC checker tally of the delivered files %s differs from the tally in the notes %s" % (got, want)
    log("IJC file checks of the delivered PNG, PDF and notes: %s (same as the notes); report %s" % (tally, path))
    if s1["fail"]:
        raise AssertionError("IJC file checks failed on the delivered files: %s" % s1["fail_rows"][:6])
    return final, s1, str(path).replace("\\", "/")


# ------------------------------------------------------------------------------------------------ main
def parse(argv):
    ap = argparse.ArgumentParser(description="this study, IJC Supplementary Figure S3: robustness matrix of the sensitivity grid (spec 4.8)")
    ap.add_argument("--root", default=None, help="real mode: folder of p2_sensitivity_v1*.csv (default tables)")
    ap.add_argument("--synthetic", action="store_true", help="read the synthetic bench table and write only a watermarked preview")
    ap.add_argument("--with-p3", action="store_true", help="synthetic only: append the median_A_null rows of the P3 bench (layout test)")
    ap.add_argument("--scratch", action="store_true", help="synthetic only: write to the scratch folder (development)")
    ap.add_argument("--no-checker", action="store_true", help="skip the IJC file checker on the delivered files")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse(sys.argv[1:] if argv is None else argv)
    T0 = time.time()
    synthetic = bool(args.synthetic)
    buffered = []

    def pre(msg):
        buffered.append("[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg))

    pre("=== %s %s (%s)" % (SCRIPT, SCRIPT_VERSION, " ".join(sys.argv[1:] if argv is None else argv)))
    try:
        if args.scratch and not synthetic:
            raise Refused("--scratch applies to the synthetic mode only")
        inp = read_inputs(args)
    except Refused as exc:
        for line in buffered:
            print(line, file=sys.stderr, flush=True)
        print("refused (exit 2, nothing written): %s" % exc, file=sys.stderr, flush=True)
        return 2
    # ---------------------------------------------------------------- outputs (from here on files are written)
    if synthetic:
        name = NAME_SYN_P3 if args.with_p3 else NAME_SYN
        out_dir = C.TOOL_CACHE_ROOT + "/ijc_figS03_dev" if args.scratch else PREVIEW_DIR
        figures_dir = tables_dir = out_dir
        os.makedirs(out_dir, exist_ok=True)
        log_path = guard_out(out_dir + "/%s_%s.log" % (LOGSTEM, SYN_TAG), True, args.scratch)
        log = C.logger(log_path)
    else:
        name = NAME_REAL
        FI.ensure_dirs()
        figures_dir, tables_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        log_path = guard_out(C.LOGS + "/%s.log" % LOGSTEM, False)
        log = FI.logger(LOGSTEM)
    for line in buffered:
        log(line.split("] ", 1)[1])
    log("mode %s; input %s (%s)" % ("SYNTHETIC preview" if synthetic else "real", ", ".join(inp["paths"]), inp["kind"]))
    if inp.get("jrp"):
        jm = inp["jrp"]["meta"]
        log("jrp table %s (%s rows; written by %s on %s; admitted by the process-local input guard for the mouth counts behind the "
            "median A_null values)" % (inp["jrp"]["path"], FI.fmt_thousands(len(inp["jrp"]["df"])), jm.get("version"), jm.get("created")))
    R, I, routed = import_library(log)
    log("p2lib imported (%s; %s), %d log lines routed to this log" % (
        getattr(R, "VERSION", "runner"), getattr(I, "VERSION", "inference"), len(routed)))
    k = FI.next_version(name, figures_dir=figures_dir)
    log("figure version v%d (first free) of %s in %s" % (k, name, figures_dir))

    rows, groups, cells, facts = build_cells(inp, R, I, synthetic, log)
    n_state = {s: sum(1 for c in cells if c["state"] == s) for s in ("computed", "no_value", "not_computed")}
    log("rows %d (with values %d, absent %d); groups %s; cells %s" % (
        len(rows), sum(r["state"] == "values" for r in rows), sum(r["state"] == "absent" for r in rows), [g["key"] for g in groups], n_state))

    master = inp["master"]
    log("outlet master %s: %d rows, set A %d mouths, of which %d with a GloFAS v4 cell (S03 and S04 mouth set)" % (
        master["path"], master["n_rows"], master["n_set_a"], master["n_glofas_set_a"]))
    fig, P, L, ys, wm = draw(rows, groups, cells, facts, synthetic, log, master)
    K = L["corner"]
    log("layout: figure 17.00 x %.2f cm; left columns factor %.2f, id %.2f, level %.2f, B %.2f cm; matrix x %.2f to %.2f cm, column "
        "%.3f cm, %d groups; rows %d at %.2f cm with %d factor gaps of %.2f cm; header %.2f cm; corner key %.2f cm wide (clear by "
        "%.2f cm of the first scope column, %.2f cm above the left headers); definitions below the matrix %.2f cm (%d lines)" % (
            L["H"], L["fac_w"], L["id_w"], L["lev_w"], L["b_w"], L["x_m0"], L["x_m1"], L["cw"], len(groups), len(rows), ROW_CM,
            len(facts["factors"]) - 1, FACTOR_GAP, L["head_h"], K["right"] - X_LEFT, K["clear_right"], K["clear_below"], L["key_h"],
            L["n_par_lines"]))
    hf_min = min(L["head_fit"], key=lambda t: t[2])
    log("group headers: %d lines bottom-aligned at %.2f cm pitch; group width %.3f cm; widest line %r %.3f cm, %.3f cm inside the "
        "group less %.2f cm" % (L["n_head"], HEAD_LINE, 5 * L["cw"], hf_min[0], hf_min[1], hf_min[2], HEAD_FIT_PAD))
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = assert_no_text_overlap(fig, log)
    clear = assert_texts_clear_of_cells(fig, P, L, log)
    reader = assert_reader_text(fig, log)
    wmc = watermark_check(fig, P, L, rows, ys, log) if synthetic else None

    df_vals = values_table(rows, groups, cells, L, ys)
    comp_b = [c for c in cells if c["state"] == "computed"]
    b_common = {}
    for g in groups:
        v = sorted({int(c["B_common"]) for c in comp_b if c["group"] == g["key"] and np.isfinite(c["B_common"])})
        b_common[g["key"]] = v
    log("B_common per statistic group (replicates behind the intervals): %s" % b_common)
    scope = ("robustness matrix of the sensitivity grid of spec 4.8: every drawn cell (configuration x statistic x scope) with the "
             "table numbers, the drawn quantity x = change against S00 / materiality threshold, its colour class, the recomputed verdict "
             "and the marker; absent rows with their grey text")
    gate = ("SYNTHETIC TEST DATA: bench tables of %s%s, layout preview only, no result of the real series" % (
        BENCH_P2_RUN, (" and %s" % BENCH_P3_RUN) if args.with_p3 else "") if synthetic else
        "real P2 sensitivity table of driver 79%s (after the real P2 run)" % (" completed by driver 80 (P3)" if facts["has_p3"] else ""))
    extra_meta = dict(spec="design_spec_paper2_2026-09-11_r10.md: retarget section, page decision, 4.2, 4.3, 4.6, 4.8, 4.9, 6",
                      gate=gate, synthetic=synthetic, input_kind=inp["kind"],
                      thresholds=dict(ratio=I.MATERIALITY["ratio"], tau=I.MATERIALITY["tau"], share=I.MATERIALITY["share"],
                                      share_tolerance=I.SHARE_TOL, band_level=I.BAND_LEVEL),
                      colour_classes=dict(edges=list(BIN_EDGES), colours=BIN_COLOURS, labels=list(BIN_LABELS), colormap=CMAP_NAME),
                      groups_drawn=[g["key"] for g in groups], scopes=SCOPE_KEYS, rows=[r["config_id"] for r in rows],
                      input_metas=[dict(path=p, script=m.get("script"), version=m.get("version"), created=m.get("created"),
                                        synthetic_input=m.get("synthetic_input"), sensitivity_rows_complete=m.get("sensitivity_rows_complete"),
                                        configs_included=m.get("configs_included"), n_rows=m.get("n_rows"))
                                   for p, m in zip(inp["paths"], inp["metas"])],
                      outlet_master=dict(path=master["path"], n_set_a=master["n_set_a"], n_glofas_set_a=master["n_glofas_set_a"],
                                         use="S03 and S04 level labels and the key sentence on their mouth set against S00"),
                      b_common_by_group=b_common, factor_groups_drawn=facts["factors"],
                      scope_order_drawn=[n for _, n in SCOPES],
                      script_version=SCRIPT_VERSION)
    J = facts.get("jrp")
    if J is not None:
        # v4: mouth counts behind the median A_null values, the common-mouth-set comparison and the replicates of the derived rows
        extra_meta["median_A_null_mouths"] = dict(
            source=J["path"], rule="driver 80 median_logA: pair, sample %s, level, A_null finite and above 0, extrapolation_flag 0" % JRP_SAMPLE,
            rows={cid: dict(pair=J["spec"][cid][0], level=J["spec"][cid][1],
                            scopes={sk: dict(mouths_with_row=v["n_rows"], mouths_used=v["n_used"], headline_rivers=v["n_headline"],
                                             median=(round(v["median"], 6) if np.isfinite(v["median"]) else None))
                                    for sk, v in J["counts"][cid].items()}) for cid in J["counts"]},
            common_mouth_set={cid: ({k_: (round(v_, 6) if isinstance(v_, float) else v_) for k_, v_ in cm.items()} if cm else None)
                              for cid, cm in J["common"].items()},
            values_checked=facts["n_med_checked"])
        extra_meta["derived_row_replicates"] = dict(B_boot=J["B_boot"], B_secondary=J["B_sec"], lever_p3_qs_b199=J["qs_lever"],
                                                    B_used_written=J["B_used_expected"],
                                                    drawn={cid: dict(B=b_, source=s_) for cid, (b_, s_) in J["B_eff"].items()})
    in_keys = ["sensitivity_table"] if len(inp["paths"]) == 1 else ["sensitivity_table_p2", "sensitivity_table_p3"]
    in_files = dict(zip(in_keys, inp["paths"]))
    in_files["outlet_master"] = master["path"]
    jrp_allowed = []
    if inp.get("jrp"):
        in_files["jrp_table"] = inp["jrp"]["path"]
        jrp_allowed = [inp["jrp"]["path"], inp["jrp"]["meta_path"]]
    with p3_inputs_allowed(jrp_allowed):
        vals_rec = FI.write_values(df_vals, name, k, SCRIPT, scope, DEFINITIONS, in_files, tables_dir=tables_dir, extra=extra_meta)
    guard_out(vals_rec["csv"], synthetic, args.scratch)
    guard_out(vals_rec["meta"], synthetic, args.scratch)
    log("values table %s (%s rows)" % (vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"])))

    md = dict(Author="Anonymous")
    if synthetic:
        md["Subject"] = "SYNTHETIC TEST DATA: layout preview of this study Supplementary Figure S3 for the %s" % FI.JOURNAL
    for ext in ("png", "pdf", "notes"):
        guard_out("%s/%s_v%d.%s" % (figures_dir, name, k, "md" if ext == "notes" else ext), synthetic, args.scratch)
    rec = FI.save_figure(fig, name, figures_dir=figures_dir, log=log, expect_width_cm="full", metadata=md)
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)
    for key in ("png", "pdf", "notes"):
        rec[key] = guard_out(str(rec[key]).replace("\\", "/"), synthetic, args.scratch)

    # ---------------------------------------------------------------- notes (facts only)
    comp = [c for c in cells if c["state"] == "computed"]
    n_mat = sum(1 for c in comp if c["marker"] == "material")
    n_int = sum(1 for c in comp if c["marker"] == "interval")
    n_bins = {BIN_LABELS[b]: sum(1 for c in comp if c["bin"] == b) for b in range(7)}
    with_vals = [r["config_id"] for r in rows if r["state"] == "values"]
    absent = [(r["config_id"], r["text"]) for r in rows if r["state"] == "absent"]
    reruns = [r["config_id"] for r in rows if r["rerun_used"]]
    unpaired = [r["config_id"] for r in rows if not r["paired"]]
    drawn = []
    if synthetic:
        drawn.append("SYNTHETIC TEST DATA, LAYOUT PREVIEW: the numbers come from the synthetic bench %s%s, not from the real series; "
                     "the watermark '%s' is drawn diagonally over the matrix once in each of %d equal horizontal bands (bold, grey %s "
                     "at %.0f %% opacity, %.1f pt, %s degrees), so it also crosses the filled rows near the top" % (
                         BENCH_P2_RUN, (" and %s" % BENCH_P3_RUN) if args.with_p3 else "", WATERMARK, len(wm[0]), COL_WM,
                         100 * WM_ALPHA, wm[1], ", ".join("%.1f" % a for a in wm[2])))
    drawn.append("one matrix at the full width: rows are the %d configurations S01 to S42 of p2lib.runner.sensitivity_grid in %d "
                 "factor groups (%s; the code factors 'sea labels' and 'Marmara' drawn as one group 'Sea labels and Marmara', as the one "
                 "row of spec 4.8), columns the statistic groups %s, each for the scopes %s (house names; scope colour chips above the "
                 "columns, All seas as an open chip, last, as in Tables 2 and 3)" % (
                     len(rows), len(facts["factors"]), ", ".join(facts["factors"]), ", ".join(g["name"] for g in groups),
                     ", ".join(n for _, n in SCOPES)))
    drawn.append("cell colour: x = change against S00 divided by the materiality threshold of spec 4.8 (p2lib.inference.MATERIALITY): "
                 "diff / (%.2f |primary|) for pooled E, pooled E_storm and median A_null (diff = sensitivity minus primary on the "
                 "linear scale, column diff), diff / %.2f for pooled adjusted tau, diff / %.2f for the BH-significant shares; seven "
                 "classes of vik (%s) with edges %s, upper bounds inclusive in |x|" % (
                     I.MATERIALITY["ratio"], I.MATERIALITY["tau"], I.MATERIALITY["share"], ", ".join(BIN_COLOURS),
                     ", ".join("%g" % e for e in BIN_EDGES)))
    drawn.append("markers: black dot with a white rim where the table verdict is material (column material; recomputed here from "
                 "diff, diff_lo, diff_hi and primary with the rule of spec 4.8 in %d cells, all equal); open ring with a white halo "
                 "where the 90 %% interval excludes 0 and the change stays within the threshold" % facts["n_checked"])
    drawn.append("a rerun row (rerun 1, full B) replaces the screen row of the same configuration, statistic and scope; rows drawn "
                 "from a rerun: %s" % (", ".join(reruns) if reruns else "none"))
    drawn.append("left columns: factor, configuration id (asterisk: unpaired interval, another window or resampling unit: %s), short "
                 "level label (code label in the values table; S03 and S04 read 'GloFAS v4 W1, %s mouths' and 'GloFAS v4 W2, %s "
                 "mouths', the set-A mouths with a GloFAS v4 cell in the outlet master %s), B = B_used of the rows drawn, the BOOT count "
                 "of the configuration run" % (", ".join(unpaired), FI.fmt_thousands(master["n_glofas_set_a"]),
                                                FI.fmt_thousands(master["n_glofas_set_a"]), master["path"]))
    drawn.append("replicates behind the intervals (column B_common, kept per cell in the values table): %s; B_common is the minimum of "
                 "the S00 and configuration replicate arrays, pooled adjusted tau uses at most B_secondary replicates, and the BH "
                 "shares have no interval; the null means and the BH shares of a configuration use its own null count" % (
                     "; ".join("%s %s" % (g, ", ".join(FI.fmt_thousands(v) for v in b_common[g]) if b_common[g] else "none")
                               for g in b_common)))
    drawn.append("configurations with values: %s; absent rows with their grey text and reason key (values table columns "
                 "row_reason_key, row_reason_evidence): %s" % (
                     ", ".join(with_vals) if with_vals else "none",
                     "; ".join("%s '%s' (%s%s)" % (r["config_id"], r["text"], r.get("text_key", ""),
                                                   (": " + r["reason_evidence"]) if r.get("reason_evidence") else "")
                               for r in rows if r["state"] == "absent") if absent else "none"))
    drawn.append("cells: %s computed, %s no value (white with one grey diagonal), %s not computed (grey hatching); markers: %s material, "
                 "%s interval only; colour classes: %s" % (
                     FI.fmt_thousands(n_state["computed"]), FI.fmt_thousands(n_state["no_value"]), FI.fmt_thousands(n_state["not_computed"]),
                     n_mat, n_int, "; ".join("%s: %d" % kv for kv in n_bins.items())))
    if facts["has_p3"]:
        a_cells = [c for c in cells if c["group"] == "median_A_null"]
        a_rows = []
        for r in rows:
            rc = [c for c in a_cells if c["ri"] == r["ri"]]
            if rc and any(c["state"] != "not_computed" for c in rc):
                nv = [c["scope_display"] for c in rc if c["state"] == "no_value"]
                a_rows.append("%s (%d computed%s)" % (r["config_id"], sum(c["state"] == "computed" for c in rc),
                                                     ("; no value: " + ", ".join(nv)) if nv else ""))
        hatched_a = sorted({c["config_id"] for c in a_cells if c["state"] == "not_computed"}, key=lambda s: int(s[1:]))
        hatched_p2 = sorted({c["config_id"] for c in cells if c["group"] != "median_A_null" and c["state"] == "not_computed"},
                            key=lambda s: int(s[1:]))
        prim = {}
        for c in a_cells:
            if c["state"] == "computed" and np.isfinite(c["primary"]):
                prim.setdefault(c["scope_display"], set()).add(round(float(c["primary"]), 6))
        drawn.append("joint return period column group (median A_null, driver 80): drawn; median_A_null cells in the rows %s; the S00 "
                     "reference (column primary of these rows) is %s; the median A_null group is hatched (not computed) in the %d rows "
                     "with P2 values only (%s), and the five P2 groups are hatched in the rows with median A_null only (%s); P3 "
                     "sensitivities requested from driver 80: %s" % (
                         "; ".join(a_rows), "; ".join("%s %s" % (k_, ", ".join("%.3f" % v_ for v_ in sorted(v))) for k_, v in prim.items()),
                         len(hatched_a), ", ".join(hatched_a), ", ".join(hatched_p2) if hatched_p2 else "none",
                         ", ".join(facts["p3_requested"]) if facts.get("p3_requested") else "not recorded in the input meta"))
    else:
        drawn.append("joint return period column group (median A_null, driver 80): not drawn (no median_A_null row in the input; the "
                     "layout adds the group and narrows the columns when the complete table of driver 80 is read)")
    drawn.append("group headers (v3): up to three lines bottom-aligned on the spanner at %.2f cm pitch (%d lines here: Pooled / E / "
                 "(N1), Pooled / E_storm / (N3), Pooled / adjusted / tau, BH share / (N1), BH share / (N3)%s); group width %.3f cm; "
                 "the widest line, '%s' (%.3f cm), stays %.3f cm inside the group less %.2f cm" % (
                     HEAD_LINE, L["n_head"], ", Median / A_null" if facts["has_p3"] else "", 5 * L["cw"], hf_min[0], hf_min[1],
                     hf_min[2], HEAD_FIT_PAD))
    if facts.get("b_mixed"):
        drawn.append("B column: rows with P2 and median A_null cells draw the B of their P2 run; the key adds that their median A_null "
                     "comes from a run with another B: %s" % "; ".join("%s B = %s" % (c_, ", ".join(FI.fmt_thousands(b_) for b_ in bs_))
                                                                     for c_, bs_ in facts["b_mixed"]))
    if J is not None:
        # v4: mouths behind the median A_null values (counted in the jrp table), the common mouth set, the replicates of derived rows
        def _cnt(cid):
            cc = J["counts"][cid]
            return "%s at pair %s, level %s: %s" % (cid, J["spec"][cid][0], J["spec"][cid][1], ", ".join(
                "%s %s of %s" % (nm, FI.fmt_thousands(cc[sk]["n_used"]), FI.fmt_thousands(cc[sk]["n_rows"])) for sk, nm in SCOPES))
        drawn.append("mouths behind the median A_null values (v4; %s, sample %s, A_null finite and above 0, extrapolation_flag 0: the "
                     "rule of driver 80 median_logA; mouths used of mouths with a row): %s; the %s S00 references and derived values "
                     "recomputed from these mouths equal the sensitivity table; S10, S11, S29 and S30 take their medians over the "
                     "unflagged mouths of their own runs, which write no mouth-level table, so only their S00 side is counted; the key "
                     "states the counts of S00 and of the derived rows drawn (%s)" % (
                         J["path"], JRP_SAMPLE, "; ".join(_cnt(cid) for cid in J["counts"]), FI.fmt_thousands(facts["n_med_checked"]),
                         ", ".join(facts["jrp_key"]["derived_rows"]) or "none"))
        for cid, cm in J["common"].items():
            if cm is None:
                drawn.append("common mouth set of %s and S00: none (no mouth is free of the extrapolation flag on both sides)" % cid)
                continue
            vs_all = J["counts"][cid]["national"]["median"]
            drawn.append("%s against S00 on the common mouth set (v4; All seas, point values from the jrp table, no interval: the "
                         "replicates are in no table): %d mouths (%s) are free of the extrapolation flag on both sides; the S00 median over "
                         "them is %.4f, the %s median %.4f, a change of %.4f, %.2f times 20 %% of the common-set S00 median (%.2f times "
                         "the drawn threshold, 20 %% of the S00 median %.4f over %d mouths); the median of the per-mouth ratios is %.4f; "
                         "the drawn All seas cell compares %s over %d mouths with S00 over %d mouths" % (
                             cid, cm["n"], ", ".join("%s %d" % (FI.sea_display(s_), n_) for s_, n_ in sorted(cm["seas"].items())),
                             cm["primary"], cid, cm["sensitivity"], cm["diff"], cm["x_common"], cm["x_s00_threshold"],
                             J["counts"][PRIMARY_ID]["national"]["median"], J["counts"][PRIMARY_ID]["national"]["n_used"],
                             cm["median_ratio"], ("%.4f" % vs_all) if np.isfinite(vs_all) else "no value", cm["n_sensitivity"],
                             cm["n_primary"]))
        drawn.append("B column of the derived rows (v4): %s; driver 80 writes B_used %s for every derived row (min(B_secondary, BOOT)) "
                     "and B_common as the replicate array length, NaN replicates included; values table columns B_row_table, "
                     "B_row_source and B_interval" % (
                         "; ".join("%s %s (%s)" % (r["config_id"], FI.fmt_thousands(r["B"]), r["B_source"]) for r in rows
                                   if r.get("B_source")) or "no derived row with values", FI.fmt_thousands(J["B_used_expected"])))
    drawn.append("key in the empty corner above the left columns: title 'Change against S00 in multiples of the threshold', colour "
                 "classes with the tick labels %s, then the markers (Material; Interval excludes 0 only), the cell states (No value for "
                 "the scope; Statistic not computed; Grey text: no sea summary) and the unpaired asterisk; below the matrix two "
                 "definition paragraphs: the materiality threshold and rule, then S00 with the primary level of every factor, pooled "
                 "summaries and nulls, B, the asterisk and the mouth sets of S03 and S04 (%s of %s set-A mouths) against S00%s; no drawn "
                 "text cites the spec (checked)" % (
                     ", ".join(("−2", "−1", "−0.5", "0.5", "1", "2")).replace("−", "minus "),
                     FI.fmt_thousands(master["n_glofas_set_a"]), FI.fmt_thousands(master["n_set_a"]),
                     ("; v4: the B clause names the derived rows %s as coming from the S00 run (the (Q, S) pair in its first %s "
                      "replicates), and a last sentence gives the mouths behind the median A_null of S00 and of those rows" % (
                          _and(facts["jrp_key"]["derived_rows"]), _and(sorted({FI.fmt_thousands(b_) for b_ in facts["jrp_key"]["qs_B"].values()})) or "none"))
                     if (J is not None and facts["jrp_key"]["derived_rows"]) else ""))
    drawn.append("values table of every drawn cell and row text: %s (%s rows, SHA-256 %s) with meta %s" % (
        vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"]), vals_rec["sha256"][:16], vals_rec["meta"]))
    counts = dict(rows=len(rows), rows_with_values=len(with_vals), rows_absent=len(absent), factor_groups=len(facts["factors"]),
                  groups=len(groups), scopes=len(SCOPES), cells_computed=n_state["computed"], cells_no_value=n_state["no_value"],
                  cells_not_computed=n_state["not_computed"], cells_material=n_mat, cells_interval_only=n_int,
                  verdicts_checked=facts["n_checked"], set_a_mouths=master["n_set_a"], glofas_set_a_mouths=master["n_glofas_set_a"])
    counts = {k_: FI.fmt_thousands(v_) for k_, v_ in counts.items()}
    colours = {FI.sea_display(s): FI.sea_colour(s) for s in ("Black Sea", "Marmara", "Aegean", "Mediterranean")}
    if synthetic:
        report = guard_out(C.fresh(os.path.join(figures_dir, "p2_ijc_fig_checks_%s_v%d.csv" % (name, k))).replace("\\", "/"), True,
                           args.scratch)
    else:
        report = guard_out(C.fresh(os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (name, k))).replace("\\", "/"), False)
    at_save = rec["ijc_checks"]
    spec_code = ("(1) spec 4.8 names pooled log E, pooled adjusted tau, median log A_null and the BH-significant share; the code also "
                 "writes pooled E_storm and the BH share under the N3-kind null (driver 79 v4, V1), drawn here; (2) spec 4.8 asks for "
                 "a paired interval, the code pairs only configurations with the primary window and resampling unit and labels the "
                 "others unpaired (asterisk); (3) for the ratio statistics diff is linear and diff_lo, diff_hi bound log(sensitivity / "
                 "primary): the colour uses diff against 20 % of the primary ratio, the markers the log band; (4) S03 and S04 are "
                 "compared with S00 over all set-A mouths (member and mouth set change together; said in the key), and S14 and S31 "
                 "never get a row; (5) S41 changes the analysis only in the sea contrasts, but as a screened configuration its null "
                 "means and BH local p-values come from its own 199 replicates against 999 for S00 (primary seeds, paired_with), so its "
                 "row shows small Monte Carlo changes, not zeros (v1 of this figure said its sea summaries equal S00 by construction, "
                 "which was wrong); (6) the code factors 'sea labels' and 'Marmara' are one row of spec 4.8 and one group here; (7) "
                 "driver 80 takes each median A_null over the mouths without the extrapolation flag at its own pair and level, so the "
                 "derived rows S32 ((Q, S) pair) and S33 (2-year level) compare medians over other mouth sets than S00 (counts in the "
                 "key and above), and it writes B_used min(B_secondary, BOOT) for every derived row; the B column draws the replicates "
                 "behind their intervals")
    extra = dict(ijc_file_checks="PNG, PDF and this notes file: %s (code/88_p2_ijc_fig_checks.py through FI.check_files; report %s; run "
                                 "on a draft of this file that differs only in this count, then on the delivered files with the same "
                                 "counts); PNG and PDF only, at export: %d fail, %d warn, %d pass, %d info" % (
                                     TALLY_MARK if not args.no_checker else "not run (--no-checker)", report, at_save["fail"],
                                     at_save["warn"], at_save["pass"], at_save["info"]),
                 widths_ijc_cm="8.3 single column and 17.0 full width, provisional (spec r9, retarget section, consequence 2); not "
                               "the 12.0 cm width",
                 widths_status="provisional pending the author: 8.3 cm single column and 17.0 cm full width "
                               "(design_spec_paper2_2026-09-11_r9.md, section Layout revision, "
                               "consequence 2)",
                 mode="SYNTHETIC preview (layout only)" if synthetic else "real",
                 input_kind=inp["kind"], version_note=SCRIPT_VERSION, spec_and_code=spec_code,
                 layout_cm=("figure 17.00 x %.2f cm; matrix x %.2f to %.2f cm, column %.3f cm, group gap %.2f cm; rows %.2f cm, factor "
                            "gap %.2f cm (%d factor groups); header %.2f cm with the key in its left corner (%.2f cm wide, %.2f cm "
                            "clear of the first scope column, %.2f cm above the left headers); definitions below the matrix %.2f cm "
                            "(%d lines)" % (L["H"], L["x_m0"], L["x_m1"], L["cw"], GROUP_GAP, ROW_CM, FACTOR_GAP, len(facts["factors"]),
                                            L["head_h"], L["corner"]["right"] - X_LEFT, L["corner"]["clear_right"],
                                            L["corner"]["clear_below"], L["key_h"], L["n_par_lines"])),
                 frame_clearance=json.dumps(frame), text_overlaps=json.dumps(overlap), texts_clear_of_matrix=json.dumps(clear),
                 reader_text=json.dumps(reader),
                 outlet_master=("%s: set A %s mouths, %s with a GloFAS v4 cell (S03 and S04 labels and key)" % (
                     master["path"], FI.fmt_thousands(master["n_set_a"]), FI.fmt_thousands(master["n_glofas_set_a"]))),
                 watermark=json.dumps(wmc) if wmc else "none (real mode)",
                 supplement_label="S3 (provisional: README_IJC_figures_v5.md section 3 leaves the supplementary labels open)",
                 runtime_s=round(time.time() - T0, 1))
    if args.no_checker:
        extra["ijc_file_checks"] = extra["ijc_file_checks"].replace(TALLY_MARK, "")
    data_files = inp["paths"] + [master["path"]] + ([inp["jrp"]["path"]] if inp.get("jrp") else [])
    with p3_inputs_allowed(jrp_allowed):
        notes, s_files, rep_path = write_notes_checked(
            rec, drawn, log, report, synthetic, args.scratch, run_checker=not args.no_checker, data_files=data_files,
            counts=counts,
            colours=colours, colormaps=[CMAP_NAME], layout_checks=None, script=SCRIPT, extra=extra, values=vals_rec)
    log("notes %s; PNG %s (%s x %s px), PDF %s (%s bytes), text %.1f to %.1f pt; %.1f s" % (
        notes, rec["png"], FI.fmt_thousands(rec["png_px"][0]), FI.fmt_thousands(rec["png_px"][1]), rec["pdf"],
        FI.fmt_thousands(rec["pdf_bytes"]), rec["fs_min_drawn"], rec["fs_max_drawn"], time.time() - T0))
    log("=== done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
