"""92_p2_ijc_fig13_validation.py  Figure 13 (provisional number) of this study (compound flood drivers at the river mouths of Türkiye)
for the paper: the P4 validation, drawn from the three P4 tables of the rerun of
25 September 2026 (script 81 v3, tables p2_val_*_v1_r2.csv; v1 to v8 read the _v1 tables of 24 September 2026).

Purpose
  One full-width figure (17.0 cm, provisional IJC width) with five boxed panels, drawn only from the P4 validation tables and the
  descriptive columns of the mouth and gauge lists; no P2 or P3 result is read (gate G2).
  (a) Consistency check (spec 5.2): hit rates of Q (MERRA-2 discharge), S (surge), TWLd and of the joint hits Q and S, Q and TWLd, for
      the episodes within 10 km (primary, grey bars) and 25 km (sensitivity, white bars) of a set A mouth, 2006 to 2023; the chance
      rate of a joint hit (1,000 random dates per episode, chance_rate of the summary rows) as a black tick on the joint bars; the 2007
      to 2015 split as open diamonds; the episode-permutation p of every joint rate beside its bar, written 'p ≤ 0.001' when p_perm is
      the floor 1 / (B + 1) of the test. Marginal hit rates are the episode means of hit_Q, hit_S and hit_TWLd of the episode rows;
      the joint rates drawn are asserted equal to the summary rows. The P4 tables hold the primary configuration S00 only, so the
      discharge member is MERRA-2 alone (ERA5 and GloFAS v4 rows are absent).
  (b) Surge skill at the GESLA gauges within 25 km of a set A mouth (spec 5.3): daily r and p95 hit rate as markers in the sea colour,
      the common days, the gauge peaks (the sample of each p95 hit rate) and the median peak lag of the GTSM surge behind the gauge
      (model day minus gauge day, the P4 column peak_timing_median_d) as text columns; the gauge without a daily residual series in W1
      is omitted and counted in the notes. The values drawn are those of the P4 table p2_val_surge_skill_v1_r2.csv. Since script 81 v3
      (25 September 2026) the runs declustering (r = 3; a missing gauge day is a non-exceedance day of the separation, code design 9.1),
      the ±1 d hit window and the ±3 d timing window count calendar days (gauge values on the full W1 day grid, model on every day);
      this script recomputes the three quantities from the same inputs under that rule and asserts that the table is reproduced
      exactly (not drawn). Ties of the model maximum with the model p95 (the GTSM surge is stored at 1 mm) count as hits under the rule
      'reaches' (>=) of script 81; the one hit that rests on a tie (Samsun) is stated in one notes line. v9: the Samsun erratum marks
      and the reading A, reading B and '>' rows of v4 to v8, which documented the discrepancy of the v1 table, are gone.
  (c) to (e) GloFAS v4 against MERRA-2 discharge at the 34 paired set A mouths (spec 5.3, model to model): daily r, cross-correlation
      lag and the median water-year maximum day difference, natural against regulated mouths (dam_flag), markers in the sea colour
      spread in a deterministic swarm; v7 (review round 5, decision of the orchestrator): the group median is one short horizontal
      black bar (BAR_LW = 1.2 pt wide, BAR_LEN_PT long, no halo, no caps) at the median height, placed right of its own swarm with the
      same clear gap BAR_GAP_PT from the rightmost marker edge of that swarm in (c), (d) and (e) and for both groups; the zero
      reference lines of (c), (d) and (e) are thin light grey dotted lines (ZERO_LW = 0.5 pt, ZERO_COLOUR #999999) so that a bar on or
      near 0 never merges with its line; the two categories stand at the same x in (c), (d) and (e), computed from the widest printed
      extents so that markers and bars keep SPINE_CLEAR_CM from the axes frame and the free space from a natural bar to the regulated
      swarm is at least MIN_FOREIGN_RATIO times the gap to its own swarm (checked on the rendered figure); the mouths whose lag sits at
      the search limit (15 d) are triangles in all three panels. Panel (e) draws GloFAS v4 minus MERRA-2 (the negative of the
      P4 column wy_max_day_diff_median, which is MERRA-2 minus GloFAS v4), so that (b), (d) and (e) all read 'positive = the second
      series comes later'.
  One shared key between the rows (sea colours, group median, lag at the search limit) serves panels (b) to (e); it is centred in the
  gap between the row 1 axis labels and the row 2 frames (measured after drawing). v4: an outer frame around the whole figure
  (FI.outer_frame, as Figures 1, 2 and 3), every text clear of it (p2_map_helpers.assert_clear_of_frame) and every axes frame and key
  at least FRAME_AXES_GAP_CM inside its inner edge.
  No interpretation is written on the figure; the notes record that hits are consistency evidence, not independent truth (spec 5.1).

Inputs (read only)
  <P2_ROOT>/tables/p2_val_consistency_v1_r2.csv (+ _meta.json)
  <P2_ROOT>/tables/p2_val_surge_skill_v1_r2.csv (+ _meta.json)
  <P2_ROOT>/tables/p2_val_glofas_v1_r2.csv (+ _meta.json)
  <P2_ROOT>/tables/p2_outlets_master_v4.csv (river names, sea labels, dam_flag check)
  <P2_ROOT>/tables/p2_gesla_gauges_v1.csv (gauge sea label, longitude, valid days in W1)
  <P2_ROOT>/cache/p2_mouth_series_v2.npz (S_p1 in W1; calendar-day check of panel (b) only)
  <EXTERNAL_ROOT>/Coastal Flooding/outputs/dao/surge_gesla_v2.npz (GESLA daily residuals; same check only)
  The two npz files are asserted byte-identical (SHA-256) to the inputs recorded in p2_val_surge_skill_v1_r2_meta.json (v9; v2 to v8
  against p2_val_surge_skill_v1_meta.json). The three _meta.json files must name script 81, synthetic_input false and their own table.

Outputs (never overwritten)
  figures/IJC/fig13_validation_ijc_v<k>.png (300 dpi) and .pdf (Arial embedded), figures/IJC/fig13_validation_ijc_v<k>_notes.md
  (factual record, no caption), tables/IJC/figvalues/p2_fig13_validation_ijc_values_v<k>.csv and _meta.json (every plotted number
  with its source, plus the calendar-day check), log logs/92_p2_ijc_fig13_validation.log, IJC check report
  review/p2_ijc_fig_checks_fig13_validation_ijc_v<k>.csv.

Spec sections
  design_spec_paper2_2026-09-11_r9.md: Layout revision,
  5.2 (consistency check), 5.3 (independent evidence and its limits), 6 (products, figure 9 of the earlier layout plan, now figure 13).

Usage
  python -B code/92_p2_ijc_fig13_validation.py [--figures DIR]
      [--tables DIR] [--no-checker]
  --figures and --tables send a trial run to a scratch folder (default figures/IJC and tables/IJC/figvalues).

Version
  v1 (24 September 2026), first IJC version of the validation figure (kept: code/_prev/92_p2_ijc_fig13_validation_prev_review1.py).
  v2 (24 September 2026, review round 1): 10 km bars neutral grey (the MERRA-2 colour is kept for the member); 'p ≤ 0.001' for the
  floor of the permutation test; episode counts of the split in the key of (a); headers 'Common days' and 'Peak timing (d)' in (b);
  one tick format without trailing zeros; shared key moved between the rows, row 2 label dropped; group medians as bars beside the
  swarms; sign conventions in the y labels of (d) and (e); ticks kept clear of the letter boxes (new check); Turkish river names;
  'unnamed outlet' for the two unnamed mouths; calendar-day check of the surge skill; corrected record lengths; save-time and
  checker counts told apart in the notes; PNG size with thousands separators and whole-pixel centimetres.
  v3 (24 September 2026, review round 2; v2 kept: code/_prev/92_p2_ijc_fig13_validation_prev_review2.py): GESLA record lengths in
  the notes taken from surge_gesla_v2.npz (15 daily residual series, 1.30 to 5.39 years) and the gauge list (18 gauges, the longest
  record antalya-ant-tur-eseas 1935 to 1948 within 25 km but wholly before W1); panel (e) drawn as GloFAS v4 minus MERRA-2 (table value
  negated, recorded); (c) y label names the discharge pair, (b) x label names the surge; (b) columns Common days, Gauge peaks and Peak
  lag behind gauge (d); peak lag printed unrounded (no round-half-even); median bars with end caps and a white halo, 0.08 cm from the
  swarm; shared key centred between the rows; chance window stated in calendar years; forward slashes in every path of the notes and
  the log; integer counts written as integers in the values table; open author items listed in the notes.
  v4 (24 September 2026, review round 3; v3 kept: code/_prev/92_p2_ijc_fig13_validation_prev_review3.py): (1) Samsun p95 hit rate:
  the calendar-day count (0.316, 6 of 19 gauge peaks) follows the spec definitions and the P4 value (0.333, 6 of 18) comes from a
  defect of script 81 (valid-day array positions instead of days); erratum review/erratum_p4_samsun_hit_rate_2026-09-24.md; the
  P4 value is still drawn and the Samsun point is marked in the notes and the values table. (2) Median bars of (c) to (e): category
  positions computed from the printed swarm widths (natural further left, regulated further right), row 2 marker area 11 pt² (was
  13), bar 0.24 cm long (was 0.30) and 0.08 cm from its own swarm in every panel; new checks: no bar within the x extent of the other group's
  swarm, free space to the other group at least MIN_FOREIGN_RATIO times the gap to its own swarm, bar centre nearer its own category.
  (3) Outer frame as in Figures 1, 2 and 3; row 2 axes and the (b) text columns moved inward; frame clearance checked.
  v5 (24 September 2026, review round 4; v4 kept: code/_prev/92_p2_ijc_fig13_validation_prev_review4.py): (1) Samsun record: three
  counts (script 81 positions, reading A on calendar days, reading B skipping missing days in the runs separation); reading B equals
  the table at every gauge, so the whole Samsun difference is the runs separation across the 5 missing gauge days 18 to 22 July
  2021; the correction rests on code design 9.1, the day-based r_H = 3 d of spec 4.1 and the 7 calendar days between the two
  exceedances; array positions of the merged exceedances recorded (497 and 500); ties of the model maximum with the model p95
  counted and the '>' count recorded (Samsun 2021-07-10); erratum v2 (review/erratum_p4_samsun_hit_rate_2026-09-24_v2.md); values
  table tag names the runs separation. (2) Group median as in Figure 1: two ticks bracketing each swarm (no bar), categories at
  the same x in (c) to (e) with SPINE_CLEAR_CM to the frame and MIN_GROUP_GAP_CM between the groups; new tick checks. (3) Panel
  (b) 0.10 cm narrower and its three text columns spread with equal gaps between the (b) frame, the columns and the inner edge of the
  outer frame (measured after drawing). No .pyc is written (syntax checked with compile(), not py_compile).
  v6 (24 September 2026, same round): the values meta sentence surge_day_rule of v5 still named the windows as the cause and the
  calendar-day rows as the spec definition; it now names the three counts and the runs separation across the gauge gap. The drawing,
  the notes and the values rows are those of v5; the v5 files are kept as a superseded intermediate.
  v7 (25 September 2026, review round 5; v6 kept: code/_prev/92_p2_ijc_fig13_validation_prev_review5.py), decisions of the
  orchestrator: (1) Samsun: panel (b) keeps drawing the P4 table value, nothing about Samsun on the figure; script 81 is to be
  corrected (calendar-day windows, a missing gauge day a non-exceedance day of the runs separation, code design 9.1) and P4 rerun
  after the P2 run, then this figure is redrawn (recorded in the notes). (2) Group median of (c) to (e): one 1.2 pt black bar right
  of its swarm, the same gap in the three panels, no halo; zero lines light grey dotted (0.5 pt, #999999); key 'Group median' with
  the same bar; new check_median_bars (replaces check_median_ticks). (3) r and p italic (mathtext mathit, Arial italic) in the p
  texts of (a), the key and x label of (b) and the y label of (c); day units written '(days)' in the y labels of (d) and (e) and the
  (b) header; negative ticks where markers lie below 0 ((c) minus 0.2, (e) minus 20); the (a) key left-aligned with the (a) y tick labels
  and the (b) key in two lines, so the two keys stand as separate blocks (gap measured and asserted); (b) x ticks 0, 0.5, 1 with
  minor ticks every 0.1; (b) column headers drawn line by line on one common bottom baseline with one leading; outer frame kept.
  v8 (25 September 2026, review round 6; v7 kept: code/_prev/92_p2_ijc_fig13_validation_prev_review6.py): (1) values table: the
  drawn column of the Samsun rows says only what is drawn ('square', 'text (Gauge peaks)'); the erratum stays in the source column
  and the notes no longer call the point 'marked'. (2) (b) header 'Peak lag (days)' in two lines like 'Common days' and 'Gauge
  peaks' (the direction, GTSM surge peak day minus gauge peak day, goes to the caption) and B_HEAD_EXTRA_PT more space between the
  header block and the first value row. (3) Key entry 'Lag at search limit (15 days)'. (4) Row 2 room: the swarms grow to the left
  first (the side away from the median bar), so the widest regulated extent right of its category drops from 0.598 to 0.465 cm;
  layout clearances ROW2_LEFT_CLEAR_CM (natural swarms to the left frame) and ROW2_RIGHT_CLEAR_CM (regulated bars to the right
  frame), check minimum SPINE_CLEAR_CM back to 0.15 cm (v5 value); (d) and (e) moved 0.03 and 0.06 cm left, so the (e) frame
  keeps about 2.2 mm to the outer frame. (5) Row separators of (a) and (b) thin solid light grey (were dotted like the zero lines),
  so dotted lines mean reference values only (zero lines, search limit). The drawn values are those of v7.
  v9 (25 September 2026, P4 rerun; v8 kept: code/_prev/92_p2_ijc_fig13_validation_prev_v8.py): reads the tables of the P4 rerun with
  script 81 v3 (tables/p2_val_consistency_v1_r2.csv, p2_val_surge_skill_v1_r2.csv and p2_val_glofas_v1_r2.csv with their _meta.json;
  record review/erratum_p4_samsun_applied_2026-09-25.md), which differ from v1 in the Samsun row of the surge skill only (19 gauge
  peaks, p95 hit rate 0.316, 6 of 19; v1 18 and 0.333); inputs, SHA-256 records, source strings and notes name the r2 files; the npz
  byte-identity check now against p2_val_surge_skill_v1_r2_meta.json; each meta must name its own table; the recompute check of panel
  (b) asserts the calendar-day count of script 81 v3 against the table (v2 to v8: the positional count against the v1 table); the
  Samsun erratum marks, the reading A (*_calendar_days), reading B (*_skip_reading) and '>' (*_strict_gt) rows of the values table and
  the notes lines that documented the discrepancy are removed; one notes line states that the P4 surge skill windows count calendar
  days since script 81 v3 and that one Samsun hit is a tie with the model p95 (1 mm storage). Layout and every other value as in v8.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import re
import sys
import csv
import json
import time
import hashlib
import argparse
import tempfile
import subprocess
from itertools import combinations

sys.path.insert(0, _P2 + "/code")
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.legend_handler import HandlerBase  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.transforms import blended_transform_factory, ScaledTranslation  # noqa: E402
from matplotlib.ticker import MultipleLocator  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import p2_config as C  # noqa: E402
import p2_figstyle_ijc as FI  # noqa: E402
import p2_map_helpers as MH  # noqa: E402

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

SCRIPT = "code/92_p2_ijc_fig13_validation.py"
VERSION = "v9 (25 September 2026, P4 rerun r2 tables)"
NAME = "fig13_validation_ijc"
T0 = time.time()

# v9: the tables of the P4 rerun with script 81 v3 (25 September 2026); v1 to v8 read p2_val_*_v1.csv of 24 September 2026
P4_TAG = "v1_r2"
P4_REL = dict(consistency="tables/p2_val_consistency_%s.csv" % P4_TAG, surge_skill="tables/p2_val_surge_skill_%s.csv" % P4_TAG,
              glofas="tables/p2_val_glofas_%s.csv" % P4_TAG)
IN = dict(consistency=C.TABLES + "/p2_val_consistency_%s.csv" % P4_TAG, consistency_meta=C.TABLES + "/p2_val_consistency_%s_meta.json" % P4_TAG,
          surge_skill=C.TABLES + "/p2_val_surge_skill_%s.csv" % P4_TAG, surge_skill_meta=C.TABLES + "/p2_val_surge_skill_%s_meta.json" % P4_TAG,
          glofas=C.TABLES + "/p2_val_glofas_%s.csv" % P4_TAG, glofas_meta=C.TABLES + "/p2_val_glofas_%s_meta.json" % P4_TAG,
          master=C.TABLES + "/p2_outlets_master_v4.csv", gesla_gauges=C.TABLES + "/p2_gesla_gauges_v1.csv",
          series=C.OUTPUTS["MOUTH_SERIES_V2"], gesla_npz=C.DAO_GESLA_NPZ)
SURGE_META_REL = "tables/p2_val_surge_skill_%s_meta.json" % P4_TAG

PERIOD_ALL, PERIOD_SPLIT = "2006 to 2023", "2007 to 2015"
RADII = (10, 25)
VARS = (("Q", "hit_Q", None), ("S", "hit_S", None), ("TWLd", "hit_TWLd", None), ("Q and S", "joint_hit_S", "S"), ("Q and TWLd", "joint_hit_TWLd", "TWLd"))
VAR_TICK = {"Q": "Q (MERRA-2)", "S": "S", "TWLd": "TWLd", "Q and S": "Q and S", "Q and TWLd": "Q and TWLd"}
LAG_LIMIT_D = 15            # search range of the cross-correlation lag in script 81: l in [-15, +15] d
WY_G_MINUS_M = "wy_max_day_diff_glofas_minus_merra2"   # panel (e) quantity: minus wy_max_day_diff_median of the P4 table (v3)
RUNS_R, HIT_HALF_D, TIMING_HALF_D = 3, 1, 3     # surge skill rules of script 81 (runs r, hit window +-1 d, timing window +-3 d)

# display names of the GESLA gauges (GESLA site names and IOC site codes: amas Amasra, erdek Erdek, ista İstanbul, sams Samsun,
# trab Trabzon; ANTALYA, MENTES and TASUCU as written in Turkish)
GAUGE_NAMES = {"antalya-ant-tur-cmems": "Antalya", "antalya-ant-tur-eseas": "Antalya (ESEAS)", "ioc_amas-ioc-tur-cmems": "Amasra",
               "ioc_erdek-ioc-tur-cmems": "Erdek", "ioc_ista-ioc-tur-cmems": "İstanbul", "ioc_sams-ioc-tur-cmems": "Samsun",
               "ioc_trab-ioc-tur-cmems": "Trabzon", "mentes-men-tur-cmems": "Menteş", "tasucu-tas-tur-cmems": "Taşucu"}

# Turkish spellings of the ASCII basin names stored in the master table (the map of the table of mouths by sea); names without Turkish letters pass through unchanged
NAME_TR = {"Kizilirmak": "Kızılırmak", "Yesilirmak": "Yeşilırmak", "Buyuk Melen": "Büyük Melen", "Buyuk Menderes": "Büyük Menderes",
           "Aksu Antalya": "Aksu (Antalya)", "Goksu": "Göksu", "Koycegiz": "Köyceğiz", "Meric": "Meriç", "Firtina": "Fırtına",
           "Iznik-Karsak": "İznik-Karsak", "Kucuk Menderes": "Küçük Menderes", "Bakircay": "Bakırçay", "Saricay": "Sarıçay",
           "Bogacay": "Boğaçay", "Koprucay": "Köprüçay", "Harsit": "Harşit", "Iyidere": "İyidere", "Degirmendere": "Değirmendere",
           "Bartin": "Bartın", "Gonen": "Gönen", "Coruh": "Çoruh"}
UNNAMED = "unnamed outlet"


def river_tr(name):
    """Turkish display name of a stored basin name; 'unnamed outlet' for an empty name."""
    if name is None or (isinstance(name, float) and not np.isfinite(name)) or not str(name).strip() or str(name).strip().lower() == "nan":
        return UNNAMED
    return NAME_TR.get(str(name).strip(), str(name).strip())


# ------------------------------------------------------------------------------------------------ layout (cm, final print size)
W_CM, H_CM = FI.WIDTH_FULL_CM, 13.3
ROW1_Y, ROW1_H = 7.2, 4.9
AX_A = (2.05, ROW1_Y, 6.75, ROW1_H)
AX_B = (10.35, ROW1_Y, 2.85, ROW1_H)               # v5: 2.85 cm wide (was 2.95), room for evenly spread text columns
ROW2_Y, ROW2_H, ROW2_W = 1.05, 4.25, 4.12           # v4: 4.12 cm wide (was 4.05), gaps 1.42 cm, right frame at 16.67 cm (was 16.80)
# v7: the negative tick labels ('−0.2' in (c), '−20' in (e)) are wider, so the row moves right (left margin 1.57 cm, was 1.47) and the
# gap before (e) is 0.155 cm wider than the gap before (d) (1.495 and 1.34 cm, were 1.42 and 1.42): the y labels of (c), (d) and (e)
# keep about the same clearance to the outer frame and to the frame of the panel on their left; right frame of (e) at 16.765 cm
# v8: (d) 0.03 cm and (e) 0.06 cm further left (gaps 1.31 and 1.465 cm), right frame of (e) at 16.705 cm, about 2.2 mm inside the inner
# edge of the outer frame (v7 1.57 mm, v6 2.52 mm; the (b) text columns keep 2.1 mm to it)
AX_C = (1.57, ROW2_Y, ROW2_W, ROW2_H)
AX_D = (7.00, ROW2_Y, ROW2_W, ROW2_H)
AX_E = (12.585, ROW2_Y, ROW2_W, ROW2_H)
# text columns of panel (b) (centres, figure cm): common days, gauge peaks, peak lag of the GTSM surge behind the gauge; first placement
# only: v5 spreads the columns after drawing so that the gaps between the (b) frame, the three columns and the inner edge of the outer
# frame are equal (spread_b_columns)
B_COL_DAYS_CM, B_COL_NPK_CM, B_COL_PEAK_CM = 13.93, 14.96, 16.14
# v7: the header lines are drawn one by one (bottom line first) on one common bottom baseline with one leading, so that the last lines
# of the two-line and four-line headers share a baseline; the day unit is written '(days)' (the figure has a panel (d))
# v8: 'Peak lag (days)' in two lines like the other two headers (v7 'Peak lag / behind / gauge / (days)' in four lines rose into the
# band of the (b) key); the direction (GTSM surge peak day minus gauge peak day, positive when the model peak comes later) is a caption item
B_HEAD = (("Common", "days"), ("Gauge", "peaks"), ("Peak lag", "(days)"))
B_HEAD_LEADING = 1.2                                 # v7: line advance of the (b) headers, in font sizes (FI.FS_BASE)
B_HEAD_BASE_Y = 0.52                                 # v7: bottom baseline of the (b) headers, data units above the top row centre
B_HEAD_EXTRA_PT = 2.0                                # v8: extra space (pt) between the header block and the first value row
B_MIN_GAP_MM = 1.8                                   # v5: smallest gap between neighbouring (b) text columns (and the frames) after spreading
KEY_Y_CM_START = 5.9                                 # first placement of the shared key; centred in the gap after drawing
KEYS_MIN_GAP_CM = 1.0                                # v7: smallest horizontal free space between the (a) key and the (b) key (separate blocks)
# v7: group median as one short horizontal black bar right of its own swarm (decision of review round 5): line width BAR_LW, length
# BAR_LEN_PT, clear gap BAR_GAP_PT from the rightmost marker edge of the group's swarm, the same in (c), (d) and (e); no halo, no caps.
# The x limits of row 2 follow from the printed extents (row2_layout): natural category at 0, regulated at 1, at the same x in all three.
BAR_GAP_PT, BAR_LEN_PT, BAR_LW = 2.2, 5.6, 1.2
SPINE_CLEAR_CM = 0.15                                # v8: smallest space between a marker edge or a bar end and the axes frame (checked; v7 0.12, v5 0.15)
ROW2_LEFT_CLEAR_CM = 0.18                            # v8: layout space from the leftmost natural marker edge (widest swarm, (d)) to the left frame (v7 0.12)
ROW2_RIGHT_CLEAR_CM = 0.15                           # v8: layout space from the right end of the widest regulated swarm with its bar to the right frame (v7 0.12)
SWARM_FIRST_SIDE = -1                                # v8: a swarm grows to the left first (the side away from the median bar); v1 to v7 right first
MIN_FOREIGN_RATIO = 5.0                              # v7 (as v4): free space from a bar to the other group's swarm, at least this times its own gap
MAX_OWN_FRACTION = 0.49                              # v7 (as v4): bar centre at most this share of the way from its category to the other one
BAR_CLEAR_MIN_PT = 0.5                               # v7: smallest clearance between a bar (half its width) and any marker edge
ZERO_LW, ZERO_COLOUR, ZERO_DASH = 0.5, "#999999", (0, (1.0, 1.65))   # v7: zero lines of (c) to (e), thin light grey dotted
SEP_LW = 0.5                                         # v8: row separators of (a) and (b), thin solid light grey (FI.NEUTRALS grid); v2 to v7 dotted
CM_PER_PT = 2.54 / 72.0
FRAME_AXES_GAP_CM = 0.15                             # v4: smallest space between an axes frame or key and the inner edge of the outer frame
# row 2 panels: key, axes box, column, y label, y limits, y ticks (module level in v4, shared by row2_layout and draw); v7: r italic,
# '(days)', negative ticks where markers lie below 0 ((c) minus 0.2, (e) minus 20)
ROW2_SPECS = [("c", AX_C, "r_daily", "Daily $\\mathit{r}$ of discharge,\nGloFAS v4 and MERRA-2", (-0.3, 1.0), [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8]),
              ("d", AX_D, "xcorr_lag_d", "Lag of GloFAS v4\nbehind MERRA-2 (days)", (-2.5, 19.5), [0, 5, 10, 15]),
              ("e", AX_E, WY_G_MINUS_M, "Day of water-year maximum,\nGloFAS v4 minus MERRA-2 (days)", (-25.0, 105.0), [-20, 0, 20, 40, 60, 80])]

GREY10 = FI.NEUTRALS["band_dark"]                    # 10 km bars (neutral; the member colours keep their meaning)
BLACK, WHITE = "#000000", "#ffffff"
REF = FI.NEUTRALS["reference"]
GRID = FI.NEUTRALS["grid"]
S_ROW2 = 11.0          # marker area of the swarms (pt^2); v4: 11 (was 13), so that the 13 natural mouths at 1 d in (d) leave room
S_B = 20.0             # marker area of panel (b)
EDGE_LW = 0.45
BAR_EDGE_LW = 0.6


def sea_hex(sea):
    return FI.sea_colour(sea)


def tick_text(v):
    """One tick format for the whole figure: no trailing zeros, '0' for zero, minus sign U+2212."""
    s = "%g" % round(float(v), 6)
    return "0" if s in ("0", "-0") else s.replace("-", "\u2212")


def note_g(v):
    """Number text of the notes: %g with the hyphen-minus of plain text (the figure uses tick_text with U+2212)."""
    s = "%g" % round(float(v), 6)
    return "0" if s == "-0" else s


def sgn_d(v):
    """Signed whole-day offset for the notes: 0, +3, -1 (hyphen-minus of plain text)."""
    return "0" if int(v) == 0 else "%+d" % int(v)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ inputs
def read_csv_rows(path):
    with open(path, encoding="utf-8", newline="") as f:
        rd = csv.reader(f)
        head = next(rd)
        rows = [r for r in rd]
    return head, rows


def load_inputs(log):
    FI.assert_allowed_inputs(list(IN.values()))
    for k, p in IN.items():
        if not os.path.exists(p):
            raise FileNotFoundError(p)
    metas = {k: json.load(open(IN[k + "_meta"], encoding="utf-8")) for k in ("consistency", "surge_skill", "glofas")}
    for k, m in metas.items():
        if m.get("synthetic_input") is not False or m.get("script") != "code/81_p2_run_validation.py":
            raise ValueError("%s: not a real P4 table of script 81 (synthetic_input %r, script %r)" % (k, m.get("synthetic_input"), m.get("script")))
        if m.get("table") != os.path.basename(IN[k]):          # v9: the meta must describe the table read (r2 file names)
            raise ValueError("%s: meta names the table %r, not %r" % (k, m.get("table"), os.path.basename(IN[k])))
        log("P4 meta %s: table %s, %s, created %s" % (k, m.get("table"), m.get("version"), m.get("created")))
    cons = pd.read_csv(IN["consistency"])
    glo = pd.read_csv(IN["glofas"])
    # the surge skill table has two columns named station (the configuration prefix and the gauge record; equal values): read by position
    head, rows = read_csv_rows(IN["surge_skill"])
    idx = {}
    for i, h in enumerate(head):
        idx.setdefault(h, []).append(i)
    dup_station = len(idx.get("station", [])) > 1
    ss = pd.DataFrame([{h: r[ix[-1]] for h, ix in idx.items()} for r in rows])
    if dup_station:
        same = all(r[idx["station"][0]] == r[idx["station"][1]] for r in rows)
        log("surge skill table: %d columns named station, values equal in every row: %s" % (len(idx["station"]), same))
    for c in ("km", "n_days", "r_daily", "peak_timing_median_d", "p95_hit_rate", "mouth_hyriv", "n_gauge_peaks"):
        ss[c] = pd.to_numeric(ss[c], errors="coerce")
    master = pd.read_csv(IN["master"])
    gauges = pd.read_csv(IN["gesla_gauges"])

    members = sorted(set(cons["member"]) | set(glo["member"]) | set(ss["member"]))
    configs = sorted(set(cons["config_id"]) | set(glo["config_id"]) | set(ss["config_id"]))
    log("P4 tables: members %s, configurations %s" % (members, configs))
    return dict(cons=cons, glo=glo, ss=ss, master=master, gauges=gauges, metas=metas, members=members, configs=configs,
                dup_station=dup_station)


# ------------------------------------------------------------------------------------------------ panel data
def consistency_data(D, log):
    cons = D["cons"]
    ep = cons[cons["row_type"] == "episode"].copy()
    ep["year"] = ep["date"].astype(str).str[:4].astype(int)
    summ = cons[cons["row_type"] == "summary"].copy()
    counts_meta = D["metas"]["consistency"]["counts"]
    out, rows = {}, []
    for r in RADII:
        e_r = ep[ep["radius_km"] == r]
        cm = counts_meta["radius_%d_km" % r]
        if int(len(e_r)) != int(cm["n_episodes"]):
            raise AssertionError("radius %d km: %d episode rows, meta %d episodes" % (r, len(e_r), cm["n_episodes"]))
        for period, e in ((PERIOD_ALL, e_r), (PERIOD_SPLIT, e_r[(e_r["year"] >= 2007) & (e_r["year"] <= 2015)])):
            for lab, col, lvl in VARS:
                h = e[col].astype(float).to_numpy()
                rec = dict(radius_km=r, period=period, variable=lab, n_episodes=int(h.size), n_hits=int(np.nansum(h)), hit_rate=float(np.nanmean(h)))
                if lvl is not None:
                    s = summ[(summ["radius_km"] == r) & (summ["period"] == period) & (summ["variable"] == lvl)]
                    if len(s) != 1:
                        raise AssertionError("summary row for %d km, %s, %s: %d rows" % (r, period, lvl, len(s)))
                    s = s.iloc[0]
                    if abs(float(s["hit_rate"]) - rec["hit_rate"]) > 1e-9 or int(s["n_joint_hits"]) != rec["n_hits"] or int(s["n_episodes"]) != rec["n_episodes"]:
                        raise AssertionError("joint rate from the episode rows differs from the summary row (%d km, %s, %s)" % (r, period, lvl))
                    B = int(s["B_perm"])
                    p = float(s["p_perm"])
                    floor = 1.0 / (B + 1)
                    if p < floor - 1e-12:
                        raise AssertionError("p_perm %.6f below the floor 1 / (B + 1) = %.6f" % (p, floor))
                    rec.update(chance_rate=float(s["chance_rate"]), p_perm=p, B_perm=B, p_floor=floor, p_at_floor=bool(abs(p - floor) < 1e-12),
                               poisson_binomial_expectation=float(s["poisson_binomial_expectation"]),
                               p_poisson_binomial=float(s["p_poisson_binomial"]))
                out[(r, period, lab)] = rec
                rows.append(rec)
    n_events = {r: int(counts_meta["radius_%d_km" % r]["n_events"]) for r in RADII}
    for r in RADII:
        log("panel (a) %d km: %s" % (r, "; ".join("%s %.3f" % (lab, out[(r, PERIOD_ALL, lab)]["hit_rate"]) for lab, _, _ in VARS)))
    return dict(rates=out, rows=rows, n_events=n_events, n_episodes={r: out[(r, PERIOD_ALL, "Q")]["n_episodes"] for r in RADII},
                n_episodes_split={r: out[(r, PERIOD_SPLIT, "Q")]["n_episodes"] for r in RADII})


def surge_data(D, log):
    ss, gauges = D["ss"].copy(), D["gauges"]
    g = gauges.set_index("gesla_file")
    ss["sea"] = [g.loc[x, "sea_r2"] for x in ss["gauge"]]
    ss["lon"] = [float(g.loc[x, "lon"]) for x in ss["gauge"]]
    ss["lat"] = [float(g.loc[x, "lat"]) for x in ss["gauge"]]
    ss["mouth_name"] = [river_tr(g.loc[x, "nearest_set_a_mouth_name"]) for x in ss["gauge"]]
    ss["n_valid_days_w1"] = [int(g.loc[x, "n_valid_days_w1"]) for x in ss["gauge"]]
    ss["name"] = [GAUGE_NAMES[x] for x in ss["gauge"]]
    ok = ss["r_daily"].notna()
    drawn, omitted = ss[ok].copy(), ss[~ok].copy()
    drawn["sea_rank"] = [FI.SEA_ORDER.index(s) for s in drawn["sea"]]
    drawn = drawn.sort_values(["sea_rank", "lon"]).reset_index(drop=True)
    if not (drawn["n_days"].astype(int).to_numpy() == drawn["n_valid_days_w1"].to_numpy()).all():
        raise AssertionError("n_days of the surge skill table differs from n_valid_days_w1 of the gauge list")
    log("panel (b): %d gauges drawn (%s), %d omitted (%s)" % (len(drawn), ", ".join(drawn["name"]), len(omitted),
                                                             "; ".join("%s: %s" % (a, b) for a, b in zip(omitted["gauge"], omitted["note"]))))
    return dict(drawn=drawn, omitted=omitted)


def runs_peaks(x, u, r):
    """Cluster peak indices of x > u with runs declustering (exceedances separated by fewer than r non-exceedance entries share a
    cluster; NaN is a non-exceedance; peak = first entry of the cluster maximum). Same rule as p2lib.common_jrp.runs_peaks_np, which
    script 81 calls; copied so that this figure script imports no P2 or P3 module."""
    x = np.asarray(x, float)
    exc = x - float(u)
    ex = np.flatnonzero(np.isfinite(exc) & (exc > 0))
    if ex.size == 0:
        return ex
    gaps = np.diff(ex) - 1
    cid = np.cumsum(np.r_[True, gaps >= r]) - 1
    vals = exc[ex]
    order = np.lexsort((ex, -vals, cid))
    first = np.r_[True, cid[order][1:] != cid[order][:-1]]
    return np.sort(ex[order][first])


def skill_rules(x, model, p95o, p95m, strict=False):
    """Peak count, median peak timing (d) and p95 hit rate under the rules of script 81 v3 lines 220 to 236, applied to the index of the
    arrays given; v9: always the calendar days of W1 (gauge values on the full W1 grid, NaN on the missing gauge days, model on every
    day), as script 81 v3. strict=True gives the '>' count of a hit (script 81 and the meta use '>=', 'reaches the model p95'); it is
    used only for the tie clause of the notes."""
    peaks = runs_peaks(x, p95o, RUNS_R)
    offs, hitc = [], []
    for t in peaks:
        a, b = max(0, t - TIMING_HALF_D), min(x.size, t + TIMING_HALF_D + 1)
        seg = np.where(np.isfinite(model[a:b]), model[a:b], -np.inf)
        offs.append(int(np.argmax(seg) + a - t) if np.isfinite(seg).any() else None)
        seg1 = model[max(0, t - HIT_HALF_D):min(x.size, t + HIT_HALF_D + 1)]
        seg1 = seg1[np.isfinite(seg1)]
        hitc.append(float((seg1.max() > p95m) if strict else (seg1.max() >= p95m)) if seg1.size else np.nan)
    offv = [o for o in offs if o is not None]
    return dict(n_gauge_peaks=int(len(peaks)), peak_timing_median_d=float(np.median(offv)) if offv else np.nan,
                p95_hit_rate=float(np.nanmean(hitc)) if hitc else np.nan, n_hits=int(np.nansum(hitc)) if hitc else 0, peaks=peaks,
                offsets=offs, hits=hitc)


def surge_day_rule_check(D, B, log):
    """v9: recompute the surge skill of every drawn gauge from the inputs of script 81 under its v3 rule (runs separation r = 3 and the
    hit and timing windows on calendar days: gauge values on the full W1 day grid, a missing gauge day NaN and so a non-exceedance day
    of the separation, code design 9.1; model on every W1 day; gauge and model p95 over the common days) and assert that the P4 table is
    reproduced exactly (n_gauge_peaks, p95_hit_rate, peak_timing_median_d, r_daily, n_days). v2 to v8 compared the positional count of
    script 81 v2 with the v1 table and recorded reading A, reading B and the '>' counts; those records are gone. Kept for the notes and
    the values table (not drawn): the hits, the common days at the model p95 and the hits that rest on such a tie, the day steps of
    each gauge record. The two npz inputs must be byte-identical (SHA-256) to the inputs of p2_val_surge_skill_v1_r2_meta.json."""
    meta_in = D["metas"]["surge_skill"]["inputs"]
    shas = {}
    for key in ("series", "gesla_npz"):
        sha = sha256_file(IN[key])
        if sha != meta_in[key]["sha256"]:
            raise AssertionError("%s differs from the input recorded by script 81 in %s (SHA-256 %s, meta %s)" % (
                key, SURGE_META_REL, sha[:16], meta_in[key]["sha256"][:16]))
        shas[key] = sha
    log("npz inputs byte-identical (SHA-256) to the inputs of %s: series %s, gesla_npz %s" % (SURGE_META_REL, shas["series"][:16], shas["gesla_npz"][:16]))
    with np.load(IN["series"], allow_pickle=False) as z:
        rows = np.flatnonzero(np.asarray(z["w1"], bool))
        dstr = z["dates"].astype(str)[rows]
        S = np.asarray(z["S_p1"], np.float64)[rows]
        hy = np.asarray(z["hyriv"]).astype(np.int64)
    dd = np.array(dstr, dtype="datetime64[D]")
    if not (np.all(np.diff(rows) == 1) and np.all(np.diff(dd).astype(int) == 1)):
        raise AssertionError("W1 rows of the series are not consecutive calendar days")
    day_of = {s.replace("-", ""): i for i, s in enumerate(dstr)}
    out = {}
    with np.load(IN["gesla_npz"], allow_pickle=False) as g:
        for _, row in B["drawn"].iterrows():
            name = row["gauge"]
            days = g[name + "_daily_days"].astype(str)
            ntr = np.asarray(g[name + "_daily_ntr"], np.float64)
            idx = np.array([day_of.get(str(d), -1) for d in days])
            ok = idx >= 0
            ii = idx[ok]
            c = int(np.flatnonzero(hy == int(row["mouth_hyriv"]))[0])
            obs, model = ntr[ok], S[ii, c]
            fin = np.isfinite(obs) & np.isfinite(model)
            p95o = float(np.nanquantile(obs[fin], 0.95))
            p95m = float(np.nanquantile(model[fin], 0.95))
            r = float(np.corrcoef(obs[fin], model[fin])[0, 1])
            if abs(r - float(row["r_daily"])) > 1e-9 or int(fin.sum()) != int(row["n_days"]):
                raise AssertionError("%s: daily r or common days differ from the P4 table" % name)
            xo = np.full(S.shape[0], np.nan)
            xo[ii] = obs
            mo = S[:, c]
            xg = np.where(np.isfinite(xo) & np.isfinite(mo), xo, np.nan)      # gauge on the W1 day grid, NaN on the missing days
            cnt = skill_rules(xg, mo, p95o, p95m)                                # the rule of script 81 v3: model on every W1 day
            for q in ("n_gauge_peaks", "peak_timing_median_d", "p95_hit_rate"):
                if abs(float(cnt[q]) - float(row[q])) > 1e-9:
                    raise AssertionError("%s %s: calendar-day count %r differs from the P4 table %r" % (name, q, cnt[q], row[q]))
            cnt_gt = skill_rules(xg, mo, p95o, p95m, strict=True)               # tie clause of the notes only (not written to the values)
            common = ii[fin]
            n_ties = int(np.sum(model[fin] == p95m))
            tie_days = [str(dstr[k_]) for k_ in common if S[k_, c] == p95m]
            tie_hit_model = [(str(dstr[t]), float(np.nanmax(mo[max(0, t - HIT_HALF_D):t + HIT_HALF_D + 1])))
                             for t, h1, h2 in zip(cnt["peaks"], cnt["hits"], cnt_gt["hits"]) if h1 == 1 and h2 == 0]
            steps = np.diff(common)
            k = int(np.argmax(steps)) if steps.size else 0
            out[name] = dict(name=row["name"], count=cnt, count_gt=cnt_gt, n_ties=n_ties, tie_days=tie_days,
                             tie_hits=[d_ for d_, _ in tie_hit_model], tie_hit_model=tie_hit_model, p95_obs=p95o, p95_model=p95m,
                             hit_dates=[str(dstr[t]) for t, h in zip(cnt["peaks"], cnt["hits"]) if h == 1],
                             model_complete_in_record=bool(np.isfinite(S[common[0]:common[-1] + 1, c]).all()),
                             n_common=int(fin.sum()), first_common=dstr[common[0]], last_common=dstr[common[-1]],
                             span_days=int(common[-1] - common[0] + 1), n_non_unit_steps=int((steps != 1).sum()),
                             largest_step_d=int(steps.max()) if steps.size else 0,
                             largest_step_from=dstr[common[k]] if steps.size else "", largest_step_to=dstr[common[k + 1]] if steps.size else "")
            o = out[name]
            log("surge skill check %s: %s common days %s to %s, %d non-unit steps (largest %d d, %s to %s); calendar-day count %d peaks, "
                "%d hits, %.3f, %g d (= table); ties at the model p95 %d (%s), tie hits %s" % (
                    o["name"], FI.fmt_thousands(o["n_common"]), o["first_common"], o["last_common"], o["n_non_unit_steps"], o["largest_step_d"],
                    o["largest_step_from"], o["largest_step_to"], cnt["n_gauge_peaks"], cnt["n_hits"], cnt["p95_hit_rate"],
                    cnt["peak_timing_median_d"], n_ties, tie_days, o["tie_hits"]))
    return dict(gauges=out, sha=shas, w1_first=str(dstr[0]), w1_last=str(dstr[-1]), n_w1=int(len(dstr)))


def gesla_record_facts(D, SD, log):
    """Record lengths for the notes (new in v3): the daily residual series of surge_gesla_v2.npz (the '1.3 to 5.4 years' of spec 5.3
    refers to these only) and the gauges of the gauge list without such a series. Years are valid days / 365.25, as in the list."""
    gl = D["gauges"].set_index("gesla_file")
    series = []
    with np.load(IN["gesla_npz"], allow_pickle=False) as z:
        for key in sorted(k for k in z.files if k.endswith("_daily_days")):
            name = key[:-len("_daily_days")]
            days = z[key].astype(str)
            n = int(np.isfinite(np.asarray(z[name + "_daily_ntr"], float)).sum())
            series.append(dict(gauge=name, n_days=n, years=n / 365.25, first=days[0], last=days[-1],
                               within_25km=bool(str(gl.loc[name, "within_25km_of_set_a"]).strip() == "1") if name in gl.index else None))
    names = {s["gauge"] for s in series}
    no_series = []
    for g_, r_ in gl.iterrows():
        if g_ not in names:
            no_series.append(dict(gauge=g_, n_days=int(r_["n_valid_days"]), years=float(r_["valid_days_years"]), first=str(r_["first_valid_day"]),
                                  last=str(r_["last_valid_day"]), within_25km=str(r_["within_25km_of_set_a"]).strip() == "1",
                                  n_w1=int(r_["n_valid_days_w1"]), km=float(r_["nearest_set_a_mouth_km"]),
                                  mouth=river_tr(r_["nearest_set_a_mouth_name"]), hyriv=int(r_["nearest_set_a_mouth_hyriv"]),
                                  dao_skip=str(r_["dao_skip_reason_replicated"]) if str(r_["dao_skip_reason_replicated"]) != "nan" else ""))
    series.sort(key=lambda s: s["n_days"])
    for s in series:                     # the npz day counts equal the valid days of the gauge list
        if s["gauge"] in gl.index and int(gl.loc[s["gauge"], "n_valid_days"]) != s["n_days"]:
            raise AssertionError("%s: %d daily values in the npz, %d valid days in the gauge list" % (s["gauge"], s["n_days"], int(gl.loc[s["gauge"], "n_valid_days"])))
    longest = max(list(series) + list(no_series), key=lambda s: s["years"])
    below = [s for s in no_series if s["years"] < series[0]["years"]]
    log("GESLA records: %d daily residual series in the npz, %.2f to %.2f years (%s %s days to %s %s days); %d gauges of the list without one: %s; "
        "longest record on disk %s %.2f years (%s to %s, within 25 km %s)" % (
            len(series), series[0]["years"], series[-1]["years"], series[0]["gauge"], FI.fmt_thousands(series[0]["n_days"]), series[-1]["gauge"],
            FI.fmt_thousands(series[-1]["n_days"]),
            len(no_series), ", ".join("%s %.2f years" % (s["gauge"], s["years"]) for s in no_series), longest["gauge"], longest["years"],
            longest["first"], longest["last"], longest["within_25km"]))
    return dict(series=series, no_series=no_series, longest=longest, below=below, n_list=int(len(gl)))


def glofas_data(D, log):
    glo, master = D["glo"].copy(), D["master"]
    m = master.set_index("hyriv")
    glo["river_ascii"] = [m.loc[h, "river_basin_name"] for h in glo["hyriv"]]
    glo["river"] = [river_tr(x) for x in glo["river_ascii"]]
    glo["sea"] = [m.loc[h, "sea_r2"] for h in glo["hyriv"]]
    glo["upland_km2"] = [float(m.loc[h, "upland_km2"]) for h in glo["hyriv"]]
    dm = np.array([int(m.loc[h, "dam_flag"]) for h in glo["hyriv"]])
    if not np.array_equal(dm, glo["dam_flag"].astype(int).to_numpy()):
        raise AssertionError("dam_flag of the GloFAS table differs from the master table v4")
    if not (glo["n_days"] == glo["n_days"].iloc[0]).all():
        raise AssertionError("n_days differs between mouths")
    glo["regulated"] = glo["dam_flag"].astype(int) == 1
    glo["at_limit"] = glo["xcorr_lag_d"].abs() >= LAG_LIMIT_D
    # panel (e) (v3): GloFAS v4 minus MERRA-2, the negative of the P4 column (MERRA-2 minus GloFAS v4); + 0.0 turns -0.0 into 0.0
    glo[WY_G_MINUS_M] = -glo["wy_max_day_diff_median"].astype(float) + 0.0
    med = {}
    for reg in (False, True):
        s = glo[glo["regulated"] == reg]
        med[reg] = dict(n=int(len(s)), r_daily=float(np.median(s["r_daily"])), xcorr_lag_d=float(np.median(s["xcorr_lag_d"])),
                        wy_max_day_diff_median=float(np.median(s["wy_max_day_diff_median"])))
        med[reg][WY_G_MINUS_M] = float(np.median(s[WY_G_MINUS_M])) + 0.0
        if abs(med[reg][WY_G_MINUS_M] + med[reg]["wy_max_day_diff_median"]) > 1e-12:
            raise AssertionError("median of the negated day differences is not the negated median")
    lag_counts = {("regulated" if reg else "natural"): {int(k): int(v) for k, v in sorted(glo.loc[glo["regulated"] == reg, "xcorr_lag_d"].astype(int).value_counts().items())}
                  for reg in (False, True)}
    log("panels (c) to (e): %d mouths, natural %d, regulated %d, lag at the search limit %d (%s)" % (
        len(glo), med[False]["n"], med[True]["n"], int(glo["at_limit"].sum()), ", ".join(glo.loc[glo["at_limit"], "river"])))
    log("medians natural %s; regulated %s; lag counts %s" % (med[False], med[True], lag_counts))
    return dict(df=glo, med=med, lag_counts=lag_counts)


# ------------------------------------------------------------------------------------------------ drawing helpers
def swarm_offsets_cm(values, sy, diam_cm, first=SWARM_FIRST_SIDE):
    """Deterministic swarm: sideways offsets (cm on the printed axes) from the category so that no two markers of the group are closer
    than diam_cm; sy is the printed cm per y data unit; points taken in the order of their values, offsets tried 0, first*h, -first*h,
    2*first*h, -2*first*h ... with h = diam_cm / 2. The same rule as swarm_x of v1 to v3, written in cm so that the x limits can follow
    from the widths (v4). v8: first = -1 (left first, the side away from the median bar; v1 to v7 right first), which mirrors the
    lopsided swarms so that less of them lies between the category and its bar."""
    v = np.asarray(values, float)
    out = np.zeros(v.size)
    placed = []
    h = 0.5 * diam_cm
    for i in np.argsort(v, kind="stable"):
        y = v[i] * sy
        for k in range(400):
            off = ((k + 1) // 2) * h * (first if k % 2 == 1 else -first)
            if all((off - px) ** 2 + (y - py) ** 2 >= (diam_cm * 0.999) ** 2 for px, py in placed):
                break
        else:
            raise RuntimeError("swarm placement failed")
        placed.append((off, y))
        out[i] = off
    return out


def bar_geom_cm():
    """Median bar geometry in cm (v7): clear gap from the rightmost marker edge of the own swarm, bar length."""
    return BAR_GAP_PT * CM_PER_PT, BAR_LEN_PT * CM_PER_PT


def row2_layout(G, dia):
    """v7: x limits of panels (c) to (e) from the printed swarm extents and the median bars. Natural category at 0 and regulated at 1
    (data units), at the same x in (c), (d) and (e). A group's printed extent runs from its leftmost marker edge to the right end of its
    median bar (rightmost marker edge plus BAR_GAP_PT plus BAR_LEN_PT). The natural category sits ROW2_LEFT_CLEAR_CM (v8; v7
    SPINE_CLEAR_CM) plus the widest left extent of the natural swarms right of the left frame; the regulated category sits so that the
    widest right extent of the regulated groups (with the bar) ends ROW2_RIGHT_CLEAR_CM inside the right frame. Asserted per panel:
    the natural bar ends at least MIN_FOREIGN_RATIO x BAR_GAP_PT left of the regulated swarm, its centre lies at most
    MAX_OWN_FRACTION of the way from the natural to the regulated category, and both layout clearances are at least SPINE_CLEAR_CM."""
    if min(ROW2_LEFT_CLEAR_CM, ROW2_RIGHT_CLEAR_CM) < SPINE_CLEAR_CM - 1e-12:
        raise AssertionError("row 2 layout clearances %.3f and %.3f cm below the checked minimum %.3f cm" % (
            ROW2_LEFT_CLEAR_CM, ROW2_RIGHT_CLEAR_CM, SPINE_CLEAR_CM))
    df, r = G["df"], 0.5 * dia
    gap, ln = bar_geom_cm()
    off, ext = {}, {}
    for key, box, col, _, ylim, _ in ROW2_SPECS:
        sy = box[3] / (ylim[1] - ylim[0])
        for reg in (False, True):
            o = swarm_offsets_cm(df.loc[df["regulated"] == reg, col].to_numpy(float), sy, dia)
            off[(key, reg)] = o
            ext[(key, reg)] = (float(o.min()) - r, float(o.max()) + r)      # printed extent incl. the marker radius, cm from the category
    keys = [s[0] for s in ROW2_SPECS]
    c0 = ROW2_LEFT_CLEAR_CM + max(-ext[(k, False)][0] for k in keys)
    c1 = ROW2_W - ROW2_RIGHT_CLEAR_CM - max(ext[(k, True)][1] + gap + ln for k in keys)
    sep = c1 - c0
    per = {}
    for k in keys:
        nat_bar_end = c0 + ext[(k, False)][1] + gap + ln
        reg_left = c1 + ext[(k, True)][0]
        free = reg_left - nat_bar_end
        frac_nat = (ext[(k, False)][1] + gap + 0.5 * ln) / sep
        per[k] = dict(free_to_other_cm=round(free, 3), free_over_gap=round(free / gap, 2), natural_bar_fraction=round(frac_nat, 3),
                      natural_extent_cm=[round(v, 3) for v in ext[(k, False)]], regulated_extent_cm=[round(v, 3) for v in ext[(k, True)]],
                      left_frame_clearance_cm=round(c0 + ext[(k, False)][0], 3),
                      right_frame_clearance_cm=round(ROW2_W - (c1 + ext[(k, True)][1] + gap + ln), 3))
        if free < MIN_FOREIGN_RATIO * gap - 1e-9 or frac_nat > MAX_OWN_FRACTION:
            raise AssertionError("panel (%s): natural median bar not clearly apart from the regulated swarm: %s" % (k, per[k]))
    return dict(off=off, ext=ext, c0_cm=c0, c1_cm=c1, sep_cm=sep, xlim=(-c0 / sep, (ROW2_W - c0) / sep), per_panel=per, bar_cm=(gap, ln))


KEY_HANDLE_LEN = 1.3          # v5: handle length of the shared key (font sizes); v7: holds the median bar (BAR_LEN_PT)


class HandlerMedianBar(HandlerBase):
    """Key glyph of the group median (v7): the bar of the panels, one horizontal black line BAR_LW wide and BAR_LEN_PT long (butt
    caps), centred in the handle box."""

    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height, fontsize, trans):
        xc, y = -xdescent + 0.5 * width, 0.5 * height - ydescent
        ln = Line2D([xc - 0.5 * BAR_LEN_PT, xc + 0.5 * BAR_LEN_PT], [y, y], color=BLACK, linewidth=BAR_LW, solid_capstyle="butt")
        ln.set_transform(trans)
        return [ln]


def style_axes(ax):
    FI.box_panel(ax)
    ax.tick_params(labelsize=FI.FS_BASE)


def diam_cm(s_pt2, edge_lw=EDGE_LW):
    return (np.sqrt(s_pt2) + edge_lw) * 2.54 / 72.0


P_SYM = "$\\mathit{p}$"        # v7: the statistic p in italics (mathtext, Arial italic through the custom mathtext fontset)
R_SYM = "$\\mathit{r}$"        # v7: the statistic r in italics


def p_text(rec, sym=P_SYM):
    """Text of a permutation p beside a joint bar of (a); sym='p' gives the plain form for the notes and the values table."""
    return ("%s \u2264 %s" % (sym, tick_text(rec["p_floor"]))) if rec["p_at_floor"] else ("%s = %.3f" % (sym, rec["p_perm"]))


# ------------------------------------------------------------------------------------------------ figure
def draw(A, B, G, log):
    FI.apply_paper_style()
    fig = FI.new_figure("full", H_CM)
    info = {}

    # ---------------------------------------------------------------- (a) consistency check
    ax = FI.add_axes_cm(fig, *AX_A)
    centres = {lab: 4 - i for i, (lab, _, _) in enumerate(VARS)}
    bh, dy = 0.32, 0.18
    ax.set_xlim(0.0, 0.6)
    ax.set_ylim(-0.55, 5.35)
    ax.axhline(1.5, color=GRID, linewidth=SEP_LW, linestyle="-", zorder=1.95, gid="separator")    # v8: solid (was dotted)
    ptxt = []
    # one column for the p texts: 0.02 right of the longest joint bar or split diamond
    x_p = max(max(A["rates"][(r, per, lab)]["hit_rate"] for r in RADII for per in (PERIOD_ALL, PERIOD_SPLIT)) for lab, _, lvl in VARS if lvl) + 0.02
    info["p_text_x"] = x_p
    for lab, _, lvl in VARS:
        for r, sgn in zip(RADII, (1, -1)):
            yc = centres[lab] + sgn * dy
            rec = A["rates"][(r, PERIOD_ALL, lab)]
            spl = A["rates"][(r, PERIOD_SPLIT, lab)]
            fc = GREY10 if r == 10 else WHITE
            ax.add_patch(Rectangle((0.0, yc - bh / 2), rec["hit_rate"], bh, facecolor=fc, edgecolor=BLACK, linewidth=BAR_EDGE_LW, zorder=3.0))
            ax.plot([spl["hit_rate"]], [yc], linestyle="none", marker="D", markersize=3.6, markerfacecolor=WHITE, markeredgecolor=BLACK,
                    markeredgewidth=0.6, zorder=4.0)
            if lvl is not None:
                ax.plot([rec["chance_rate"]] * 2, [yc - bh / 2 - 0.02, yc + bh / 2 + 0.02], color=BLACK, linewidth=1.1, solid_capstyle="butt", zorder=4.1)
                t = ax.text(x_p, yc, p_text(rec), ha="left", va="center", fontsize=FI.FS_MIN, zorder=4.2)
                ptxt.append(t)
    ax.set_yticks([centres[lab] for lab, _, _ in VARS])
    ax.set_yticklabels([VAR_TICK[lab] for lab, _, _ in VARS])
    ax.tick_params(axis="y", length=0)
    xt = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    ax.set_xticks(xt)
    ax.set_xticklabels([tick_text(v) for v in xt])
    ax.set_xlabel("Hit rate (share of episodes)", fontsize=FI.FS_LABEL, labelpad=2.0)
    style_axes(ax)
    handles = [Patch(facecolor=GREY10, edgecolor=BLACK, linewidth=BAR_EDGE_LW, label="10 km, %s episodes" % FI.fmt_thousands(A["n_episodes"][10])),
               Patch(facecolor=WHITE, edgecolor=BLACK, linewidth=BAR_EDGE_LW, label="25 km, %s episodes" % FI.fmt_thousands(A["n_episodes"][25])),
               Line2D([], [], linestyle="none", marker="|", markersize=7.0, markeredgewidth=1.1, color=BLACK, label="Chance of a joint hit"),
               Line2D([], [], linestyle="none", marker="D", markersize=3.6, markerfacecolor=WHITE, markeredgecolor=BLACK, markeredgewidth=0.6,
                      label="%s, %s and %s episodes" % (PERIOD_SPLIT, FI.fmt_thousands(A["n_episodes_split"][10]), FI.fmt_thousands(A["n_episodes_split"][25])))]
    # v7: first placement; align_top_keys moves the key after drawing so that its left edge lines up with the (a) y tick labels
    leg = ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.02, 1.035), ncol=2, fontsize=FI.FS_LEGEND, frameon=False,
                    borderaxespad=0.0, handlelength=1.6, handleheight=0.8, columnspacing=1.4, labelspacing=0.35, borderpad=0.1)
    leg.set_gid(MH.GID_LEGEND)
    la = FI.panel_letter(ax, "(a)")
    info["a"] = dict(ax=ax, legend=leg, letter=la, ptexts=ptxt)

    # ---------------------------------------------------------------- (b) surge skill
    ax = FI.add_axes_cm(fig, *AX_B)
    d = B["drawn"]
    n = len(d)
    yc = np.arange(n)[::-1].astype(float)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.6, n - 1 + 1.35)
    seas = list(d["sea"])
    for i in range(1, n):
        if seas[i] != seas[i - 1]:
            ax.axhline(0.5 * (yc[i] + yc[i - 1]), color=GRID, linewidth=SEP_LW, linestyle="-", zorder=1.95, gid="separator")   # v8: solid
    off = 0.17
    for i, row in d.iterrows():
        c = sea_hex(row["sea"])
        ax.scatter([row["p95_hit_rate"]], [yc[i] - off], s=S_B, marker="s", facecolor=c, edgecolor=BLACK, linewidth=EDGE_LW, zorder=3.0)
        ax.scatter([row["r_daily"]], [yc[i] + off], s=S_B, marker="o", facecolor=c, edgecolor=BLACK, linewidth=EDGE_LW, zorder=3.1)
    ax.set_yticks(yc)
    ax.set_yticklabels(list(d["name"]))
    ax.tick_params(axis="y", length=0)
    xt = [0.0, 0.5, 1.0]                       # v7: major ticks 0, 0.5, 1 (were 0 to 1 by 0.2, labels about 2 mm apart), minor every 0.1
    ax.set_xticks(xt)
    ax.set_xticklabels([tick_text(v) for v in xt])
    ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax.tick_params(axis="x", which="minor", length=1.5, width=0.5)
    ax.set_xlabel("Surge daily %s, p95 hit rate" % R_SYM, fontsize=FI.FS_LABEL, labelpad=2.0)
    style_axes(ax)
    tr = blended_transform_factory(ax.transAxes, ax.transData)
    fx = lambda xcm: (xcm - AX_B[0]) / AX_B[2]  # noqa: E731
    # v7: column headers line by line, bottom line first, on one common bottom baseline (data y) with one leading (points), so that
    # 'days', 'peaks' and '(days)' share a baseline and every header has the same line spacing; v8: the whole block B_HEAD_EXTRA_PT higher
    head_base = n - 1 + B_HEAD_BASE_Y
    lead_pt = B_HEAD_LEADING * FI.FS_BASE
    cols, by_col, heads = [], [[], [], []], []
    for j, (xcm, lines) in enumerate(zip((B_COL_DAYS_CM, B_COL_NPK_CM, B_COL_PEAK_CM), B_HEAD)):
        for k_, line in enumerate(reversed(lines)):
            t = ax.text(fx(xcm), head_base, line, transform=tr + ScaledTranslation(0.0, (k_ * lead_pt + B_HEAD_EXTRA_PT) / 72.0, fig.dpi_scale_trans),
                        ha="center", va="baseline", fontsize=FI.FS_BASE, clip_on=False)
            cols.append(t)
            by_col[j].append(t)
            heads.append((j, k_, t))
    for i, row in d.iterrows():
        pk = float(row["peak_timing_median_d"])     # printed unrounded (a median of an even peak count may end in .5)
        for j, (xcm, txt) in enumerate(((B_COL_DAYS_CM, FI.fmt_thousands(int(row["n_days"]))), (B_COL_NPK_CM, "%d" % int(row["n_gauge_peaks"])),
                                        (B_COL_PEAK_CM, tick_text(pk)))):
            t = ax.text(fx(xcm), yc[i], txt, transform=tr, ha="center", va="center", fontsize=FI.FS_BASE, clip_on=False)
            cols.append(t)
            by_col[j].append(t)
    handles = [Line2D([], [], linestyle="none", marker="o", markersize=np.sqrt(S_B), markerfacecolor=WHITE, markeredgecolor=BLACK,
                      markeredgewidth=0.6, label="Daily %s" % R_SYM),
               Line2D([], [], linestyle="none", marker="s", markersize=np.sqrt(S_B), markerfacecolor=WHITE, markeredgecolor=BLACK,
                      markeredgewidth=0.6, label="p95 hit rate")]
    # v7: one entry per line (two lines, the line spacing of the (a) key), a block of its own over (b)
    legb = ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.035), ncol=1, fontsize=FI.FS_LEGEND, frameon=False,
                     borderaxespad=0.0, handlelength=1.0, handleheight=0.8, labelspacing=0.35, borderpad=0.1, handletextpad=0.4)
    legb.set_gid(MH.GID_LEGEND)
    lb = FI.panel_letter(ax, "(b)")
    info["b"] = dict(ax=ax, legend=legb, letter=lb, cols=cols, by_col=by_col, yc=yc, heads=heads, head_base=head_base, lead_pt=lead_pt)

    # ---------------------------------------------------------------- (c) to (e) GloFAS against MERRA-2
    df, med = G["df"], G["med"]
    xcat = {False: 0.0, True: 1.0}
    dia = diam_cm(S_ROW2)
    L2 = row2_layout(G, dia)                                  # v7: x limits from the swarm extents and the median bars
    info["row2"] = L2
    log("row 2 layout (v8): natural category %.3f cm and regulated %.3f cm from the left frame (%.3f cm apart), x limits %s; per panel %s" % (
        L2["c0_cm"], L2["c1_cm"], L2["sep_cm"], tuple(round(float(v), 4) for v in L2["xlim"]), json.dumps(L2["per_panel"])))
    gap_cm, len_cm = L2["bar_cm"]
    info["swarm_half_width"], info["median_bars"], info["bars"] = {}, {}, {}
    for key, box, col, ylab, ylim, yt in ROW2_SPECS:
        ax = FI.add_axes_cm(fig, *box)
        ax.set_xlim(*L2["xlim"])
        ax.set_ylim(*ylim)
        upc = 1.0 / L2["sep_cm"]                              # axis units per cm
        # v7: zero line thin light grey dotted, so that a median bar on or near 0 never merges with it
        ax.axhline(0.0, color=ZERO_COLOUR, linewidth=ZERO_LW, linestyle=ZERO_DASH, zorder=1.95, gid="zero_line")
        if key == "d":
            ax.axhline(float(LAG_LIMIT_D), color=REF, linewidth=0.6, linestyle=(0, (1.2, 1.4)), zorder=1.95)
        widths, bars, bar_artists = [], {}, []
        for reg in (False, True):
            s = df[df["regulated"] == reg]
            grp = "regulated" if reg else "natural"
            xs = xcat[reg] + L2["off"][(key, reg)] * upc
            widths.append(float(np.max(np.abs(xs - xcat[reg]))))
            for (_, row), x in zip(s.iterrows(), xs):
                ax.scatter([x], [row[col]], s=S_ROW2, marker="^" if row["at_limit"] else "o", facecolor=sea_hex(row["sea"]),
                           edgecolor=BLACK, linewidth=EDGE_LW, zorder=3.0, gid="swarm_" + grp)
            m = med[reg][col]
            # v7: one bar at the median height, BAR_GAP_PT right of the rightmost marker edge of the group's own swarm (same gap in
            # every panel and group), BAR_LEN_PT long, BAR_LW wide, butt caps, above the markers and the reference lines
            bx0 = xcat[reg] + (L2["ext"][(key, reg)][1] + gap_cm) * upc
            bx1 = bx0 + len_cm * upc
            ln_, = ax.plot([bx0, bx1], [m, m], color=BLACK, linewidth=BAR_LW, solid_capstyle="butt", zorder=4.0, gid="median_%s" % grp)
            bar_artists.append(ln_)
            bars[grp] = dict(y=float(m), x=(round(float(bx0), 4), round(float(bx1), 4)))
        info["swarm_half_width"][key] = widths
        info["median_bars"][key] = bars
        info["bars"][key] = bar_artists
        ax.set_xticks([0.0, 1.0])
        ax.set_xticklabels(["Natural\n%d mouths" % med[False]["n"], "Regulated\n%d mouths" % med[True]["n"]])
        ax.tick_params(axis="x", length=0, pad=3.0)
        ax.set_yticks(yt)
        ax.set_yticklabels([tick_text(v) for v in yt])
        ax.set_ylabel(ylab, fontsize=FI.FS_LABEL, labelpad=1.8)     # v7: 1.8 pt (was 2.5)
        style_axes(ax)
        lt = FI.panel_letter(ax, "(%s)" % key)
        info[key] = dict(ax=ax, letter=lt)

    # shared key between the rows: sea colours (panels (b) to (e)), group median, lag at the search limit
    handles = [Line2D([], [], linestyle="none", marker="o", markersize=np.sqrt(S_ROW2) + 0.6, markerfacecolor=sea_hex(s), markeredgecolor=BLACK,
                      markeredgewidth=EDGE_LW, label=FI.sea_display(s)) for s in FI.SEA_ORDER]
    med_handle = Line2D([], [], color=BLACK, linewidth=BAR_LW, solid_capstyle="butt", label="Group median")
    handles += [med_handle,
                Line2D([], [], linestyle="none", marker="^", markersize=np.sqrt(S_ROW2) + 0.6, markerfacecolor=WHITE, markeredgecolor=BLACK,
                       markeredgewidth=EDGE_LW, label="Lag at search limit (%d days)" % LAG_LIMIT_D)]     # v8: 'days' (v7 'd')
    legk = fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.5, KEY_Y_CM_START / H_CM), ncol=6, fontsize=FI.FS_LEGEND, frameon=False,
                      handlelength=KEY_HANDLE_LEN, columnspacing=1.5, handletextpad=0.45, borderpad=0.1, borderaxespad=0.0,
                      handler_map={med_handle: HandlerMedianBar()})
    legk.set_gid(MH.GID_LEGEND)
    info["key"] = legk
    info["b_columns"] = spread_b_columns(fig, info, log)     # v5: equal gaps between the (b) frame, the three columns and the outer frame
    info["top_keys"] = align_top_keys(fig, info, log)        # v7: (a) key aligned with the (a) y tick labels, apart from the (b) key
    # centre the key in the gap between the lowest row 1 label (x tick labels, x labels) and the highest row 2 frame (v3)
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    row1 = [info["a"]["ax"], info["b"]["ax"]]
    above = min(min(ax_.xaxis.label.get_window_extent(ren).y0 for ax_ in row1),
                min(t.get_window_extent(ren).y0 for ax_ in row1 for t in ax_.get_xticklabels() if t.get_text()))
    below = max(info[k_]["ax"].get_window_extent(ren).y1 for k_ in ("c", "d", "e"))
    y_mid = 0.5 * (above + below) / fig.canvas.get_width_height()[1]
    legk.set_bbox_to_anchor((0.5, y_mid), transform=fig.transFigure)
    info["key_y_cm"] = y_mid * H_CM
    FI.outer_frame(fig)                                       # v4: outer frame as in Figures 1, 2 and 3 (p2_map_helpers.outer_frame)
    return fig, info


def align_top_keys(fig, info, log):
    """v7: the (a) key and the (b) key must read as two blocks, not as one line. The (a) key is moved so that the left edge of its first
    handle lines up with the left edge of the (a) y tick labels; the (b) key stands in two lines over (b). Measured on the rendered
    figure: the left alignment (within 1 px) and the free space between the right end of the (a) key content and the left end of the
    (b) key content (at least KEYS_MIN_GAP_CM); the text rows of the two keys are recorded (baselines in px)."""
    ax, leg, legb = info["a"]["ax"], info["a"]["legend"], info["b"]["legend"]
    dpi = fig.dpi
    pad = leg.borderpad * FI.FS_LEGEND * dpi / 72.0
    padb = legb.borderpad * FI.FS_LEGEND * dpi / 72.0
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    x_lab = min(t.get_window_extent(ren).x0 for t in ax.get_yticklabels() if t.get_visible() and t.get_text())
    le = leg.get_window_extent(ren)
    bb = ax.get_window_extent(ren)
    x_anchor = -0.02 + ((x_lab - pad) - le.x0) / bb.width
    leg.set_bbox_to_anchor((x_anchor, 1.035), transform=ax.transAxes)
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    le, lb = leg.get_window_extent(ren), legb.get_window_extent(ren)
    misalign_px = float((le.x0 + pad) - x_lab)
    gap_cm = float((lb.x0 + padb) - (le.x1 - pad)) / dpi * 2.54
    rows_a = sorted({round(float(t.get_window_extent(ren).y0), 1) for t in leg.get_texts()})
    rows_b = sorted({round(float(t.get_window_extent(ren).y0), 1) for t in legb.get_texts()})
    ok = abs(misalign_px) <= 1.0 and gap_cm >= KEYS_MIN_GAP_CM - 1e-9
    log("top keys (v7): (a) key anchor x %.4f (axes fraction), left edge %.1f px from the (a) y tick labels; free space from the (a) key "
        "to the (b) key %.2f cm (at least %.2f); text rows (bottom px) (a) %s, (b) %s -> %s" % (
            x_anchor, misalign_px, gap_cm, KEYS_MIN_GAP_CM, rows_a, rows_b, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("top keys: misalignment %.1f px, gap %.2f cm" % (misalign_px, gap_cm))
    return dict(anchor_x=round(float(x_anchor), 4), misalign_px=round(misalign_px, 1), gap_cm=round(gap_cm, 3),
                a_left_cm=round(float(le.x0 + pad) / dpi * 2.54, 3), a_right_cm=round(float(le.x1 - pad) / dpi * 2.54, 3),
                b_left_cm=round(float(lb.x0 + padb) / dpi * 2.54, 3), b_right_cm=round(float(lb.x1 - padb) / dpi * 2.54, 3))


def spread_b_columns(fig, info, log):
    """v5: place the three text columns of panel (b) so that the four gaps (right spine of (b) to the first column, between the columns,
    last column to the inner edge of the outer frame stroke) are equal; each column is as wide as its widest text (the header). Measured
    on the rendered figure, set, and measured again (the gaps must agree within 1 px and be at least B_MIN_GAP_MM)."""
    ax, by_col = info["b"]["ax"], info["b"]["by_col"]
    dpi = fig.dpi

    def measure():
        fig.canvas.draw()
        ren = fig.canvas.get_renderer()
        bb = ax.get_window_extent(ren)
        left = bb.x1 + 0.5 * ax.spines["right"].get_linewidth() * dpi / 72.0
        right = fig.canvas.get_width_height()[0] - (MH.FRAME_LW + 0.4) * dpi / 72.0
        ext = [(min(t.get_window_extent(ren).x0 for t in c), max(t.get_window_extent(ren).x1 for t in c)) for c in by_col]
        return bb, left, right, ext

    bb, left, right, ext = measure()
    w = [b - a for a, b in ext]
    g = (right - left - sum(w)) / 4.0
    x, centres = left, []
    for wj in w:
        centres.append(x + g + 0.5 * wj)
        x += g + wj
    for c, xc in zip(by_col, centres):
        for t in c:
            t.set_x((xc - bb.x0) / bb.width)
    bb, left, right, ext = measure()
    edges = [left] + [v for a, b in ext for v in (a, b)] + [right]
    gaps = [edges[2 * i + 1] - edges[2 * i] for i in range(4)]
    gaps_mm = [round(float(v) / dpi * 25.4, 2) for v in gaps]
    centres_cm = [round(float(0.5 * (a + b)) / dpi * 2.54, 3) for a, b in ext]
    ok = max(gaps) - min(gaps) <= 1.0 and min(gaps_mm) >= B_MIN_GAP_MM
    log("panel (b) text columns (v5): centres %s cm, widths %s mm, gaps (frame, columns, outer frame) %s mm -> %s" % (
        centres_cm, [round(float(v) / dpi * 25.4, 2) for v in w], gaps_mm, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("panel (b) text columns: gaps %s mm not equal or below %.1f mm" % (gaps_mm, B_MIN_GAP_MM))
    return dict(centres_cm=centres_cm, gaps_mm=gaps_mm, widths_mm=[round(float(v) / dpi * 25.4, 2) for v in w])


# ------------------------------------------------------------------------------------------------ layout checks
def check_letters(fig, info, log):
    """Render comparison under each panel letter box: the pixels under the box must not change when the data artists of its axes are
    hidden, and no data artist of the axes may meet the box (p2_map_helpers.data_hits). New in v2: no y tick mark or tick label of the
    axes may meet the box (the box overlaps the left spine, where the tick marks are drawn)."""
    out, ok_all = {}, True
    for key in ("a", "b", "c", "d", "e"):
        ax, t = info[key]["ax"], info[key]["letter"]
        _, _, _, data = MH._classify(ax)
        vis = {id(a): a.get_visible() for a in data}
        try:
            for a in data:
                a.set_visible(False)
            Bk = MH._render(fig)
        finally:
            for a in data:
                a.set_visible(vis[id(a)])
        Dr = MH._render(fig)
        ren = fig.canvas.get_renderer()
        H = fig.canvas.get_width_height()[1]
        bb = t.get_bbox_patch().get_window_extent(ren)
        rs = slice(max(int(np.floor(H - bb.y1)) - 1, 0), int(np.ceil(H - bb.y0)) + 1)
        cs = slice(max(int(np.floor(bb.x0)) - 1, 0), int(np.ceil(bb.x1)) + 1)
        n_px = int(np.any(Bk[rs, cs] != Dr[rs, cs], axis=-1).sum())
        hits = MH.data_hits(ax, bb, pad=1.0)
        tick_hits = []
        y0v, y1v = sorted(ax.get_ylim())
        tick_len = float(ax.yaxis.get_major_ticks()[0].tick1line.get_markersize()) if ax.yaxis.get_major_ticks() else 0.0
        for v, lab in zip(ax.get_yticks(), ax.get_yticklabels()):
            if not (y0v - 1e-9 <= v <= y1v + 1e-9):
                continue
            yd = ax.transData.transform((ax.get_xlim()[0], v))[1]
            if tick_len > 0 and bb.y0 - 2.0 <= yd <= bb.y1 + 2.0:
                tick_hits.append(("tick", tick_text(v)))
            if lab.get_visible() and lab.get_text():
                e = lab.get_window_extent(ren)
                if min(e.x1, bb.x1) - max(e.x0, bb.x0) > -1.0 and min(e.y1, bb.y1) - max(e.y0, bb.y0) > -1.0:
                    tick_hits.append(("label", lab.get_text()))
        ok = n_px == 0 and hits == 0 and not tick_hits
        ok_all &= ok
        out["(%s)" % key] = dict(n_data_px=n_px, n_data_hits=hits, n_tick_hits=len(tick_hits), ok=bool(ok))
        log("panel letter (%s): data px %d, data hits %d, tick contacts %d %s -> %s" % (key, n_px, hits, len(tick_hits), tick_hits[:3], "ok" if ok else "NOT OK"))
    return dict(letters=out, ok=bool(ok_all))


def check_texts(fig, info, log):
    """No two drawn texts overlap; no text meets the frame of an axes other than as an annotation of that axes (panel letters, the p
    values of panel (a)); legends stay clear of every axes frame and of every tick and axis label; every text inside the figure."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    texts = MH.live_texts(fig)
    ext = [(t, t.get_window_extent(ren)) for t in texts]
    overlaps = []
    for (t1, e1), (t2, e2) in combinations(ext, 2):
        if e1.width > 0 and e2.width > 0 and e1.overlaps(e2):
            ix = min(e1.x1, e2.x1) - max(e1.x0, e2.x0)
            iy = min(e1.y1, e2.y1) - max(e1.y0, e2.y0)
            if ix > 0.5 and iy > 0.5:
                overlaps.append((t1.get_text().replace("\n", " "), t2.get_text().replace("\n", " ")))
    axes = [info[k]["ax"] for k in ("a", "b", "c", "d", "e")]
    own_annot = set()
    for k in ("a", "b", "c", "d", "e"):
        own_annot.add(id(info[k]["letter"]))
    for t in info["a"]["ptexts"]:
        own_annot.add(id(t))
    frame_hits = []
    for t, e in ext:
        for ax in axes:
            bb = ax.get_window_extent(ren)
            ix = min(e.x1, bb.x1) - max(e.x0, bb.x0)
            iy = min(e.y1, bb.y1) - max(e.y0, bb.y0)
            if ix > 0.5 and iy > 0.5 and not (t.axes is ax and id(t) in own_annot):
                frame_hits.append((t.get_text().replace("\n", " ")[:30], axes.index(ax)))
    leg_hits = []
    for name, lg in (("a", info["a"]["legend"]), ("b", info["b"]["legend"]), ("key", info["key"])):
        lb = lg.get_window_extent(ren)
        for ax in axes:
            bb = ax.get_window_extent(ren)
            if min(lb.x1, bb.x1) - max(lb.x0, bb.x0) > 0.5 and min(lb.y1, bb.y1) - max(lb.y0, bb.y0) > 0.5:
                leg_hits.append((name, axes.index(ax)))
        for ax in axes:                      # legend boxes against every tick label and axis label outside the legend
            for t in ax.get_xticklabels() + ax.get_yticklabels() + [ax.xaxis.label, ax.yaxis.label]:
                if t.get_visible() and t.get_text().strip():
                    e = t.get_window_extent(ren)
                    if min(lb.x1, e.x1) - max(lb.x0, e.x0) > 0.5 and min(lb.y1, e.y1) - max(lb.y0, e.y0) > 0.5:
                        leg_hits.append((name, t.get_text()))
        for t in info["b"]["cols"]:
            e = t.get_window_extent(ren)
            if min(lb.x1, e.x1) - max(lb.x0, e.x0) > 0.5 and min(lb.y1, e.y1) - max(lb.y0, e.y0) > 0.5:
                leg_hits.append((name, t.get_text()))
    Wpx, Hpx = fig.canvas.get_width_height()
    margins = [min(e.x0, e.y0, Wpx - e.x1, Hpx - e.y1) for _, e in ext]
    # smallest vertical gaps between the shared key and its neighbours (row 1 x labels above, row 2 frames below)
    kb = info["key"].get_window_extent(ren)
    above = min(min(ax.xaxis.label.get_window_extent(ren).y0 for ax in axes[:2]),
                min(t.get_window_extent(ren).y0 for ax in axes[:2] for t in ax.get_xticklabels() if t.get_text()))
    below = max(ax.get_window_extent(ren).y1 for ax in axes[2:])
    key_gaps = (round(float(above - kb.y1), 1), round(float(kb.y0 - below), 1))
    res = dict(n_texts=len(ext), n_overlaps=len(overlaps), overlaps=overlaps[:10], n_frame_hits=len(frame_hits), frame_hits=frame_hits[:10],
               n_legend_hits=len(leg_hits), legend_hits=leg_hits[:10], min_margin_px=round(float(min(margins)), 1), key_gaps_px=key_gaps,
               ok=bool(not overlaps and not frame_hits and not leg_hits and min(margins) >= 2.0 and min(key_gaps) >= 4.0))
    log("text checks: %d texts, overlaps %d %s, frame hits %d %s, legend hits %d %s, smallest margin %.1f px, key gaps above and below %s px -> %s" % (
        res["n_texts"], res["n_overlaps"], overlaps[:4], res["n_frame_hits"], frame_hits[:4], res["n_legend_hits"], leg_hits[:4],
        res["min_margin_px"], key_gaps, "ok" if res["ok"] else "NOT OK"))
    return res


def check_bar_texts(info, log):
    """The p texts of panel (a) meet no bar, tick or marker of panel (a) other than by touching their own row's space."""
    ax = info["a"]["ax"]
    ren = ax.figure.canvas.get_renderer()
    bad = []
    for t in info["a"]["ptexts"]:
        e = t.get_window_extent(ren)
        for p in ax.patches:
            pe = p.get_window_extent(ren)
            if min(e.x1, pe.x1) - max(e.x0, pe.x0) > 0.5 and min(e.y1, pe.y1) - max(e.y0, pe.y0) > 0.5:
                bad.append((t.get_text(), "bar"))
        for ln in ax.lines:
            v = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
            if ln.get_marker() not in (None, "None", "none", "", " "):
                r = 0.5 * ln.get_markersize() * ax.figure.dpi / 72.0
                if np.any((v[:, 0] >= e.x0 - r) & (v[:, 0] <= e.x1 + r) & (v[:, 1] >= e.y0 - r) & (v[:, 1] <= e.y1 + r)):
                    bad.append((t.get_text(), "marker"))
            elif len(v) > 1 and MH.seg_box_hit(v[:-1], v[1:], e, 0.5).any():
                bad.append((t.get_text(), "line"))
    log("panel (a) p texts against bars, markers and lines: %d contacts %s" % (len(bad), bad[:4]))
    return dict(n_contacts=len(bad), contacts=bad[:8], ok=not bad)


def check_median_bars(fig, info, log):
    """v7, on the rendered figure, panels (c) to (e): every median bar keeps at least BAR_CLEAR_MIN_PT from every marker edge (distance
    from the bar path minus the marker radius and half the bar width); the gap from the rightmost marker edge of its own swarm to the
    start of the bar is BAR_GAP_PT (within 0.5 px) in every panel and group (the same offset in the three panels); the bar lies wholly
    outside the x extent of the other group's swarm, the free space from the bar to the other group's nearest marker edge is at least
    MIN_FOREIGN_RATIO times its gap to its own swarm, and the bar centre lies nearer its own category than the other one; bars and
    markers keep at least SPINE_CLEAR_CM from the axes frame."""
    fig.canvas.draw()
    dpi = fig.dpi
    rad_px = 0.5 * diam_cm(S_ROW2) / 2.54 * dpi
    half_lw = 0.5 * BAR_LW * dpi / 72.0
    need_px = BAR_CLEAR_MIN_PT * dpi / 72.0
    gap_nom = BAR_GAP_PT * dpi / 72.0
    out, ok_all, own_gaps_pt = {}, True, []
    for key in ("c", "d", "e"):
        ax = info[key]["ax"]
        grp_pts = {}
        for c in ax.collections:
            g = str(c.get_gid() or "")
            if g.startswith("swarm_"):
                grp_pts.setdefault(g[len("swarm_"):], []).append(c.get_offset_transform().transform(c.get_offsets()))
        grp_pts = {g: np.vstack(v) for g, v in grp_pts.items()}
        pts = np.vstack(list(grp_pts.values()))
        if len(pts) != len(ax.collections):
            raise AssertionError("panel (%s): %d swarm markers tagged, %d collections" % (key, len(pts), len(ax.collections)))
        bb = ax.get_window_extent()
        spine_px = SPINE_CLEAR_CM / 2.54 * dpi
        xt = ax.transData.transform(np.array([[0.0, 0.0], [1.0, 0.0]]))[:, 0]      # category ticks natural (0) and regulated (1) in px
        n_bad, grp_out = 0, {}
        markers_in_frame = bool(np.all(pts[:, 0] - rad_px >= bb.x0 + spine_px - 1.0) and np.all(pts[:, 0] + rad_px <= bb.x1 - spine_px + 1.0))
        for ln in info["bars"][key]:
            grp = str(ln.get_gid())[len("median_"):]
            other = "regulated" if grp == "natural" else "natural"
            (xa, y0), (xb, _) = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
            x0, x1 = min(xa, xb), max(xa, xb)
            xc = 0.5 * (x0 + x1)
            dx = np.maximum(0.0, np.maximum(x0 - pts[:, 0], pts[:, 0] - x1))
            dy = np.abs(pts[:, 1] - y0)
            clear = float(np.min(np.hypot(dx, dy) - rad_px - half_lw))
            po, pf = grp_pts[grp], grp_pts[other]
            own_gap = float(x0 - (po[:, 0].max() + rad_px))
            own_gaps_pt.append(own_gap / dpi * 72.0)
            f_lo, f_hi = float(pf[:, 0].min() - rad_px), float(pf[:, 0].max() + rad_px)
            inside_other = bool(min(x1, f_hi) - max(x0, f_lo) > 0.0)
            foreign = float(min(abs(f_lo - x1), abs(x0 - f_hi)))
            ratio = foreign / own_gap if own_gap > 0 else 0.0
            own_tick, other_tick = xt[0 if grp == "natural" else 1], xt[1 if grp == "natural" else 0]
            nearer_own = bool(abs(xc - own_tick) < abs(xc - other_tick))
            in_frame = bool(x1 <= bb.x1 - spine_px + 1.0)
            ok_g = (clear >= need_px - 1e-6 and abs(own_gap - gap_nom) <= 0.5 and not inside_other and ratio >= MIN_FOREIGN_RATIO - 1e-6
                    and nearer_own and in_frame)
            grp_out[grp] = dict(median=round(float(ax.transData.inverted().transform((xc, y0))[1]), 4),
                                gap_to_own_swarm_pt=round(own_gap / dpi * 72.0, 2), min_marker_clearance_pt=round(clear / dpi * 72.0, 2),
                                inside_other_swarm=inside_other, free_to_other_swarm_cm=round(foreign / dpi * 2.54, 3), ratio=round(ratio, 2),
                                centre_on_axis=round(float((xc - xt[0]) / (xt[1] - xt[0])), 3), nearer_own_category=nearer_own,
                                right_frame_clearance_cm=round(float(bb.x1 - x1) / dpi * 2.54, 3), ok=bool(ok_g))
            n_bad += 0 if ok_g else 1
        ok = n_bad == 0 and markers_in_frame
        ok_all &= ok
        out[key] = dict(ok=bool(ok), markers_in_frame=markers_in_frame, groups=grp_out,
                        left_marker_clearance_cm=round(float(pts[:, 0].min() - rad_px - bb.x0) / dpi * 2.54, 3))
    same_gap = bool(max(own_gaps_pt) - min(own_gaps_pt) <= 0.5 * 72.0 / dpi * 2.0)
    ok_all &= same_gap
    log("median bars against markers, own swarm, other group and frames (v7): %s; own gaps %s pt (same in all panels: %s) -> %s" % (
        json.dumps(out), [round(v, 2) for v in own_gaps_pt], same_gap, "ok" if ok_all else "NOT OK"))
    return dict(panels=out, own_gaps_pt=[round(v, 2) for v in own_gaps_pt], same_gap=same_gap, ok=bool(ok_all))


def check_b_headers(fig, info, log):
    """v7: the (b) column headers stand on one common bottom baseline and every header has the same line advance. Measured from the
    drawn texts (baseline anchors in px, va='baseline'): the bottom lines of the three headers within 0.1 px of each other, every line
    advance within 0.1 px of B_HEAD_LEADING x FS_BASE."""
    fig.canvas.draw()
    dpi = fig.dpi
    base = {}
    for j, k_, t in info["b"]["heads"]:
        base.setdefault(j, {})[k_] = float(t.get_transform().transform(t.get_position())[1])
    bottoms = [base[j][0] for j in sorted(base)]
    adv = [base[j][k_] - base[j][k_ - 1] for j in sorted(base) for k_ in range(1, len(base[j]))]
    lead_px = info["b"]["lead_pt"] * dpi / 72.0
    # v8: free space between the header block (lowest ink box of the bottom header lines) and the first value row (highest ink box)
    ren = fig.canvas.get_renderer()
    head_ids = {id(t) for _, _, t in info["b"]["heads"]}
    head_low = min(t.get_window_extent(ren).y0 for _, k_, t in info["b"]["heads"] if k_ == 0)
    vals = [t for t in info["b"]["cols"] if id(t) not in head_ids]
    top_row_y = max(float(t.get_position()[1]) for t in vals)
    val_high = max(t.get_window_extent(ren).y1 for t in vals if abs(float(t.get_position()[1]) - top_row_y) < 1e-9)
    gap_pt = float(head_low - val_high) / dpi * 72.0
    n_lines = sorted({len(v) for v in base.values()})
    ok = (max(bottoms) - min(bottoms) <= 0.1 and all(abs(a - lead_px) <= 0.1 for a in adv) and gap_pt >= B_HEAD_EXTRA_PT + 1.0
          and n_lines == [2])
    res = dict(bottom_baselines_px=[round(v, 2) for v in bottoms], line_advance_pt=sorted({round(a / dpi * 72.0, 2) for a in adv}),
               gap_to_first_row_pt=round(gap_pt, 2), header_lines=n_lines, ok=bool(ok))
    log("panel (b) headers (v8): bottom baselines %s px, line advances %s pt, lines per header %s, free space to the first value row "
        "%.2f pt (at least %.1f) -> %s" % (res["bottom_baselines_px"], res["line_advance_pt"], n_lines, gap_pt, B_HEAD_EXTRA_PT + 1.0,
                                          "ok" if ok else "NOT OK"))
    return res


def check_frame(fig, info, log):
    """v4: every drawn text clear of the outer frame stroke (p2_map_helpers.assert_clear_of_frame, as Figures 1 and 3), and every axes
    frame and key box at least FRAME_AXES_GAP_CM inside the inner edge of the stroke."""
    fr = MH.assert_clear_of_frame(fig, log=log)
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    Wpx, Hpx = fig.canvas.get_width_height()
    inner = (MH.FRAME_LW + 0.4) * fig.dpi / 72.0
    need = FRAME_AXES_GAP_CM / 2.54 * fig.dpi
    boxes = [("(%s)" % k, info[k]["ax"].get_window_extent(ren)) for k in ("a", "b", "c", "d", "e")]
    boxes += [("key (a)", info["a"]["legend"].get_window_extent(ren)), ("key (b)", info["b"]["legend"].get_window_extent(ren)),
              ("shared key", info["key"].get_window_extent(ren))]
    gaps = {n: round(float(min(e.x0, e.y0, Wpx - e.x1, Hpx - e.y1) - inner) / fig.dpi * 2.54, 3) for n, e in boxes}
    ok = min(gaps.values()) >= FRAME_AXES_GAP_CM - 1e-9
    log("outer frame: inner edge %.1f px from the figure edge; axes and keys to the inner edge (cm) %s; texts smallest margin %s px -> %s" % (
        inner, gaps, fr["min_margin_px"], "ok" if ok else "NOT OK"))
    return dict(text_clearance=fr, axes_key_gap_cm=gaps, min_axes_key_gap_cm=min(gaps.values()), ok=bool(ok), need_px=round(need, 1))


# ------------------------------------------------------------------------------------------------ values table
def values_rows(A, B, G, D, SD):
    rows = []
    src_c, src_s, src_g = P4_REL["consistency"], P4_REL["surge_skill"], P4_REL["glofas"]      # v9: the r2 tables of the P4 rerun
    for rec in A["rows"]:
        base = dict(panel="a", item=rec["variable"], radius_km=rec["radius_km"], period=rec["period"], member="MERRA-2", sea="", dam_class="",
                    hyriv="", gauge="")
        drawn_main = rec["period"] == PERIOD_ALL
        rows.append(dict(base, quantity="hit_rate", value=rec["hit_rate"], unit="share of episodes", n=rec["n_episodes"],
                         drawn=("bar (%s)" % ("grey" if rec["radius_km"] == 10 else "white")) if drawn_main else "open diamond",
                         source="%s, %s" % (src_c, "summary row hit_rate (asserted equal to the episode mean)" if rec["variable"] in ("Q and S", "Q and TWLd")
                                              else "episode rows, mean of the column %s" % dict((l, c) for l, c, _ in VARS)[rec["variable"]])))
        rows.append(dict(base, quantity="n_hits", value=rec["n_hits"], unit="episodes", n=rec["n_episodes"], drawn="no", source=src_c))
        if "chance_rate" in rec:
            rows.append(dict(base, quantity="chance_rate", value=rec["chance_rate"], unit="share of episodes", n=rec["n_episodes"],
                             drawn="tick" if drawn_main else "no", source="%s, summary row chance_rate" % src_c))
            rows.append(dict(base, quantity="p_perm", value=rec["p_perm"], unit="probability", n=rec["B_perm"],
                             drawn=("text '%s' (p italic)" % p_text(rec, "p")) if drawn_main else "no",
                             source="%s, summary row p_perm (n is B_perm; the floor 1 / (B + 1) is %s)" % (src_c, tick_text(rec["p_floor"]))))
            rows.append(dict(base, quantity="poisson_binomial_expectation", value=rec["poisson_binomial_expectation"], unit="episodes",
                             n=rec["n_episodes"], drawn="no", source="%s, summary row" % src_c))
            rows.append(dict(base, quantity="p_poisson_binomial", value=rec["p_poisson_binomial"], unit="probability", n=rec["n_episodes"],
                             drawn="no", source="%s, summary row" % src_c))
    for r in RADII:
        rows.append(dict(panel="a", item="catalogue events within the radius", radius_km=r, period=PERIOD_ALL, member="", sea="", dam_class="",
                         hyriv="", gauge="", quantity="n_events", value=A["n_events"][r], unit="events", n="", drawn="no",
                         source="%s, counts" % P4_REL["consistency"].replace(".csv", "_meta.json")))
        rows.append(dict(panel="a", item="episodes in the split", radius_km=r, period=PERIOD_SPLIT, member="", sea="", dam_class="",
                         hyriv="", gauge="", quantity="n_episodes", value=A["n_episodes_split"][r], unit="episodes", n="", drawn="key text",
                         source="%s, episode rows with the year of the first event in 2007 to 2015" % src_c))
    # v9: the check rows come from the calendar-day count of script 81 v3, which reproduces the r2 table (asserted); the reading A,
    # reading B and '>' rows of v4 to v8 and the erratum tag of the Samsun rows are gone
    src_chk = ("recompute in code/92 (v9: the calendar-day count of script 81 v3, asserted equal to %s) from cache/p2_mouth_series_v2.npz "
               "(S_p1, W1) and surge_gesla_v2.npz, both SHA-256 equal to the inputs of %s" % (src_s, SURGE_META_REL))
    for _, g in B["drawn"].iterrows():
        base = dict(panel="b", item=g["name"], radius_km="", period="W1 common days", member="", sea=g["sea"], dam_class="",
                    hyriv=int(g["mouth_hyriv"]), gauge=g["gauge"])
        chk = SD["gauges"][g["gauge"]]
        for q, unit, dr in (("r_daily", "correlation", "circle"), ("p95_hit_rate", "share of gauge peaks", "square"),
                            ("n_days", "days", "text (Common days)"), ("n_gauge_peaks", "peaks", "text (Gauge peaks)"),
                            ("peak_timing_median_d", "d (GTSM surge peak day minus gauge peak day; positive when the model peak comes later)",
                             "text (Peak lag (days), unrounded)"),
                            ("km", "km (gauge to the P1 station of the mouth)", "no")):
            v = int(g[q]) if q in ("n_days", "n_gauge_peaks") else float(g[q])      # counts as integers (v3)
            rows.append(dict(base, quantity=q, value=v, unit=unit, n=int(g["n_days"]), drawn=dr, source=src_s))
        for q, v, unit in (("n_hits_table_count", chk["count"]["n_hits"], "gauge peaks"),
                           ("n_common_days_at_model_p95", chk["n_ties"], "days"),
                           ("n_non_unit_steps_between_common_days", chk["n_non_unit_steps"], "steps"),
                           ("largest_step_between_common_days", chk["largest_step_d"], "d"),
                           ("span_first_to_last_common_day", chk["span_days"], "days"),
                           ("first_common_day", chk["first_common"], "date"), ("last_common_day", chk["last_common"], "date")):
            rows.append(dict(base, quantity=q, value=v, unit=unit, n=chk["n_common"], drawn="no", source=src_chk))
    for _, g in B["omitted"].iterrows():
        rows.append(dict(panel="b", item=GAUGE_NAMES[g["gauge"]], radius_km="", period="W1 common days", member="", sea=g["sea"], dam_class="",
                         hyriv=int(g["mouth_hyriv"]), gauge=g["gauge"], quantity="omitted", value="", unit="", n=int(g["n_valid_days_w1"]),
                         drawn="no", source="%s, note: %s; n is n_valid_days_w1 of tables/p2_gesla_gauges_v1.csv" % (src_s, g["note"])))
    panel_of = {"r_daily": "c", "xcorr_lag_d": "d", WY_G_MINUS_M: "e"}
    unit_of = {"r_daily": "correlation", "xcorr_lag_d": "d (GloFAS v4 later than MERRA-2 when positive)",
               WY_G_MINUS_M: "d (GloFAS v4 minus MERRA-2; GloFAS v4 later than MERRA-2 when positive)",
               "wy_max_day_diff_median": "d (MERRA-2 minus GloFAS v4, as in the P4 table)"}
    src_neg = "%s, minus wy_max_day_diff_median (sign flipped by this script, v3)" % src_g
    for _, g in G["df"].iterrows():
        dc = "regulated" if g["regulated"] else "natural"
        for q, p in panel_of.items():
            rows.append(dict(panel=p, item=g["river"], radius_km="", period="W1", member="MERRA-2 and GloFAS v4", sea=g["sea"], dam_class=dc,
                             hyriv=int(g["hyriv"]), gauge="", quantity=q, value=float(g[q]), unit=unit_of[q], n=int(g["n_days"]),
                             drawn="triangle" if g["at_limit"] else "circle", source=src_neg if q == WY_G_MINUS_M else src_g))
        rows.append(dict(panel="e", item=g["river"], radius_km="", period="W1", member="MERRA-2 and GloFAS v4", sea=g["sea"], dam_class=dc,
                         hyriv=int(g["hyriv"]), gauge="", quantity="wy_max_day_diff_median", value=float(g["wy_max_day_diff_median"]),
                         unit=unit_of["wy_max_day_diff_median"], n=int(g["n_days"]), drawn="no (drawn negated as %s)" % WY_G_MINUS_M, source=src_g))
        rows.append(dict(panel="c", item=g["river"], radius_km="", period="W1", member="MERRA-2 and GloFAS v4", sea=g["sea"], dam_class=dc,
                         hyriv=int(g["hyriv"]), gauge="", quantity="r_at_lag", value=float(g["r_at_lag"]), unit="correlation", n=int(g["n_days"]),
                         drawn="no", source=src_g))
    for reg in (False, True):
        m = G["med"][reg]
        dc = "regulated" if reg else "natural"
        for q, p in panel_of.items():
            rows.append(dict(panel=p, item="group median", radius_km="", period="W1", member="MERRA-2 and GloFAS v4", sea="", dam_class=dc,
                             hyriv="", gauge="", quantity=q + " median", value=m[q], unit=unit_of[q], n=m["n"],
                             drawn="bar right of the swarm (v7)", source="%s, median over the mouths of the class (this script)" % (
                                 src_neg if q == WY_G_MINUS_M else src_g)))
        rows.append(dict(panel="e", item="group median", radius_km="", period="W1", member="MERRA-2 and GloFAS v4", sea="", dam_class=dc,
                         hyriv="", gauge="", quantity="wy_max_day_diff_median median", value=m["wy_max_day_diff_median"],
                         unit=unit_of["wy_max_day_diff_median"], n=m["n"], drawn="no (drawn negated)",
                         source="%s, median over the mouths of the class (this script)" % src_g))
        for lag, cnt in G["lag_counts"][dc].items():
            rows.append(dict(panel="d", item="mouths per lag", radius_km="", period="W1", member="MERRA-2 and GloFAS v4", sea="", dam_class=dc,
                             hyriv="", gauge="", quantity="n_mouths_at_lag_%d_d" % lag, value=cnt, unit="mouths", n=m["n"], drawn="no (count of the markers)",
                             source="%s, count of xcorr_lag_d (this script)" % src_g))
    return rows


VALUE_DEFS = {
    "panel": "panel letter of figure 13 (IJC batch, provisional number)",
    "quantity": "name of the number; P4 column names where the number is copied from a P4 table; n_hits_table_count (hits of the "
                "calendar-day count of this script, which reproduces the P4 table), n_common_days_at_model_p95 (common days on which the "
                "model equals its p95; the rule of script 81 and of the meta, 'reaches', at or above, counts such a tie as a hit) and the "
                "step and day rows are the check of this script (not drawn); wy_max_day_diff_glofas_minus_merra2 (drawn in panel e) is "
                "minus wy_max_day_diff_median of the P4 table (GloFAS v4 minus MERRA-2, positive when the GloFAS v4 maximum comes later)",
    "item": "variable (panel a), gauge display name (panel b), river name of the mouth in Turkish spelling (panels c to e), group median or count",
    "radius_km": "radius of the consistency check around the set A mouths (10 km primary, 25 km sensitivity)",
    "period": "episode period of the consistency check (2006 to 2023, split 2007 to 2015 by the year of the first event of the episode); W1 for panels b to e",
    "member": "discharge member (the P4 tables hold the primary configuration S00 with member merra2 only)",
    "sea": "sea label (sea_r2) of the gauge (tables/p2_gesla_gauges_v1.csv) or of the mouth (tables/p2_outlets_master_v4.csv)",
    "dam_class": "natural (dam_flag 0) or regulated (dam_flag 1) in %s, equal to the master table v4" % P4_REL["glofas"],
    "hyriv": "HydroRIVERS id of the mouth (panel b: the nearest set A mouth of the gauge)",
    "gauge": "GESLA file name of the gauge",
    "value": "the number (a date for first_common_day and last_common_day)",
    "unit": "unit of the number",
    "n": "episodes (panel a), common days (panel b, or valid W1 days for an omitted gauge), days of W1 (panels c to e) or mouths (medians and counts); B_perm for p_perm",
    "drawn": "how the number is drawn: bar, open diamond, tick, text, key text, circle, square, triangle, bar right of the swarm (group median, v7; v5 and v6 two ticks), or no "
             "(context only)",
    "source": "input file and column (v9: the _v1_r2 tables of the P4 rerun with script 81 v3 of 25 September 2026)",
}


# ------------------------------------------------------------------------------------------------ notes
def finish_notes(rec, notes_kw, log):
    """FI.write_notes into a temporary folder, then the Files line of the PNG rewritten with thousands separators and the size of the
    whole-pixel PNG in cm (the batch 1 writer prints '%d x %d px' and the figure size), written once to the final path (mode x)."""
    final = rec["notes"]
    if os.path.exists(final):
        raise FileExistsError(final)
    with tempfile.TemporaryDirectory(prefix="p2_fig13_notes_") as tmp:
        r2 = dict(rec, notes=os.path.join(tmp, os.path.basename(final)))
        FI.write_notes(r2, **notes_kw)
        txt = open(r2["notes"], encoding="utf-8").read()
    wpx, hpx = rec["png_px"]
    w_png, h_png = wpx / rec["dpi"] * 2.54, hpx / rec["dpi"] * 2.54
    pat = re.compile(r"^(- PNG: .*?, )(\d+) x (\d+) px, ([\d.]+) dpi, ([\d.]+) x ([\d.]+) cm, ", re.M)
    m = pat.search(txt)
    if not m or int(m.group(2)) != wpx or int(m.group(3)) != hpx:
        raise AssertionError("PNG line of the notes not found as expected")
    new = "%s%s x %s px, %s dpi, %.2f x %.2f cm (whole pixels; figure %.2f x %.2f cm), " % (
        m.group(1), FI.fmt_thousands(wpx), FI.fmt_thousands(hpx), m.group(4), w_png, h_png, rec["width_cm"], rec["height_cm"])
    txt = txt[:m.start()] + new + txt[m.end():]
    FI.assert_text_rules([txt], "notes", allow_turkey=True)
    with open(final, "x", encoding="utf-8") as f:
        f.write(txt)
    log("notes written through a temporary copy; PNG line: %s" % new.strip())
    return final


# ------------------------------------------------------------------------------------------------ main
def parse(argv):
    ap = argparse.ArgumentParser(description="IJC figure 13 (validation) of this study")
    ap.add_argument("--figures", default=None, help="output folder of the figure files (default figures/IJC)")
    ap.add_argument("--tables", default=None, help="output folder of the values table (default tables/IJC/figvalues)")
    ap.add_argument("--no-checker", action="store_true")
    return ap.parse_args(argv)


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    figures_dir = (a.figures or FI.FIGURES_IJC).replace("\\", "/")
    tables_dir = (a.tables or FI.FIGVALUES_IJC).replace("\\", "/")
    FI.ensure_dirs()
    os.makedirs(figures_dir, exist_ok=True)
    os.makedirs(tables_dir, exist_ok=True)
    log = FI.logger("92_p2_ijc_fig13_validation")
    log("=== %s %s start: figures %s, values %s" % (SCRIPT, VERSION, figures_dir, tables_dir))
    D = load_inputs(log)
    A = consistency_data(D, log)
    B = surge_data(D, log)
    SD = surge_day_rule_check(D, B, log)
    GR = gesla_record_facts(D, SD, log)
    G = glofas_data(D, log)

    fig, info = draw(A, B, G, log)
    log("swarm half widths (axis units, natural and regulated): %s; median bars %s" % (info["swarm_half_width"], info["median_bars"]))
    chk_letters = check_letters(fig, info, log)
    chk_texts = check_texts(fig, info, log)
    chk_bars = check_bar_texts(info, log)
    chk_med = check_median_bars(fig, info, log)
    chk_head = check_b_headers(fig, info, log)
    chk_frame = check_frame(fig, info, log)
    if not (chk_letters["ok"] and chk_texts["ok"] and chk_bars["ok"] and chk_med["ok"] and chk_head["ok"] and chk_frame["ok"]):
        raise AssertionError("layout checks failed: letters %s; texts %s; p texts %s; median bars %s; (b) headers %s; frame %s" % (
            chk_letters, chk_texts, chk_bars, chk_med, chk_head, chk_frame))
    live = FI.check_live(fig)
    log("live check: %s" % {k: v for k, v in live.items() if k != "problems"})
    if not live["ok"]:
        raise AssertionError("live check: %s" % live["problems"])

    k = FI.next_version(NAME, figures_dir)
    inputs = {k_: v for k_, v in IN.items()}
    scope = ("figure 13 (provisional) of the IJC batch: P4 validation of this study from the three P4 tables of the rerun of 25 September "
             "2026 (script 81 v3, _v1_r2 tables; primary configuration S00, member MERRA-2, window W1, set A); descriptive columns of the "
             "master table v4 and the GESLA gauge list; calendar-day recompute of the surge skill from the inputs of script 81 (not drawn)")
    vals = FI.write_values(values_rows(A, B, G, D, SD), NAME, k, SCRIPT, scope, VALUE_DEFS, inputs, tables_dir=tables_dir,
                           extra=dict(script_version=VERSION, consistency_note="hits are consistency evidence, not independent truth",
                                      surge_day_rule="panel b draws the values of %s; since script 81 v3 the runs separation (r = 3; a "
                                                     "missing gauge day is a non-exceedance day of the separation, code design 9.1) and the "
                                                     "±1 d and ±3 d windows count calendar days; the check rows of this script "
                                                     "(n_hits_table_count, n_common_days_at_model_p95, the step and day rows) come from a "
                                                     "recompute under the same rule that reproduces the table at all %d gauges (asserted); "
                                                     "v9: the reading A, reading B and '>' rows of v4 to v8 are dropped" % (
                                                         P4_REL["surge_skill"], len(SD["gauges"])),
                                      sign_panel_e="panel e draws %s = minus wy_max_day_diff_median of %s "
                                                   "(GloFAS v4 minus MERRA-2, positive when the GloFAS v4 maximum comes later); both are "
                                                   "in this table" % (WY_G_MINUS_M, P4_REL["glofas"]),
                                      counts_as_integers="n_days, n_gauge_peaks, n_hits and the other counts are written as integers (v3)"))
    log("values %s (%d rows, SHA-256 %s)" % (vals["csv"], vals["n_rows"], vals["sha256"][:16]))
    rec = FI.save_figure(fig, NAME, figures_dir=figures_dir, log=log,
                         metadata=dict(Author="Anonymous", Creator="matplotlib %s, %s" % (matplotlib.__version__, SCRIPT)))
    plt.close(fig)
    for k_ in ("png", "pdf", "notes"):                 # one path separator in the notes and the log (v3)
        if isinstance(rec.get(k_), str):
            rec[k_] = rec[k_].replace("\\", "/")
    if rec["version"] != k:
        raise AssertionError("figure version %d differs from the values version %d" % (rec["version"], k))
    if figures_dir == FI.FIGURES_IJC.replace("\\", "/"):
        rep = C.fresh(os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (NAME, rec["version"]))).replace("\\", "/")
    else:
        rep = C.fresh(os.path.join(figures_dir, "p2_ijc_fig_checks_%s_v%d.csv" % (NAME, rec["version"]))).replace("\\", "/")

    # ---------------------------------------------------------------- notes
    Rr = A["rates"]
    fa = lambda r, lab: Rr[(r, PERIOD_ALL, lab)]  # noqa: E731
    fs = lambda r, lab: Rr[(r, PERIOD_SPLIT, lab)]  # noqa: E731
    d, om = B["drawn"], B["omitted"]
    df, med = G["df"], G["med"]
    lim = df[df["at_limit"]]
    sdg = SD["gauges"]
    tie_g = [v for v in sdg.values() if v["tie_hits"]]      # v9: gauges with a hit that rests on a tie with the model p95 (the notes line)
    yrs = d["n_days"].astype(float) / 365.25
    first_all = min(v["first_common"] for v in sdg.values())
    last_all = max(v["last_common"] for v in sdg.values())
    ser, nos = GR["series"], GR["no_series"]
    s_long = sorted(ser, key=lambda s: -s["n_days"])[:2]
    om_facts = {s["gauge"]: s for s in nos}
    drawn = [
        "layout: five boxed panels at 17.0 cm width; row 1 panel (a) (%.2f x %.2f cm axes, key above in two lines, v7: its left edge "
        "aligned with the (a) y tick labels, content %.2f to %.2f cm from the left figure edge) and panel (b) (%.2f x %.2f cm axes, v7: key "
        "above in two lines, one entry per line, content %.2f to %.2f cm, so the two keys stand as separate blocks %.2f cm apart; three "
        "text columns to its right, v5: spread with equal gaps of %s mm between the (b) frame, the columns and the inner edge of the "
        "outer frame); a shared key between the rows (four sea colours, Group median, Lag at search limit (%d days)), centred at %.2f cm in "
        "the gap between the row 1 axis labels and the row 2 frames; row 2 panels (c), (d) and (e) (%.2f x %.2f cm axes each; v8: the "
        "right frame of (e) %.2f mm inside the inner edge of the outer frame, v7 1.57 mm); no row "
        "label; outer frame around the whole figure (v4, FI.outer_frame, %.1f pt black, as Figures 1, 2 and 3), every text clear of it "
        "(smallest text margin %s px from the figure edge, band %s px) and every axes frame and key at least %.2f cm inside its inner edge "
        "(smallest %.3f cm)" % (
            AX_A[2], AX_A[3], info["top_keys"]["a_left_cm"], info["top_keys"]["a_right_cm"], AX_B[2], AX_B[3], info["top_keys"]["b_left_cm"],
            info["top_keys"]["b_right_cm"], info["top_keys"]["gap_cm"],
            ("%.2f" % min(info["b_columns"]["gaps_mm"])) if max(info["b_columns"]["gaps_mm"]) - min(info["b_columns"]["gaps_mm"]) < 0.005
            else "%.2f to %.2f" % (min(info["b_columns"]["gaps_mm"]), max(info["b_columns"]["gaps_mm"])),
            LAG_LIMIT_D, info["key_y_cm"], ROW2_W, ROW2_H, 10.0 * chk_frame["axes_key_gap_cm"]["(e)"], MH.FRAME_LW,
            "%.1f" % chk_frame["text_clearance"]["min_margin_px"], "%.1f" % chk_frame["text_clearance"]["inset_px"],
            FRAME_AXES_GAP_CM, chk_frame["min_axes_key_gap_cm"]),
        "statistical symbols (v7): r (daily correlation) and p (permutation p) are set in italics wherever they appear on the figure (the "
        "p texts of (a), the (b) key 'Daily r', the (b) x label 'Surge daily r, p95 hit rate' and the (c) y label 'Daily r of discharge, "
        "GloFAS v4 and MERRA-2'), as matplotlib mathtext mathit in Arial italic (the custom mathtext fontset of the style module, as the R "
        "of Figure 3); 'p95' is the name of the 95th percentile, not the statistic p, and stays upright (the caption defines it); day "
        "units are written '(days)' in the y labels of (d) and (e) and in the (b) header, since the figure has a panel (d); v8: also in "
        "the key entry 'Lag at search limit (15 days)' (v7 '15 d'), so no day unit on the figure is written 'd'",
        "line styles (v8): dotted lines mark reference values only: the zero lines of (c), (d) and (e) (light grey, %.1f pt, %s) and the "
        "search limit of %d days in (d) (dark grey, 0.6 pt, %s); the row separators of (a) (single variables against joint hits) and (b) "
        "(between the seas) are thin solid light grey lines (%.1f pt, %s; v2 to v7 dotted, almost like the zero lines at print size)" % (
            ZERO_LW, ZERO_COLOUR, LAG_LIMIT_D, REF, SEP_LW, GRID),
        "panel (a): horizontal bars of the hit rate (share of episodes, axis 0 to 0.6) for Q (MERRA-2), S, TWLd and the joint hits Q and S, Q "
        "and TWLd; two bars per variable: episodes within 10 km of a set A mouth (neutral grey %s, black edge) and within 25 km (white, black "
        "edge); episode period %s; the marginal rates are the episode means of hit_Q, hit_S and hit_TWLd of the episode rows, the joint "
        "rates the summary rows (asserted equal to the episode means of joint_hit_S and joint_hit_TWLd)" % (GREY10, PERIOD_ALL),
        "panel (a) 10 km (%d episodes from %d events): Q %.3f, S %.3f, TWLd %.3f, Q and S %.3f (%d hits), Q and TWLd %.3f (%d hits)" % (
            A["n_episodes"][10], A["n_events"][10], fa(10, "Q")["hit_rate"], fa(10, "S")["hit_rate"], fa(10, "TWLd")["hit_rate"],
            fa(10, "Q and S")["hit_rate"], fa(10, "Q and S")["n_hits"], fa(10, "Q and TWLd")["hit_rate"], fa(10, "Q and TWLd")["n_hits"]),
        "panel (a) 25 km (%d episodes from %d events): Q %.3f, S %.3f, TWLd %.3f, Q and S %.3f (%d hits), Q and TWLd %.3f (%d hits)" % (
            A["n_episodes"][25], A["n_events"][25], fa(25, "Q")["hit_rate"], fa(25, "S")["hit_rate"], fa(25, "TWLd")["hit_rate"],
            fa(25, "Q and S")["hit_rate"], fa(25, "Q and S")["n_hits"], fa(25, "Q and TWLd")["hit_rate"], fa(25, "Q and TWLd")["n_hits"]),
        "panel (a): black vertical ticks on the joint bars mark the chance rate of a joint hit (summary column chance_rate, the mean over the "
        "episodes of the share of joint hits on 1,000 random dates in the same calendar month within ±2 calendar years of the calendar "
        "year of the episode; script 81 passes the calendar year, not the water year, to chance_random_dates): Q and S "
        "%.4f (10 km) and %.4f (25 km), Q and TWLd %.4f (10 km) and %.4f (25 km); the P4 tables hold no chance rate for the single "
        "variables (script 81 computes chance for the joint hits only), so the Q, S and TWLd bars carry no tick" % (
            fa(10, "Q and S")["chance_rate"], fa(25, "Q and S")["chance_rate"], fa(10, "Q and TWLd")["chance_rate"], fa(25, "Q and TWLd")["chance_rate"]),
        "panel (a): the text beside each joint bar gives the episode-permutation p of the summary row (p_perm, B = %d replicates); %s; "
        "the floor 1 / (B + 1) = %s is reached when no replicate rate equals or exceeds the observed rate, and a p_perm at the floor is "
        "written '%s' with p in italics (the smallest p the test can return with B replicates); the exact Poisson binomial p of the same rows (p_poisson_binomial, not drawn): "
        "Q and S %.2g (10 km) and %.2g (25 km), Q and TWLd %.2g (10 km) and %.2g (25 km); the split rows (%s) carry p_perm %s (not written "
        "on the figure)" % (
            fa(10, "Q and S")["B_perm"],
            ("all four p_perm values are at the floor" if all(fa(r, lab)["p_at_floor"] for r in RADII for lab in ("Q and S", "Q and TWLd"))
             else "p_perm: %s" % ", ".join("%s %d km %s" % (lab, r, note_g(fa(r, lab)["p_perm"])) for r in RADII for lab in ("Q and S", "Q and TWLd"))),
            note_g(fa(10, "Q and S")["p_floor"]), p_text(dict(fa(10, "Q and S"), p_at_floor=True), "p"),
            fa(10, "Q and S")["p_poisson_binomial"], fa(25, "Q and S")["p_poisson_binomial"], fa(10, "Q and TWLd")["p_poisson_binomial"],
            fa(25, "Q and TWLd")["p_poisson_binomial"], PERIOD_SPLIT,
            ", ".join("%.3f" % fs(r, lab)["p_perm"] for r in RADII for lab in ("Q and S", "Q and TWLd"))),
        "panel (a): open black diamonds give the hit rates of the episodes of %s (%d episodes at 10 km, %d at 25 km, named in the key as "
        "'%s, %d and %d episodes'): 10 km Q %.3f, S %.3f, TWLd %.3f, Q and S %.3f, Q and TWLd %.3f; 25 km Q %.3f, S %.3f, TWLd %.3f, Q and "
        "S %.3f, Q and TWLd %.3f; chance of a joint hit in the split: Q and S %.4f and %.4f, Q and TWLd %.4f and %.4f (10 and 25 km)" % (
            PERIOD_SPLIT, A["n_episodes_split"][10], A["n_episodes_split"][25], PERIOD_SPLIT, A["n_episodes_split"][10], A["n_episodes_split"][25],
            fs(10, "Q")["hit_rate"], fs(10, "S")["hit_rate"], fs(10, "TWLd")["hit_rate"], fs(10, "Q and S")["hit_rate"], fs(10, "Q and TWLd")["hit_rate"],
            fs(25, "Q")["hit_rate"], fs(25, "S")["hit_rate"], fs(25, "TWLd")["hit_rate"], fs(25, "Q and S")["hit_rate"], fs(25, "Q and TWLd")["hit_rate"],
            fs(10, "Q and S")["chance_rate"], fs(25, "Q and S")["chance_rate"], fs(10, "Q and TWLd")["chance_rate"], fs(25, "Q and TWLd")["chance_rate"]),
        "panel (a): exact Poisson binomial expectation of joint hits (check of the chance, summary column poisson_binomial_expectation): Q "
        "and S %.3f (10 km) and %.3f (25 km), Q and TWLd %.3f and %.3f; not drawn; the class rows of the table (descriptive only, spec 5.2) "
        "are not drawn" % (fa(10, "Q and S")["poisson_binomial_expectation"], fa(25, "Q and S")["poisson_binomial_expectation"],
                           fa(10, "Q and TWLd")["poisson_binomial_expectation"], fa(25, "Q and TWLd")["poisson_binomial_expectation"]),
        "panel (a): discharge member MERRA-2 only: the P4 tables hold the primary configuration S00 (member merra2, window W1, set A, "
        "station p1, level variable S), so no ERA5 or GloFAS v4 row of the consistency check exists to draw; a thin solid light grey line "
        "(v8; dotted before) separates the single variables from the joint hits; key above the axes (10 km, %d episodes; 25 km, %d episodes; Chance of a joint hit; "
        "%s, %d and %d episodes); panel letter (a)" % (A["n_episodes"][10], A["n_episodes"][25], PERIOD_SPLIT, A["n_episodes_split"][10],
                                                       A["n_episodes_split"][25]),
        "panel (b): surge skill of the GTSM surge S at the P1 station of the nearest set A mouth against the GESLA daily non-tidal residual, "
        "%d gauges within 25 km of a set A mouth with a residual series, one row each, grouped by sea (Black Sea, Sea of Marmara, Aegean "
        "Sea, Mediterranean Sea) and ordered west to east: %s" % (len(d), "; ".join(
            "%s (%s, %s, mouth %s %d, %.2f km to the P1 station %s): r %.3f, p95 hit rate %.3f (%d gauge peaks), peak lag %s d, %s common days" % (
                g["name"], g["gauge"], FI.sea_display(g["sea"]), g["mouth_name"], int(g["mouth_hyriv"]), g["km"], g["station"], g["r_daily"],
                g["p95_hit_rate"], int(g["n_gauge_peaks"]), note_g(g["peak_timing_median_d"]), FI.fmt_thousands(int(g["n_days"]))) for _, g in d.iterrows())),
        "panel (b): daily r as circles (upper position in the row) and the p95 hit rate as squares (lower position), both filled in the sea "
        "colour of the gauge with a black edge, on one axis 0 to 1 (v7: labelled ticks 0, 0.5 and 1, minor ticks every 0.1), x label "
        "'Surge daily r, p95 hit rate' (r italic); text columns to the right: "
        "Common days (days with both gauge and model values in W1, n_days), Gauge peaks (n_gauge_peaks, the gauge cluster peaks over which "
        "each p95 hit rate is the share: %s) and 'Peak lag (days)' (peak_timing_median_d: median over the gauge cluster peaks of "
        "the day of the GTSM surge maximum within the ±3 d window minus the day of the gauge peak; positive when the model peak comes later, "
        "the same sense as the lag in (d) and the day difference in (e); printed unrounded, all current medians are whole days; v8: the "
        "header no longer spells the direction (v3 to v7 'Peak lag behind gauge'), which the caption states); thin solid light grey "
        "lines (v8; dotted before) separate the seas, whose colours the shared key between the rows names; key above the axes in two "
        "lines (Daily r, p95 hit rate); the headers 'Common days', 'Gauge peaks' and 'Peak lag (days)' are drawn line by line (v8: %s "
        "lines each; v7 2, 2 and 4) on one common bottom baseline with a line advance of %.1f pt (measured: bottom baselines %s px, "
        "advances %s pt), v8: the header block %.1f pt higher, measured free space from the header ink to the first value row %.2f pt "
        "(v7 about 1.6 pt in the PDF); panel letter (b)" % (
            ", ".join("%s %d" % (g["name"], int(g["n_gauge_peaks"])) for _, g in d.iterrows()),
            " and ".join(str(v) for v in chk_head["header_lines"]), B_HEAD_LEADING * FI.FS_BASE, chk_head["bottom_baselines_px"],
            chk_head["line_advance_pt"], B_HEAD_EXTRA_PT, chk_head["gap_to_first_row_pt"]),
        # v9: one line replaces the v5 to v8 lines on the positional count, reading A, reading B, the definitions, the '>' counts and
        # the Samsun erratum: the counting rule of the P4 table since script 81 v3 and the tie of one Samsun hit at the model p95
        "panel (b), counting rule of the drawn values (v9): since script 81 v3 (25 September 2026, the P4 rerun read here) the P4 surge "
        "skill windows count calendar days: the gauge residual stands on the full W1 day grid with a missing gauge day as NaN, so a missing "
        "day is a non-exceedance day of the runs separation (r = 3 above the gauge p95, code design 9.1), and the ±1 d hit window and the "
        "±3 d timing window are calendar-day windows around the gauge peak (the first day of the cluster maximum); a hit is a GTSM surge "
        "maximum within ±1 d that reaches the model p95 (at or above), both p95 over the common days; the GESLA records have gaps "
        "(non-unit steps between common days in the values table), while the GTSM surge S_p1 has %s missing day inside any gauge record "
        "(earliest common day %s); this script recomputes the table from the same inputs under this rule and reproduces it at all %d "
        "gauges (asserted); the GTSM surge is stored at 1 mm, so the model can equal its p95 exactly (common days at the model p95: %s), "
        "and %s of the hits rests on such a tie: %s; the rule 'reaches' counts it, with '>' the p95 hit rate would be %s" % (
            "no" if all(v["model_complete_in_record"] for v in sdg.values()) else "a", first_all, len(sdg),
            "; ".join("%s %d" % (v["name"], v["n_ties"]) for v in sdg.values() if v["n_ties"]) or "none",
            "one" if sum(len(v["tie_hits"]) for v in sdg.values()) == 1 else "%d" % sum(len(v["tie_hits"]) for v in sdg.values()),
            "; ".join("%s %s (model maximum within ±1 d %.3f m, model p95 %.3f m; %d hits of %d gauge peaks)" % (
                v["name"], dd_, mx_, v["p95_model"], v["count"]["n_hits"], v["count"]["n_gauge_peaks"]) for v in tie_g for dd_, mx_ in v["tie_hit_model"]) or "none",
            "; ".join("%s %.3f (%d of %d) instead of %.3f (%d of %d)" % (
                v["name"], v["count_gt"]["p95_hit_rate"], v["count_gt"]["n_hits"], v["count_gt"]["n_gauge_peaks"], v["count"]["p95_hit_rate"],
                v["count"]["n_hits"], v["count"]["n_gauge_peaks"]) for v in tie_g) or "unchanged"),
        "panel (b): gauges omitted (no daily residual series in W1): %d, %s" % (len(om), "; ".join(
            "%s (%s, %.2f km from %s %d; record %s to %s, %s valid days, %.2f years, wholly %s W1 (%s to %s), so %s valid days in W1 in the "
            "gauge list; no daily residual series in surge_gesla_v2.npz; DAO skip reason in the gauge list: '%s'; note of the P4 table: %s)" % (
                g["gauge"], FI.sea_display(g["sea"]), om_facts[g["gauge"]]["km"], om_facts[g["gauge"]]["mouth"], om_facts[g["gauge"]]["hyriv"],
                om_facts[g["gauge"]]["first"], om_facts[g["gauge"]]["last"], FI.fmt_thousands(om_facts[g["gauge"]]["n_days"]),
                om_facts[g["gauge"]]["years"], "before" if om_facts[g["gauge"]]["last"] < SD["w1_first"] else "after" if om_facts[g["gauge"]]["first"] > SD["w1_last"] else "partly within",
                SD["w1_first"], SD["w1_last"], FI.fmt_thousands(int(g["n_valid_days_w1"])), om_facts[g["gauge"]]["dao_skip"], g["note"])
            for _, g in om.iterrows())),
        "panels (c) to (e): the %d set A mouths paired with GloFAS v4 (MERRA-2 member of the P4 run against GloFAS v4 at the paired cell, "
        "%s days of W1 each), split into natural (dam_flag 0, %d mouths) and regulated (dam_flag 1, %d mouths); one marker per mouth in its "
        "sea colour with a black edge, spread sideways by a deterministic swarm (no two markers closer than their printed diameter; x "
        "position carries no value); v7 (review round 5): the group median over the mouths is one short horizontal black bar (%.1f pt "
        "wide, %.1f pt long, butt ends, no halo, no caps) at the median height, placed right of its own swarm with a clear gap of %.1f pt "
        "from the rightmost marker edge of that swarm, the same gap in (c), (d) and (e) and for both groups (measured: %s pt); the key "
        "entry 'Group median' shows the same bar; the zero lines of (c), (d) and (e) are thin light grey dotted lines (%.1f pt, %s), so "
        "that a bar on or next to 0 (regulated median %s d in (d) and %s d in (e)) never merges with its line; v5 and v6 drew two ticks "
        "bracketing each swarm (the Figure 1 glyph) with a white halo, v4 a capped bar" % (
            len(df), FI.fmt_thousands(int(df["n_days"].iloc[0])), med[False]["n"], med[True]["n"], BAR_LW, BAR_LEN_PT, BAR_GAP_PT,
            ", ".join("%.2f" % v for v in chk_med["own_gaps_pt"]), ZERO_LW, ZERO_COLOUR,
            note_g(med[True]["xcorr_lag_d"]), note_g(med[True][WY_G_MINUS_M])),
        "panels (c) to (e), group membership of the median bars (v7, v8): the natural category stands %.3f cm and the regulated category "
        "%.3f cm right of the left axes frame (%.3f cm apart) in all three panels, computed from the widest printed extents (leftmost "
        "marker edge of the natural swarms %.2f cm from the left frame; the right end of the widest regulated swarm with its bar %.2f cm "
        "from the right frame; v7 0.12 and 0.12 cm); v8: every swarm grows to the left first (offsets 0, -h, +h, -2h, ...; the side away "
        "from the median bar), which mirrors the lopsided regulated swarms of (d) and (e) and brings the widest regulated extent right of "
        "its category from 0.598 to %.3f cm; swarm markers %g pt²; checked on the rendered figure in every panel: every bar at least %.1f "
        "pt from every marker edge (distance from the bar path minus the marker radius and half the bar width), wholly outside the x "
        "extent of the other group's swarm, with free space to the other group at least %g times its gap to its own swarm, its centre "
        "nearer its own category (at most %.2f of the way to the other one in the layout), and markers and bars at least %.2f cm from "
        "the axes frame; measured (natural bar: free space to the regulated swarm, ratio to the own gap, centre as a share of the way to "
        "the regulated category; smallest bar to marker clearance; leftmost marker edge to the left frame): %s" % (
            info["row2"]["c0_cm"], info["row2"]["c1_cm"], info["row2"]["sep_cm"], ROW2_LEFT_CLEAR_CM, ROW2_RIGHT_CLEAR_CM,
            max(v_[1] for (k_, reg_), v_ in info["row2"]["ext"].items() if reg_), S_ROW2,
            BAR_CLEAR_MIN_PT, MIN_FOREIGN_RATIO, MAX_OWN_FRACTION, SPINE_CLEAR_CM,
            "; ".join("(%s) %.2f cm, %.1f, %.3f; %.2f pt; %.2f cm" % (
                k_, chk_med["panels"][k_]["groups"]["natural"]["free_to_other_swarm_cm"], chk_med["panels"][k_]["groups"]["natural"]["ratio"],
                chk_med["panels"][k_]["groups"]["natural"]["centre_on_axis"],
                min(g_["min_marker_clearance_pt"] for g_ in chk_med["panels"][k_]["groups"].values()),
                chk_med["panels"][k_]["left_marker_clearance_cm"]) for k_ in ("c", "d", "e"))),
        "panel (c): daily r of discharge (r_daily, Pearson correlation of the daily MERRA-2 and GloFAS v4 series), y label 'Daily r of "
        "discharge, GloFAS v4 and MERRA-2' (r italic): natural median %.3f (range %.3f to %.3f), regulated median "
        "%.3f (range %.3f to %.3f); a light grey dotted line marks r = 0; y ticks minus 0.2 to 0.8 (v7: minus 0.2 added; mouths below 0: "
        "%d natural, %d regulated)" % (
            med[False]["r_daily"], df.loc[~df["regulated"], "r_daily"].min(), df.loc[~df["regulated"], "r_daily"].max(),
            med[True]["r_daily"], df.loc[df["regulated"], "r_daily"].min(), df.loc[df["regulated"], "r_daily"].max(),
            int((df.loc[~df["regulated"], "r_daily"] < 0).sum()), int((df.loc[df["regulated"], "r_daily"] < 0).sum())),
        "panel (d): cross-correlation lag (xcorr_lag_d, the lag l in the search range %d to %d d maximising the correlation of Q_MERRA-2(t) "
        "with Q_GloFAS(t + l); positive when the GloFAS v4 series comes later), y label 'Lag of GloFAS v4 behind MERRA-2 (days)': natural "
        "median %s d, regulated median %s d; mouths per lag: natural %s, regulated %s; a dark grey dotted line (%s, 0.6 pt) marks the "
        "search limit %d d and a light grey dotted line 0 d; y ticks 0 to 15 d with no tick below 0, although %d regulated and %d "
        "natural mouths lie below 0 (the round 5 decision on negative ticks named (c) and (e) only; a minus 5 tick would need the lower "
        "y limit at about minus 5.5 d instead of minus 2.5 d)" % (
            -LAG_LIMIT_D, LAG_LIMIT_D, note_g(med[False]["xcorr_lag_d"]), note_g(med[True]["xcorr_lag_d"]),
            ", ".join("%s d: %d" % (note_g(k_), v_) for k_, v_ in G["lag_counts"]["natural"].items()),
            ", ".join("%s d: %d" % (note_g(k_), v_) for k_, v_ in G["lag_counts"]["regulated"].items()), REF, LAG_LIMIT_D,
            int((df.loc[df["regulated"], "xcorr_lag_d"] < 0).sum()), int((df.loc[~df["regulated"], "xcorr_lag_d"] < 0).sum())),
        "panel (e): water-year maximum day difference drawn as GloFAS v4 minus MERRA-2 (%s = minus wy_max_day_diff_median of the P4 table, "
        "which is the median over the water years of W1 of the day of the MERRA-2 water-year maximum minus the day of the GloFAS v4 "
        "water-year maximum; the median of the negated values equals the negated median, asserted); positive when the GloFAS v4 maximum "
        "comes later, the same sense as the lag in (d); y label 'Day of water-year maximum, GloFAS v4 minus MERRA-2 (days)': natural median "
        "%s d (range %s to %s d), regulated median %s d (range %s to %s d) (table sign: natural %s d, regulated %s d); a light grey dotted "
        "line marks 0 d; y ticks minus 20 to 80 d (v7: minus 20 added; mouths below 0: %d natural, %d regulated)" % (
            WY_G_MINUS_M, note_g(med[False][WY_G_MINUS_M]), note_g(df.loc[~df["regulated"], WY_G_MINUS_M].min()),
            note_g(df.loc[~df["regulated"], WY_G_MINUS_M].max()), note_g(med[True][WY_G_MINUS_M]),
            note_g(df.loc[df["regulated"], WY_G_MINUS_M].min()), note_g(df.loc[df["regulated"], WY_G_MINUS_M].max()),
            note_g(med[False]["wy_max_day_diff_median"]), note_g(med[True]["wy_max_day_diff_median"]),
            int((df.loc[~df["regulated"], WY_G_MINUS_M] < 0).sum()), int((df.loc[df["regulated"], WY_G_MINUS_M] < 0).sum())),
        "sign conventions of the timing quantities (all positive when the second named series comes later): (b) Peak lag, GTSM surge "
        "minus gauge (v8: stated by the caption, no longer by the header); (d) lag of GloFAS v4 behind MERRA-2; (e) GloFAS v4 minus "
        "MERRA-2 (the P4 table stores MERRA-2 minus GloFAS v4; the figure and the values table row %s carry the negated value)" % WY_G_MINUS_M,
        "terms the caption has to define (v8, not written on the figure): p95, the 95th percentile of the daily series over the common "
        "days (gauge residual and GTSM surge), and the p95 hit rate, the share of gauge cluster peaks at which the GTSM surge reaches its "
        "own p95 within ±1 day; Peak lag in (b), the median over the gauge peaks of the GTSM surge peak day minus the gauge peak day "
        "(within ±3 days), positive when the model peak comes later; the dark grey dotted line in (d), the search limit of the lag (15 "
        "days); the light grey dotted zero lines of (c) to (e); the group median bars; triangles, mouths whose lag lies at the search "
        "limit; the thin solid grey lines of (a) and (b) separate the single variables from the joint hits and the seas",
        "panels (c) to (e): the %d mouths whose lag lies at the search limit (|lag| = %d d) are triangles in all three panels: %s" % (
            len(lim), LAG_LIMIT_D, "; ".join("%s %d (%s, %s): r %.3f, lag %d d, r at that lag %.3f, day difference GloFAS v4 minus MERRA-2 %s d" % (
                g["river"], int(g["hyriv"]), FI.sea_display(g["sea"]), "regulated" if g["regulated"] else "natural", g["r_daily"],
                int(g["xcorr_lag_d"]), g["r_at_lag"], note_g(g[WY_G_MINUS_M])) for _, g in lim.iterrows())),
        "panels (c) to (e): x labels Natural and Regulated with the number of mouths; panel letters (c), (d), (e); one tick format in the "
        "figure (no trailing zeros, minus sign U+2212)",
        "no dependence, null, copula or return-period result is drawn (gate G2); no interpretation text on the figure",
    ]
    counts = dict(episodes_10_km=A["n_episodes"][10], episodes_25_km=A["n_episodes"][25], events_10_km=A["n_events"][10], events_25_km=A["n_events"][25],
                  episodes_10_km_2007_to_2015=A["n_episodes_split"][10], episodes_25_km_2007_to_2015=A["n_episodes_split"][25],
                  joint_hits_q_and_s_10_km=fa(10, "Q and S")["n_hits"], joint_hits_q_and_twld_10_km=fa(10, "Q and TWLd")["n_hits"],
                  joint_hits_q_and_s_25_km=fa(25, "Q and S")["n_hits"], joint_hits_q_and_twld_25_km=fa(25, "Q and TWLd")["n_hits"],
                  B_perm=fa(10, "Q and S")["B_perm"], gesla_gauges_in_list=GR["n_list"], gesla_daily_residual_series_in_npz=len(ser),
                  gesla_gauges_in_table=int(len(d) + len(om)), gesla_gauges_drawn=int(len(d)),
                  gesla_gauges_omitted_no_residual_series=int(len(om)),
                  gesla_gauges_reproduced_by_the_recompute=int(len(sdg)),
                  gesla_hits_on_a_model_p95_tie=int(sum(len(v["tie_hits"]) for v in sdg.values())),
                  glofas_paired_mouths=int(len(df)), natural_mouths=med[False]["n"],
                  regulated_mouths=med[True]["n"], mouths_lag_at_search_limit=int(len(lim)), members_in_p4_tables=", ".join(D["members"]),
                  configurations_in_p4_tables=", ".join(D["configs"]))
    for s in FI.SEA_ORDER:
        counts["gauges_drawn_%s" % s.lower().replace(" ", "_")] = int((d["sea"] == s).sum())
        counts["glofas_mouths_%s" % s.lower().replace(" ", "_")] = int((df["sea"] == s).sum())
    colours = {"Black Sea": FI.SEA_COLOURS["Black Sea"], "Sea of Marmara": FI.SEA_COLOURS["Sea of Marmara"],
               "Aegean Sea": FI.SEA_COLOURS["Aegean Sea"], "Mediterranean Sea": FI.SEA_COLOURS["Mediterranean Sea"],
               "grey (10 km bars)": GREY10, "black (edges, chance ticks, median bars, split diamonds, outer frame)": BLACK,
               "white (25 km bars, key markers, split diamonds)": WHITE,
               "light grey dotted (zero lines of (c) to (e), v7)": ZERO_COLOUR, "dark grey dotted (search limit in (d))": REF}
    # the row separators (GRID, not a categorical colour; the checker tests every entry of this block as one) are described in the
    # line styles item of the notes, as in v2 to v7
    layout = dict(letters=chk_letters["letters"], outer_frame=dict(ok=chk_frame["ok"], min_axes_key_gap_cm=chk_frame["min_axes_key_gap_cm"]), median_bar_membership={k_: {g_: v_["ok"] for g_, v_ in p_["groups"].items()} for k_, p_ in chk_med["panels"].items()},
                  median_bar_gaps_pt=chk_med["own_gaps_pt"], b_text_column_gaps_mm=info["b_columns"]["gaps_mm"],
                  b_header_baselines=dict(bottom_px=chk_head["bottom_baselines_px"], advance_pt=chk_head["line_advance_pt"],
                                          lines=chk_head["header_lines"], gap_to_first_row_pt=chk_head["gap_to_first_row_pt"]),
                  row2_clearances_cm=dict(layout_left=ROW2_LEFT_CLEAR_CM, layout_right=ROW2_RIGHT_CLEAR_CM, checked_min=SPINE_CLEAR_CM,
                                          left_marker={k_: p_["left_marker_clearance_cm"] for k_, p_ in chk_med["panels"].items()},
                                          natural_bar_share={k_: p_["groups"]["natural"]["centre_on_axis"] for k_, p_ in chk_med["panels"].items()},
                                          e_frame_to_outer_frame=chk_frame["axes_key_gap_cm"]["(e)"]),
                  top_keys=info["top_keys"])
    s_save = rec["ijc_checks"]
    extra = dict(
        spec="design_spec_paper2_2026-09-11_r9.md: Layout revision; 5.1, 5.2, 5.3; 6 (figure 9 of the earlier layout plan); "
             "design_spec_paper2_2026-09-11_r10.md (author decision of 24 September 2026: 12 figures in the paper)",
        consistency_evidence="hits are consistency evidence, not independent truth",
        independent_evidence_limits=(
            "spec 5.3: the GESLA item is surge skill only; the %d gauges drawn have %s to %s common days in W1 (%.2f to %.2f years), from %s "
            "at the earliest to %s at the latest; the %d gauges with a daily residual series in surge_gesla_v2.npz span %.2f to %.2f years "
            "(%s, %s days, to %s, %s days; years are valid days / 365.25), which is the 1.3 to 5.4 years of spec 5.3; the two longest of "
            "these series (%s) are not within 25 km of a set A mouth; the gauge list tables/p2_gesla_gauges_v1.csv holds %d gauges, %d of "
            "them without a daily residual series: %s; the longest record on disk is %s (%.2f years, %s to %s), within 25 km of a set A "
            "mouth but wholly before W1 (%s to %s); the GloFAS v4 item is model to model; no observation-based test of joint discharge and "
            "water-level extremes exists at the river mouths of Türkiye" % (
                len(d), FI.fmt_thousands(int(d["n_days"].min())), FI.fmt_thousands(int(d["n_days"].max())), yrs.min(), yrs.max(),
                first_all, last_all, len(ser), ser[0]["years"], ser[-1]["years"], ser[0]["gauge"], FI.fmt_thousands(ser[0]["n_days"]),
                ser[-1]["gauge"], FI.fmt_thousands(ser[-1]["n_days"]),
                ", ".join("%s %.2f years, within 25 km %s" % (s["gauge"], s["years"], "yes" if s["within_25km"] else "no") for s in s_long),
                GR["n_list"], len(nos), "; ".join("%s (%.2f years, %s to %s, %s valid days, within 25 km of a set A mouth %s)" % (
                    s["gauge"], s["years"], s["first"], s["last"], FI.fmt_thousands(s["n_days"]), "yes" if s["within_25km"] else "no") for s in nos),
                GR["longest"]["gauge"], GR["longest"]["years"], GR["longest"]["first"], GR["longest"]["last"], SD["w1_first"], SD["w1_last"])),
        open_author_items=(
            "(1) the Q, S and TWLd bars of (a) have no chance reference because script 81 computes chance for the joint hits only; (2) the "
            "sign of (e) is flipped for display (GloFAS v4 minus MERRA-2) following review round 2; the author may prefer flipping (d) "
            "instead; (3) the IJC widths are provisional; (4) the figure number is provisional (spec r10 plans 12 figures in the paper)"),
        surge_skill_check=("inputs of the recompute of panel (b): %s (SHA-256 %s) and %s (SHA-256 %s), byte-identical to the inputs "
                           "recorded by script 81 v3 in %s; the recompute under the calendar-day rule of script 81 v3 reproduces "
                           "n_gauge_peaks, p95_hit_rate, peak_timing_median_d, r_daily and n_days of %s at all %d gauges (asserted)" % (
                               IN["series"], SD["sha"]["series"][:16], IN["gesla_npz"], SD["sha"]["gesla_npz"][:16], SURGE_META_REL,
                               P4_REL["surge_skill"], len(sdg))),
        single_variable_chance="not in the P4 tables (script 81 draws random dates for the joint hits only); a chance reference for the "
                               "Q, S and TWLd bars needs an extension of script 81 (author's decision)",
        member_coverage="the three P4 tables hold configuration %s and member %s only" % (", ".join(D["configs"]), ", ".join(D["members"])),
        definitions_p4=json.dumps(D["metas"]["consistency"].get("open_definitions_p4", {}), ensure_ascii=False),
        p4_tables_created="consistency %s, surge skill %s, GloFAS %s (script 81, %s)" % (
            D["metas"]["consistency"]["created"], D["metas"]["surge_skill"]["created"], D["metas"]["glofas"]["created"], D["metas"]["consistency"]["version"]),
        surge_table_columns=("%s has two columns named station (equal values in every row); read by position" % os.path.basename(IN["surge_skill"])
                             if D["dup_station"] else "one column named station"),
        gauge_names="GESLA site names and IOC site codes written as place names: %s" % ", ".join("%s %s" % (k_, v) for k_, v in GAUGE_NAMES.items()),
        river_names="Turkish spellings of the ASCII names of the master table (NAME_TR of code/96); the two unnamed mouths paired with "
                    "İstanbul and Samsun (hyriv 20586950 and 20585442, empty river_basin_name) are written '%s'" % UNNAMED,
        swarm="deterministic: values in ascending order, sideways offsets 0, -h, +h, -2h ... (v8: left first, the side away from the "
              "median bar; v1 to v7 0, +h, -h, +2h ...) with h half the printed marker diameter "
              "(%.3f cm incl. edge); largest offsets in axis units (natural, regulated; x range %s, v7 computed from the swarm extents and the median bars): %s" % (
                  diam_cm(S_ROW2), tuple(round(float(v), 4) for v in info["row2"]["xlim"]), json.dumps(
                      {k_: [round(v, 3) for v in w] for k_, w in info["swarm_half_width"].items()})),
        median_bars="x from and to of each median bar in axis units and the median y: %s; checks on the rendered figure (v7): %s; "
                    "own gaps %s pt; layout record per panel (cm): %s" % (
                        json.dumps(info["median_bars"]), json.dumps(chk_med["panels"]), chk_med["own_gaps_pt"], json.dumps(info["row2"]["per_panel"])),
        top_keys="(a) key content %.2f to %.2f cm, (b) key content %.2f to %.2f cm from the left figure edge, free space %.2f cm (at least %.2f), "
                 "(a) key left edge %.1f px from the (a) y tick labels (v7)" % (
                     info["top_keys"]["a_left_cm"], info["top_keys"]["a_right_cm"], info["top_keys"]["b_left_cm"], info["top_keys"]["b_right_cm"],
                     info["top_keys"]["gap_cm"], KEYS_MIN_GAP_CM, info["top_keys"]["misalign_px"]),
        frame_clearance=json.dumps(dict(chk_frame["text_clearance"], axes_key_gap_cm=chk_frame["axes_key_gap_cm"])),
        marker_sizes_pt2="panel (b) %g, panels (c) to (e) %g; edge %.2f pt" % (S_B, S_ROW2, EDGE_LW),
        text_checks="%d texts, %d overlapping pairs, %d texts on a foreign axes frame, %d legend contacts, smallest margin %.1f px, gaps of "
                    "the shared key to row 1 labels and to row 2 frames %s px" % (
                        chk_texts["n_texts"], chk_texts["n_overlaps"], chk_texts["n_frame_hits"], chk_texts["n_legend_hits"], chk_texts["min_margin_px"],
                        chk_texts["key_gaps_px"]),
        letter_tick_checks="no y tick mark or tick label meets a panel letter box: %s" % json.dumps(
            {k_: v["n_tick_hits"] for k_, v in chk_letters["letters"].items()}),
        p_text_checks="%d contacts of the p texts with bars, markers or lines of panel (a); the p texts stand in one column at hit rate "
                      "%.3f (0.02 right of the longest joint bar or split diamond)" % (chk_bars["n_contacts"], info["p_text_x"]),
        layout_cm="figure %.1f x %.1f; axes (a) %s, (b) %s, (c) %s, (d) %s, (e) %s (x0, y0, width, height); text columns of (b) centred "
                  "at %s cm (v5, spread after drawing; gaps %s mm); key centre at %.2f cm (midpoint of the gap, measured after drawing)" % (
            W_CM, H_CM, AX_A, AX_B, AX_C, AX_D, AX_E, ", ".join("%.2f" % v for v in info["b_columns"]["centres_cm"]), ", ".join("%.2f" % v for v in info["b_columns"]["gaps_mm"]), info["key_y_cm"]),
        ijc_file_checks="at save (FI.save_figure on the PNG and PDF only, before the notes existed): %d fail, %d warn, %d pass, %d info; "
                        "the checker code/88_p2_ijc_fig_checks.py runs after the notes on PNG, PDF and notes and writes its own counts "
                        "to %s and the log" % (s_save["fail"], s_save["warn"], s_save["pass"], s_save["info"], rep),
        script_version=VERSION,
        seconds=round(time.time() - T0, 1))
    notes = finish_notes(rec, dict(drawn=drawn, data_files=list(IN.values()), counts=counts, colours=colours, colormaps=[], layout_checks=layout,
                                   script=SCRIPT, extra=extra, values=vals), log)
    log("notes %s" % notes)
    result = dict(png=rec["png"], pdf=rec["pdf"], notes=notes, values=vals["csv"], values_meta=vals["meta"], version=rec["version"],
                  width_cm=rec["width_cm"], height_cm=rec["height_cm"], pdf_bytes=rec["pdf_bytes"], png_bytes=rec["png_bytes"],
                  fonts=rec["fonts"], fs_min_drawn=rec["fs_min_drawn"], ijc_checks={k_: v for k_, v in rec["ijc_checks"].items() if k_ in ("fail", "warn", "pass", "info", "warn_rows")})
    if not a.no_checker:
        cmd = [sys.executable, "-B", os.path.join(C.CODE, "88_p2_ijc_fig_checks.py"), "--figures", rec["png"], rec["pdf"], notes, "--out", rep]
        r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", env=dict(os.environ, PYTHONIOENCODING="utf-8"))
        tail = r.stdout.strip().splitlines()[-3:] if r.stdout.strip() else []
        log("IJC checker exit %d, report %s: %s" % (r.returncode, rep, " | ".join(tail)))
        if r.stderr.strip():
            log("IJC checker stderr: %s" % r.stderr.strip()[-800:])
        result["checker"] = dict(exit=r.returncode, report=rep, tail=tail)
    log("=== done in %.1f s: %s" % (time.time() - T0, json.dumps(result, ensure_ascii=False, default=str)))
    return result


if __name__ == "__main__":
    main()
