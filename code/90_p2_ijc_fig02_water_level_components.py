"""90_p2_ijc_fig02_water_level_components.py  Figure 2 (provisional number) of this study (compound flood drivers at the river mouths of
Türkiye) for the paper: water-level components at the P1 stations of the set B
mouths, drawn at the full width of 17.0 cm.

Version
  v9 (25 September 2026), IJC figure batch, item fig02, decision of 25 September 2026: panel (b) purely descriptive (sea median
  Theil-Sen slope as the marker, 10th to 90th percentile of the station Theil-Sen slopes as the whisker; no test, no p value, no
  fill distinction; the bootstrap machinery of figure v6 and v7 behind the flag --bootstrap, off by default); figure v9 draws the
  whiskers with round ends (figure v8, the first run of this design, with butt ends).
  v10 (25 September 2026), review of figure v9: the key glyph of the whisker is the ring with a bar through it (as a whisker is drawn
  over its ring in the plot; v9: a bar alone); the notes name the OLS rows as OLS, say that the OLS and Mann-Kendall p values are
  computed but not drawn, count the stations outside each whisker, record the print-size reading of (b) and the key position, and
  write the bootstrap flag in words. Values as figure v8 and v9.
  Figure v1 and v2 of this script were the first IJC form of the batch 1 figure fig02_water_level_components_v4 (earlier layout, 12 cm,
  code/85_p2_fig02_water_level_components.py, not edited); figure v3 was review round 1, figure v4 and v5 review round 2, figure
  v6 review round 3, figure v7 review round 4.

Purpose
  Draw the water-level components of the set B mouths for the IJC full width of 17.0 cm (provisional widths: 8.3 cm single column and
  17.0 cm full width, spec r9 retarget section, consequence 2) as one multi-panel figure with fonts of at least 7.0 pt, and write
    figures/IJC/fig02_water_level_components_ijc_v<k>.png (300 dpi) and .pdf (vector, land raster of the map at 300 dpi, Arial embedded),
    figures/IJC/fig02_water_level_components_ijc_v<k>_notes.md (factual content record, batch 1 notes format; no caption),
    tables/IJC/figvalues/p2_fig02_water_level_components_ijc_values_v<k>.csv and _meta.json (every drawn number).
  The v4 numbers are computed by build_values of script 85 (imported, unchanged) and compared row by row with the v4 values table
  tables/p2_fig02_water_level_components_values_v4.csv (same rows, keys and values to the 6 written decimals, asserted; only the panel
  column of the rows whose role changed differs, by a fixed map). The rows that figure v3 added (trend lines of the level term, the
  change of every trend line since water year 1980 in mm, and the water-year 1981 to 2023 (W1) slopes, not drawn) and the rows that
  figure v4 adds (linear trend of each sea median annual series in mm per decade with its 95 % interval, standard error and p value,
  the Kendall tau and its p value, the lag-1 autocorrelation and standard deviation of the residuals) are computed here from the same
  series and appended; the first 9,409 rows are also compared with the values table of figure v3 (values identical, panel remapped).
  The rows that figure v6 adds (Theil-Sen slope of each sea median annual series in mm per decade, its 95 % moving-block bootstrap
  interval and two-sided bootstrap p value, the bootstrap standard deviation, the Sen (1968) interval under independence, the lag-1
  autocorrelation of the residuals from the Sen line, and the bootstrap intervals at other block lengths, not drawn) are computed here
  from the same series and appended; the first 9,517 rows are compared with the values table of figure v5 (values identical; the OLS
  rows of (b) are no longer drawn, panel remapped). The rows that figure v7 adds (the AR(1) residual bootstrap interval of the Sen
  slope at the Monte Carlo calibrated level, the same interval at the plain 2.5 and 97.5 percentiles, the Monte Carlo coverage
  checks, and the residual circular block bootstrap with a block length per series for comparison, not drawn) are computed here
  from the same series and appended; the first 9,769 rows are compared with the values table of figure v6 (values identical; the
  moving-block bootstrap rows of figure v6 are no longer drawn, panel remapped). Figure v8 (default run, no bootstrap): the rows
  of figure v5 (the first 9,517 rows) are computed as before and compared with the tables of figure v5 and v7 (the first 9,517 rows
  of v7); the rows that figure v8 adds (Theil-Sen slope of each station annual series in mm per decade, the 10th and 90th
  percentiles, range and median of the station slopes of each sea and component, and the Theil-Sen slope of each sea median series,
  compared with the *_sea_median_sen_decade rows of figure v7) are appended. The bootstrap rows of figure v6 and v7 are computed
  only with --bootstrap (then appended after the figure v5 rows, compared with the tables of figure v6 and v7, panel not_drawn,
  and the figure v8 rows follow). The panels are drawn from the values table after it is read back. No dependence statistic
  between discharge and water level is computed or drawn (gate G2); the trends are Theil-Sen slopes of single water-level series
  (descriptive statistics of the inputs); no significance test, p value or interval is drawn.

Panels (17.0 x 13.8 cm; Arial, at least 7.0 pt; boxed panels; letters (a), (b), (c) inset 1 mm from the spines, opaque boxes)
  (a) top left: mean-level component L_y (the level term of spec 3.2; mm, the values table holds m, drawn x 1,000) per water year 1980
      to 2023 at the P1 station of the set B mouths (59 distinct stations with a tide series), one thin line per station in the sea
      colour, the median over the stations of each sea in bold with a 0.25 pt white casing, drawn dark to light (Black Sea, Mediterranean
      Sea, Aegean Sea, Sea of Marmara) so that the light medians stay on top. Keys: sea colours in the upper left, line weights in the
      lower right (square frames as the letter boxes).
  (b) top right, one boxed axes (v8): dot and whisker chart in mm per decade over water years 1980 to 2023 of the mean-level
      component, the annual mean of the screened daily maximum surge and the annual maximum of the plain tide; three groups on one
      shared axis, the four seas side by side in each group (Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea from left to
      right); marker: the Theil-Sen slope of the sea median annual series, the same ring for all 12 (white face, sea-colour edge; no
      filled or open distinction); whisker, drawn over the ring in the sea colour without caps, round ends (v9): the 10th to 90th percentile (numpy
      quantile, linear) of the Theil-Sen slopes of the individual station series of that sea (the full station range for a sea with
      fewer than 5 stations; none here); no significance test, p value or interval. Key in the upper right: "Sea median, Theil-Sen
      slope" and "Stations, 10th to 90th percentile". y axis -5 to 30 mm per decade (as v7), y label Theil-Sen slope (mm per decade). Group
      labels drawn line by line on shared baselines.
      Figure v7 (kept for the record): interval of every series (one method for all 12): AR(1) residual bootstrap of the
      Sen slope (the Sen line kept, the residuals rebuilt as an AR(1) series with the bias-corrected lag-1 autocorrelation and
      resampled innovations, ARB_B replicates, fixed seed) with the percentile level calibrated by Monte Carlo so that the interval
      covers the true slope in 95 % of simulated series (AR(1) noise at the lag-1 autocorrelation and residual standard deviation of
      each surge and tide series, n = 44), checked on independent simulations; filled marker where the interval excludes 0, open
      marker where it includes 0; whiskers drawn for the surge and the tide; the four mean-level whiskers are not drawn (no interval
      method is calibrated there: the residuals of the straight line hold the curvature of the accelerating rise, lag-1
      autocorrelation 0.95 to 0.98; Monte Carlo coverage recorded) and the group carries the text "Interval not drawn". Key in the
      upper right. y axis -5 to 30 mm per decade. Group labels drawn line by line on shared baselines. (v6: moving-block bootstrap
      of the pairs with one block length of 10 water years, not calibrated; v5: OLS slope with the Student t interval.)
  (c) bottom, full width: tide p99 (cm, the values table holds m, drawn x 100; 1 January 1980 to 31 December 2024) of
      tables/p2_tide_p99_v1.csv at the 63 set B mouths in six 5 cm classes from 0 to 30 cm (the unit of Table 2) on grey levels sampled
      from the single-hue Scientific colour map grayC_r (white to black; no hue of the categorical sea colours), with a larger lightness
      step at the 15 cm (0.15 m) threshold of H4a, which is also marked on the colour bar; the mouth whose P1 station is outside the
      tide cache as a white circle with a black cross, key "No tide series". Colour bar
      in the Syrian and Iraqi strip (v7: 0.04 degrees higher, frame at least 1 mm from the map spines), key in the Georgian zone
      north of the border, no border lines, EMODnet land mask; coastline and
      land raster closed in the Rioni delta corner of Georgia (outside Türkiye, no data there); the Sea of Marmara label on Thracian
      land with a leader into the sea; every sea label at least 1 mm from the map spines.

Inputs (read only)
  tables/p2_outlets_master_v4.csv                 C.OUTPUTS["OUTLETS_MASTER_V4"]
  cache/p2_mouth_series_v2.npz                    C.OUTPUTS["MOUTH_SERIES_V2"] (water_year, level_years, L_p1_plain_m, S_p1, p1_station, hyriv)
  cache/gtsm_tide_dmax_1980_2024_r2.npz           C.PATHS["TIDE_R2"][0] (station_index, tide_dmax_utide_plain, coef_mean, dates)
  tables/p2_tide_p99_v1.csv                       C.OUTPUTS["TIDE_P99"]
  cache/p2_coast_box_v1.npz                       through p2_map_helpers.load_coast (the mask is modified in memory only, never written)
  tables/p2_fig02_water_level_components_values_v4.csv   the v4 values table, for the row by row comparison only
  tables/IJC/figvalues/p2_fig02_water_level_components_ijc_values_v3.csv   the figure v3 values table, for the row by row comparison only
  tables/IJC/figvalues/p2_fig02_water_level_components_ijc_values_v5.csv   the figure v5 values table, for the row by row comparison only
  tables/IJC/figvalues/p2_fig02_water_level_components_ijc_values_v6.csv   the figure v6 values table, for the row by row comparison only
  tables/IJC/figvalues/p2_fig02_water_level_components_ijc_values_v7.csv   the figure v7 values table, for the row by row comparison only
  tables/IJC/table02_mouths_by_sea_v4.csv         Table 2 v4, for the notes cross-check of the set A count at or above 15 cm only
  All paths are under <P2_ROOT>. No cache/p2_p2_*, cache/p2_p3_* or logs/realrun_* file
  is read (p2_figstyle_ijc.assert_allowed_inputs).
Outputs (never overwritten; k is the first free version of the figure stem in figures/IJC)
  figures/IJC/fig02_water_level_components_ijc_v<k>.png, .pdf, _notes.md
  tables/IJC/figvalues/p2_fig02_water_level_components_ijc_values_v<k>.csv and _meta.json
  logs/90_p2_ijc_fig02_water_level_components.log
  <SCRATCH>/fig02_ijc_notes_raw/: the notes text as written by p2_figstyle_ijc.write_notes before the text fixes of finalise_notes
  With --scratch every output goes to <SCRATCH>/fig02_ijc_dev instead (development runs; nothing in the workspace); --bootstrap
  (off by default) also computes the bootstrap rows of figure v6 and v7 (about 12 minutes; not drawn); --quick (with --scratch
  and --bootstrap only) cuts the Monte Carlo to 60 series per design and the bootstrap to 2,000 replicates.

Spec sections (design_spec_paper2_2026-09-11_r9.md; r10 of 24 September 2026 adds the page budget: 12 figures in the paper)
  "Layout revision" (widths, figure budget), 2.4 (station pairing, sea
  labels), 2.5 (periods), 3.2 (level term, water years, G1-4), 3.3 (plain tide, tide p99, 0.15 m threshold of H4a), 6 (figure 2:
  level term by sea against surge and tide trends; the only tide p99 map; house figure rules).

Usage
  cd <P2_ROOT>
  python -B code/90_p2_ijc_fig02_water_level_components.py [--scratch] [--bootstrap]
  Needs numpy, pandas, scipy, matplotlib, cmcrameri 1.8, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle,
  p2_figstyle_ijc, p2_map_helpers, p2_coastmask, p2_cvd, 83_p2_fig_checks.py, 85_p2_fig02_water_level_components.py and
  88_p2_ijc_fig_checks.py.

Revisions
  figure v1 (24 September 2026): first run; script state in code/_prev/90_p2_ijc_fig02_water_level_components_prev_thrline.py.
  figure v2 (24 September 2026): threshold line of the colour bar of (c) shortened above the bar; script state before v3 in
  code/_prev/90_p2_ijc_fig02_water_level_components_prev_review1.py.
  figure v3 (24 September 2026), review round 1 of the IJC batch:
    blocking: (b) redrawn on one common mm axis (change of the trend line since water year 1980) for the mean-level term, the surge
      and the tide, so that the size of the surge and tide trends is read against the level-term rise (v2: surge and tide on their own
      axes in m, the level-term slopes not drawn); the surge quantity is named "Mean daily max surge" (v2: "Annual mean surge (m)",
      which did not describe the annual mean of the daily maximum surge).
    minor: (a) in mm with the label "Mean-level term (mm)"; panel letters inset 1 mm with opaque boxes and the (a) keys in square
      frames; (c) on grayC_r instead of batlow (batlow reused the hues of the sea colours); no-tide mouth as a white circle with a
      cross, key "No tide series"; Rioni delta corner closed; Sea of Marmara leader; sea labels 1 mm from the spines; the notes state
      every period, the Marmara station sets, the widths of spec r9 only, thousands separators in the counts and the PNG size from its
      pixels. The v4 numbers are unchanged; figure v1 and v2 and their values tables kept. Script state before v4 in
      code/_prev/90_p2_ijc_fig02_water_level_components_prev_review2.py.
  figure v4 (24 September 2026), review round 2 of the IJC batch:
    blocking: (b) re-laid as a dot and whisker chart of the linear trend (mm per decade) of the sea median annual series, the four seas
      side by side in each component on one shared axis, with the 95 % interval of each slope and open markers where p >= 0.05, so that
      all 12 values and their intervals can be read and the surge and tide trends are not shown as rises (v3: slope chart of the change
      of the trend lines since 1980, 7 of the 12 bold lines hidden, no uncertainty); the intervals, p values, Kendall tau and its p
      value and the residual lag-1 autocorrelation are rows of the values table. The station trend lines are no longer drawn (their
      values stay in the table, panel not_drawn).
    minor: (a) medians drawn dark to light with a white casing (Aegean Sea median hidden under the Mediterranean lines in v3); labels
      Mean-level component (mm), Linear trend (mm per decade) and Tide, 99th percentile (m); (c) in six 0.05 m classes with a larger
      lightness step at 0.15 m and every class edge labelled up to 0.30 m (v3: continuous grayC_r to 0.26 m, end unlabelled, mouths on
      both sides of 0.15 m 2 to 4.5 L* units apart); close_corner tests the whole corner box (v3: lower left corner only); the notes
      record the overlapping mouth markers of (c), state that the check counts are taken at export, give the CIEDE2000 values to two
      decimals and write the file paths with forward slashes. The v4 numbers and the figure v3 rows are unchanged. Script state of
      the v4 run in code/_prev/90_p2_ijc_fig02_water_level_components_prev_casingfmt.py.
  figure v5 (24 September 2026), review round 2, notes format fix: the drawing and the values of figure v4; the notes give the casing
    width of (a) to two decimals (the v4 notes wrote 0.2 pt for the drawn 0.25 pt) and the corner comparison as yes or no. Figure v4
    and its values table are kept. Script state of the v5 run in code/_prev/90_p2_ijc_fig02_water_level_components_prev_senmbb.py.
  figure v6 (24 September 2026), review round 3:
    blocking: the whiskers of (b) were labelled 95 % intervals, but the OLS intervals and p values assume independent residuals, and
      the residuals of the mean-level series have a lag-1 autocorrelation of 0.95 to 0.98 (the rise accelerates). (b) now draws the
      Theil-Sen slope of every sea median series with a 95 % moving-block bootstrap interval (one method for all 12 series; block
      length, replicates and seed in the notes and the values meta) and fills a marker where that interval excludes 0; key "Sen slope,
      95 % block-bootstrap interval". The OLS rows of figure v4 stay in the values table (panel not_drawn), with the bootstrap
      intervals at other block lengths and the Sen (1968) interval under independence for comparison. The y axis of (b) runs from -5
      to 40 mm per decade (v5: -3 to 30), so that the wider intervals and the letter box fit.
    unit: (c) in cm (0 to 30 cm, classes of 5 cm, the 15 cm mark), as Table 2 (tables/IJC/table02_mouths_by_sea_v4.csv); the values
      table keeps m. Everything else of v5 unchanged; figure v1 to v5 and their values tables kept. Script state of the v6 run in
      code/_prev/90_p2_ijc_fig02_water_level_components_prev_round4.py.
  figure v7 (25 September 2026), review round 4:
    blocking: the moving-block bootstrap of the pairs of figure v6 (one block length of 10 water years) was not calibrated as a 95 %
      interval (reviewer Monte Carlo: coverage 0.97 to 0.99 and 1.7 times too wide for the near-independent surge and tide series,
      0.71 to 0.83 for a persistent linear series, 1.00 and 4.6 times too wide for a curved one; bootstrap medians off the Sen
      slope; end years under-sampled). (b) now draws, for all 12 series with one method, the AR(1) residual bootstrap interval of the
      Sen slope (design kept: the water years are fixed) at the percentile level calibrated by Monte Carlo to 95 % coverage over the
      surge and tide designs, with the coverage of every series checked on independent simulations; the residual circular block
      bootstrap with a Wilks block length per series (the reviewer's suggestion) is recorded for comparison with its coverage (not
      drawn; 0.90 to 0.93 at the plain 95 % level in development). The four mean-level whiskers are not drawn (text "Interval not
      drawn"); their intervals, the Monte Carlo coverage under a persistent linear and a curved model, and the largest trend-free
      Sen slope are recorded. The notes list each whisker arm that is hidden by or fused with its marker (v6 tested the symmetric
      half-length only).
    minor: no bootstrap p value (v6: 2 x the smaller share of the replicates, not a test p value; the v6 rows are kept, not drawn,
      with a p of 0.000000 defined as below 0.0001); y axis -5 to 30 with a tick at -5 (v6: -5 to 40, no tick below 0); key title
      "Sen slope," / "95 % bootstrap interval", entries "Interval excludes 0" and "Interval includes 0"; y label Sen slope (mm per
      decade) (v6: Linear trend); group labels on shared baselines; (c) colour bar 0.04 degrees higher so that its frame is at least
      1 mm from the map spines; the notes state that (c) shows set B (22 mouths at or above 15 cm) while Table 2 v4 counts set A (20).
      Everything else of v6 unchanged; figure v1 to v6 and their values tables kept. Script state of the v7 run in
      code/_prev/90_p2_ijc_fig02_water_level_components_prev_descriptive.py.
  figure v8 (25 September 2026), decision of 25 September 2026 (not reopened here): (b) purely descriptive. Marker: the Theil-Sen
    slope of the sea median series (as v6 and v7); whisker: the 10th to 90th percentile of the Theil-Sen slopes of the stations of
    that sea (full range below 5 stations; none here); no test, no p value, no interval, no filled or open distinction (every
    marker the same ring, the whisker drawn over its white face without caps, so that a station spread shorter than the ring radius
    stays visible); key "Sea median, Theil-Sen slope" and "Stations, 10th to 90th percentile"; y axis -5 to 30 as v7 (a top at 25 put the letter (b) over the Black Sea ring);
    y label Theil-Sen slope (mm per decade); text "Interval not drawn" removed. The bootstrap rows of figure v6 and v7 are computed
    only with --bootstrap (the default run takes about a minute); the default values table holds the figure v5 rows and the v8
    rows. Panels (a) and (c) unchanged from v7. Figure v1 to v7 and their values tables kept. Script state of the v8 run in
    code/_prev/90_p2_ijc_fig02_water_level_components_prev_roundcaps.py.
  figure v9 (25 September 2026), check of figure v8 by the builder: the whiskers of (b) with round ends (v8: butt ends; the four
    whiskers shorter than their 0.35 mm width, mean-level Sea of Marmara and tide Black Sea, Sea of Marmara and Mediterranean Sea,
    drew a short horizontal dash inside the ring that reads as a minus sign; with round ends they show as a dot); the round end
    extends the drawn line by half its width (0.18 mm on the page, 0.13 mm per decade) beyond each percentile, stated in the notes;
    the key glyph with round ends too. Values and everything else as v8; figure v8 and its values table kept. Script state of the
    v9 run in code/_prev/90_p2_ijc_fig02_water_level_components_prev_keyglyph.py.
  figure v10 (25 September 2026), review of figure v9 (minor items only; the shared axis of (b), the not-drawn OLS rows and the
    README index are left to the author and the orchestrator): the key glyph of "Stations, 10th to 90th percentile" is the grey
    ring with the 9 pt grey bar drawn over it (v9: the bar alone, which did not look like the rings with a short bar or a dot inside
    that the plot shows); notes: the not-drawn station slopes and the slopes over W1 named as OLS slopes in mm per year (x 10 for mm
    per decade), with the drawn Theil-Sen station medians beside them; "no p value is computed" corrected to "none is drawn" (the
    OLS t-test and Mann-Kendall p values of figure v4 and v5 are computed and kept, not drawn); the stations outside each whisker
    counted (with 5 stations the linear 10th and 90th percentiles leave 2 of 5 outside); the print-size reading of (b) (whiskers
    wholly inside the ring, dots, the spread in mm per decade below which a whisker reads as a dot); the key position in mm per
    decade; the flag written as "the bootstrap flag of the script" (no double hyphen in the notes or the values meta). Values as
    figure v8 and v9; figure v1 to v9 kept.

Created 24 September 2026 (IJC retarget, figure batch; script number 90).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys
import json
import time
import argparse
import importlib
import io
import re

import numpy as np
import pandas as pd

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
sys.path.insert(0, _P2 + "/code")
import matplotlib                      # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt        # noqa: E402
import matplotlib.patheffects as pe    # noqa: E402
from matplotlib.lines import Line2D    # noqa: E402
import p2_config as C                  # noqa: E402
import p2_figstyle_ijc as FI           # noqa: E402
import p2_map_helpers as MH            # noqa: E402

F85 = importlib.import_module("85_p2_fig02_water_level_components")    # batch 1 script: build_values and helpers, imported unchanged

NAME = "fig02_water_level_components_ijc"
SCRIPT = "code/90_p2_ijc_fig02_water_level_components.py"
SCRIPT_VERSION = ("v10 (25 September 2026, descriptive (b): sea median Theil-Sen slope, station 10th to 90th percentile, round whisker ends, key glyph "
                  "ring with bar; bootstrap rows only with the bootstrap flag of the script)")
LOG_STEM = "90_p2_ijc_fig02_water_level_components"
V4_VALUES = C.TABLES + "/p2_fig02_water_level_components_values_v4.csv"
IJC_V3_VALUES = FI.FIGVALUES_IJC + "/p2_fig02_water_level_components_ijc_values_v3.csv"
IJC_V5_VALUES = FI.FIGVALUES_IJC + "/p2_fig02_water_level_components_ijc_values_v5.csv"
IJC_V6_VALUES = FI.FIGVALUES_IJC + "/p2_fig02_water_level_components_ijc_values_v6.csv"
IJC_V7_VALUES = FI.FIGVALUES_IJC + "/p2_fig02_water_level_components_ijc_values_v7.csv"
TABLE02_V4 = C.TABLES + "/IJC/table02_mouths_by_sea_v4.csv"        # set A count at or above 15 cm, notes cross-check only
YEARS = F85.YEARS                          # water years 1980 to 2023 (level_years of series v2)
W1_YEARS = np.arange(1981, 2024)           # W1 of spec 2.5: water years 1981 to 2023 (15,706 days); slopes recorded, not drawn
THRESHOLD_M = F85.THRESHOLD_M              # 0.15 m (H4a)
CMAP_TIDE = "grayC_r"                      # single-hue map, white to black (v2: batlow, hues of the sea colours)
# v4: six classes of 0.05 m from 0 to 0.30 m; grey levels sampled from grayC_r at CIELAB L* of about 96, 81, 66 below the 0.15 m
# threshold and 44, 29, 14 above it (steps of about 15 L* units within each side, 22 across the threshold)
TIDE_EDGES = (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
TIDE_FRACS = (0.035, 0.158, 0.31, 0.577, 0.742, 0.884)
VMIN, VMAX = TIDE_EDGES[0], TIDE_EDGES[-1]  # 0.00 to 0.30 m (v3: 0.00 to 0.26 m, continuous)
M_TO_CM = 100.0                            # v6: (c) drawn in cm (value x 100), the unit of Table 2 (table02_mouths_by_sea_v4); the values table keeps m
TIDE_EDGES_CM = tuple(int(round(M_TO_CM * e)) for e in TIDE_EDGES)      # 0, 5, ..., 30 cm
VMIN_CM, VMAX_CM = TIDE_EDGES_CM[0], TIDE_EDGES_CM[-1]
THRESHOLD_CM = int(round(M_TO_CM * F85.THRESHOLD_M))                    # 15 cm (0.15 m, H4a)
CBAR_TICKS = TIDE_EDGES_CM                 # every class edge labelled in cm (v5: in m, 0, 0.05, 0.1, ... 0.3; v3: 0, 0.1, 0.15, 0.2)
CBAR_N = 60                                # colour bar rectangles, 10 per class, so that the class edges fall on rectangle edges
CBAR_LON = (37.75, 44.55)                  # colour bar extent in the Syrian and Iraqi strip (v3: 38.9 to 44.6)
CBAR_LAT = (35.84, 36.04)                  # v7: 0.04 degrees higher than v3 to v6 (35.80 to 36.00), frame at least 1 mm from the bottom spine
CBAR_FRAME_FLOOR = 35.36                   # lowest frame edge (v6: 35.32)
KEY_SPINE_GAP_MM = 1.0                     # keys of (c) at least 1 mm from the map spines (as the letter boxes)
LW_STATION, ALPHA_STATION, LW_MEDIAN = F85.LW_STATION, F85.ALPHA_STATION, F85.LW_MEDIAN   # 0.45 pt at 60 %, 1.3 pt (v4 values)
MEDIAN_CASING_PT = 0.25                    # white casing on each side of the bold sea medians of (a) (development test: 0.5 pt hid the Black Sea
                                           # median in 5 water-year columns, 0.2 to 0.3 pt in none)
A_MEDIAN_ORDER = ("Black Sea", "Mediterranean", "Aegean", "Marmara")      # drawing order of the medians of (a): dark first, light last
MARKER_S = 20.0                            # mouth markers of (c) in pt squared (v4: 15 at 12 cm)
THR_BELOW_DEG, THR_ABOVE_DEG = 0.05, 0.025     # threshold line beyond the colour bar (degrees of latitude), as in figure v2
KEY_EDGE, KEY_LW = "#333333", 0.6          # frame of the letter boxes and map keys (p2_map_helpers), used for the (a) keys too
LETTER_INSET_CM = 0.10                     # letter box 1 mm inside the left and top spines
LABEL_GAP_MM = 1.0                         # sea labels at least 1 mm from the map spines
COLS = ["panel", "quantity", "sea_r2", "p1_station", "hyriv", "water_year", "value", "unit", "n", "lon", "lat"]
B_COMPONENTS = (("level_term", "Mean-level\ncomponent"), ("surge", "Mean daily\nmax surge"), ("tide", "Annual\nmax tide"))
B_SERIES = {"level_term": "level_term_sea_median", "surge": "surge_annual_mean_sea_median", "tide": "tide_annual_max_sea_median"}
B_SLOPE_V4 = {"level_term": "level_term_sea_median_slope", "surge": "surge_sea_median_slope", "tide": "tide_sea_median_slope"}
B_SEA_OFFSETS = (-0.3, -0.1, 0.1, 0.3)     # x of the four seas within a group (group centres at 0, 1, 2)
B_XLIM = (-0.55, 2.55)
B_YLIM, B_YTICKS = (-5.0, 30.0), (-5, 0, 5, 10, 15, 20, 25, 30)   # v8: kept from v7 (a top at 25 puts the letter box of (b) over the Black Sea ring; v6: -5 to 40, ticks from 0; v5: -3 to 30)
B_MS, B_MEW_FILLED, B_MEW_OPEN = 5.0, 0.6, 1.2     # marker diameter (pt) and edge widths (pt) of (b) (v8: every marker the open ring, B_MEW_OPEN)
B_ELW, B_CAPSIZE = 1.0, 2.0                # whisker width and cap half-length (pt) (v8: no caps; B_CAPSIZE used by the --bootstrap record only)
# v8: (b) purely descriptive (decision of 25 September 2026): marker the Theil-Sen slope of the sea median series; whisker the
# STATION_PCT percentiles (numpy quantile, linear) of the Theil-Sen slopes of the station series of that sea, the full station
# range where a sea has fewer than STATION_MIN_N stations; every marker the same ring (white face), the whisker drawn over it
B_STATION_SERIES = {"level_term": "level_term", "surge": "surge_annual_mean", "tide": "tide_annual_max"}
STATION_PCT = (10.0, 90.0)
STATION_MIN_N = 5


def ordinal(x):
    """10 -> 10th, 90 -> 90th, 1 -> 1st, 2 -> 2nd, 3 -> 3rd (for the percentile names in the notes and meta)."""
    n_ = int(round(x))
    return "%d%s" % (n_, "th" if 10 <= n_ % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(n_ % 10, "th"))


PCT_TXT = "%s to %s percentile" % (ordinal(STATION_PCT[0]), ordinal(STATION_PCT[1]))
B_KEY_V8 = ("Sea median, Theil-Sen slope", "Stations, 10th to 90th percentile")
B_KEY_V8_RANGE = "Stations, 10th to 90th percentile\n(range where fewer than 5)"    # second entry when a sea has fewer than 5 stations
B_KEY_WHISKER_PT = 9.0                     # length of the whisker glyph in the key (pt)
B_KEY_RING_WITH_BAR = True                 # v10: the whisker glyph of the key is the grey ring with the bar drawn over it (v8 and v9: the bar alone)
BOOT_FLAG_TXT = "the bootstrap flag of the script"      # v10: the flag in words in the notes and the values meta (no double hyphen)
B_YLABEL_V8 = "Theil-Sen slope (mm per decade)"
B_DOT_MM = 0.2                             # whiskers shorter than this on the page read as a dot (v9, round ends) (v8, butt ends: a short dash or nothing)
B_WHISKER_CAP = "round"                    # v9: round ends, so that a whisker shorter than its width shows as a dot (v8: butt, a dash that read as a minus sign)
ALPHA_TEST = 0.05                          # v4 and v5: filled marker where the two-sided OLS p was below 0.05; v6: 1 - SEN_LEVEL
DECADE = 10.0                              # mm per year x 10 = mm per decade
# v6: trends of (b), one method for all 12 sea median series (autocorrelation-robust): Theil-Sen slope (median of the pairwise slopes,
# scipy.stats.theilslopes) with a 95 % percentile interval from a moving-block bootstrap (Künsch 1989) of the (water year, value)
# pairs: each replicate joins ceil(44 / L) blocks of L consecutive water years whose start years are drawn uniformly with replacement
# from the 44 - L + 1 possible starts, keeps the first 44 pairs and takes the Sen slope over its pairs with distinct water years.
# Block length L from the rule of Wilks (1997, J. Climate 10, 65-82): L = (n - L + 1)^((2/3)(1 - n'/n)), n' = n (1 - r1) / (1 + r1),
# at the largest lag-1 autocorrelation r1 of the residuals from the Sen line over the 12 series, rounded to the nearest integer and
# used for all 12 (asserted equal to SEN_BLOCK_LEN); marker filled where the interval excludes 0.
SEN_LEVEL = 0.95
SEN_B = 10000                              # bootstrap replicates per series
SEN_SEED = 20260924                        # numpy default_rng([SEN_SEED, component index, sea index, block length]) per series
SEN_BLOCK_LEN = 10                         # water years (Wilks rule at r1 = 0.98, 10.4, rounded)
SEN_BLOCK_SENS = (1, 2, 4, 6, 8, 12)       # other block lengths, intervals recorded (panel not_drawn); 1 is the pairs bootstrap without blocks
SEN_CHUNK = 2000                           # replicates per vectorised batch
# v7: interval of (b), one method for all 12 series: AR(1) residual bootstrap of the Sen slope (the design is kept: the water years
# are fixed; the Sen line is kept and the residuals are rebuilt as an AR(1) series), percentile interval at a level calibrated by
# Monte Carlo (Loh 1987, J. Am. Stat. Assoc. 82, 155-162) so that it covers the true slope in ARB_TARGET of the simulated surge and
# tide series; the calibrated level is used for all 12 series; the coverage of every series is checked on independent simulations.
# A replicate: e*_1 a centred residual drawn at random, e*_t = phi e*_(t-1) + u*_t with u*_t drawn with replacement from the centred
# innovations u_t = e_t - phi e_(t-1) of the centred residuals, phi = (n r1 + 1) / (n - 4) capped at 0.99 (the bias correction of
# Kendall 1954), r1 the lag-1 autocorrelation of the residuals from the Sen line (the *_sen_resid_lag1 row of figure v6); the
# replicate slope is the Sen slope of the Sen line plus e* (= Sen slope + Sen(e*)). Development Monte Carlo (scratch, 300 series
# per design): at the plain 95 % level the coverage was 0.86 to 0.91 with the raw r1 and 0.88 to 0.92 with the corrected phi.
ARB_TARGET = 0.95
ARB_B = 10000                              # bootstrap replicates of each observed series
ARB_SEED = 20260924                        # numpy default_rng([ARB_SEED, stage, component index, sea index]); stages in ARB_STAGES
ARB_STAGES = dict(observed=0, calibration=1, check=2, curved=3, trend_free=4, cbb_observed=5, cbb_check=6)
ARB_PHI_CLIP = 0.99                        # |phi| cap of the simulated and bootstrap AR(1) (the observed phi are 0.08 to 0.98)
ARB_CHUNK = 2000
MC_NS = 400                                # simulated series per Monte Carlo design
MC_B = 999                                 # bootstrap replicates per simulated series
MC_BURN = 100                              # burn-in steps of the simulated AR(1) noise (stationary start)
B_WHISKER = {"level_term": False, "surge": True, "tide": True}      # v7: the four mean-level whiskers are not drawn
B_LEVEL_NOTE = "Interval\nnot drawn"       # text under the mean-level markers of (b)
B_LEVEL_NOTE_GAP_MM = 1.2                  # gap between the lowest mean-level marker edge and the text
B_GROUP_PAD_PT = 3.0                       # group labels: first line cap top 3 pt below the axes (the tick pad of figure v6)
B_KEY_TITLE = "Sen slope,\n95 % bootstrap interval"           # v6: "Sen slope, 95 %\nblock-bootstrap interval"; v5: "Trend, 95 % interval"
B_KEY_ENTRIES = ("Interval excludes 0", "Interval includes 0")  # marker fill by the interval (v6: Excludes 0, Includes 0; v5: p < 0.05, p ≥ 0.05)
B_YLABEL = "Sen slope (mm per decade)"     # v6 and v5: Linear trend (mm per decade)
A_YLIM_MM, A_YTICKS_MM = (-65.0, 100.0), (-50, 0, 50, 100)
# panel roles (quantity: (batch 1 v4 panel, figure v3 panel, figure v4 and v5 panel, figure v6 panel, figure v7 panel; the fifth
# column is added below)); every quantity not listed keeps its panel; None where the quantity did not exist yet
PANEL_ROLES = {
    "surge_trend_fit": ("b", "b_input", "not_drawn", "not_drawn"), "tide_trend_fit": ("b", "b_input", "not_drawn", "not_drawn"),
    "surge_trend_fit_sea_median": ("b", "b_input", "not_drawn", "not_drawn"), "tide_trend_fit_sea_median": ("b", "b_input", "not_drawn", "not_drawn"),
    "surge_station_slope": ("b", "b", "not_drawn", "not_drawn"), "tide_station_slope": ("b", "b", "not_drawn", "not_drawn"),
    "surge_sea_median_slope": ("b", "b", "b_input", "not_drawn"), "tide_sea_median_slope": ("b", "b", "b_input", "not_drawn"),
    "level_term_slope": ("not_drawn", "b", "not_drawn", "not_drawn"),
    "level_term_trend_fit": (None, "b_input", "not_drawn", "not_drawn"), "level_term_trend_fit_sea_median": (None, "b_input", "not_drawn", "not_drawn"),
    "level_term_sea_median_slope": (None, "b", "b_input", "not_drawn"),
    "level_term_trend_change": (None, "b", "not_drawn", "not_drawn"), "surge_trend_change": (None, "b", "not_drawn", "not_drawn"),
    "tide_trend_change": (None, "b", "not_drawn", "not_drawn"),
    "level_term_trend_change_sea_median": (None, "b", "not_drawn", "not_drawn"), "surge_trend_change_sea_median": (None, "b", "not_drawn", "not_drawn"),
    "tide_trend_change_sea_median": (None, "b", "not_drawn", "not_drawn")}
# v6: the OLS rows of figure v4 (drawn in (b) in figure v4 and v5) are no longer drawn
for _q in ("level_term", "surge", "tide"):
    for _s, _p in (("_decade", "b"), ("_ci95_low", "b"), ("_ci95_high", "b"), ("_p", "b"), ("_se", "b_input")):
        PANEL_ROLES[_q + "_sea_median_trend" + _s] = (None, None, _p, "not_drawn")
# v7: a fifth column, the figure v7 panel (the same as figure v6 for every quantity above); the moving-block bootstrap rows of
# figure v6 (whisker and fill of (b) in figure v6) are no longer drawn
PANEL_ROLES = {_q: _r + (_r[-1],) for _q, _r in PANEL_ROLES.items()}
for _q in ("level_term", "surge", "tide"):
    for _s, _p in (("_mbb95_low", "b"), ("_mbb95_high", "b"), ("_mbb_p", "b_input")):
        PANEL_ROLES[_q + "_sea_median_sen" + _s] = (None, None, None, _p, "not_drawn")
# v8: a sixth column, the figure v8 panel (the same as figure v7 for every quantity above); the AR(1) bootstrap interval rows of
# figure v7 (whisker of the surge and tide, marker fill of the mean-level component) are no longer drawn (they exist only with
# --bootstrap; build_table skips the quantities of figure v6 and v7 that the default run does not compute)
PANEL_ROLES = {_q: _r + (_r[-1],) for _q, _r in PANEL_ROLES.items()}
for _q in ("level_term", "surge", "tide"):
    for _s in ("_arb_low", "_arb_high"):
        PANEL_ROLES[_q + "_sea_median_sen" + _s] = (None, None, None, None, "b" if _q != "level_term" else "b_input", "not_drawn")
BOOT_ONLY_PREFIX = tuple(_q + "_sea_median_sen_" for _q in ("level_term", "surge", "tide"))      # rows of figure v6 and v7 (with --bootstrap)
BOOT_KEEP = tuple(_q + "_sea_median_sen_decade" for _q in ("level_term", "surge", "tide"))        # ... except the drawn Sen slope (also a v8 row)
# Rioni delta corner of Georgia (outside Türkiye; no mouth of set B): mask closed (disk radius in mask pixels) and holes filled there
CORNER_BOX = (41.50, 41.60, 42.30, 42.80)  # lon0, lat0, lon1, lat1
CORNER_CLOSE_PX = 4
MARMARA_LEADER_END = (27.62, 40.84)        # sea point of the Sea of Marmara (asserted sea on the mask)
# corner counts of the figure v3 run (log of 24 September 2026 20:52:18, lower-left test only), compared with the whole-box test of v4
V3_CORNER = dict(vertices_in_box_before=539, vertices_in_box_after=129, segments_inside_box_before=4, segments_inside_box_after=0, max_shift_outside_box_deg=0.0)
REVISION = ("figure v10 (25 September 2026), review of figure v9: the key glyph of Stations, 10th to 90th percentile is the grey ring with "
            "the grey bar drawn over it, as a whisker is drawn over its ring in (b) (v9: the bar alone); the notes name the not-drawn station "
            "slopes and slopes over W1 as OLS slopes, state that the OLS and Mann-Kendall p values of figure v4 and v5 are computed and kept "
            "in the values table but not drawn (v9: not computed, which was wrong), count the stations outside each whisker, record the "
            "print-size reading of (b) and the key position, and write the bootstrap flag in words; values as v8 and v9; figure v1 to v9 "
            "kept. "
            "Figure v9 (25 September 2026): as figure v8 with round whisker ends in (b) (v8: butt ends, so that the four whiskers shorter than "
            "their 0.35 mm width drew a short dash inside the ring that reads as a minus sign; a round end extends the drawn line by 0.18 mm on the "
            "page, 0.13 mm per decade, beyond each percentile); values as v8. Figure v8 (25 September 2026), decision of 25 September 2026: (b) purely descriptive; marker the Theil-Sen slope of the sea "
            "median series (as v6 and v7), whisker the 10th to 90th percentile of the Theil-Sen slopes of the stations of that sea (every sea "
            "has at least 5 stations, so no whisker is a full range); no significance test, no p value, no interval, no filled or open "
            "distinction (every marker the same ring with a white face; the whisker drawn over it without caps); key Sea median, Theil-Sen "
            "slope and Stations, 10th to 90th percentile; y axis -5 to 30 as v7; y label Theil-Sen slope (mm per decade) (v7: Sen "
            "slope); text Interval not drawn removed; the bootstrap rows of figure v6 and v7 are computed only with " + BOOT_FLAG_TXT + " and "
            "are not in the default values table (they stay in the figure v6 and v7 values tables); panels (a) and (c) unchanged from v7; "
            "figure v1 to v7 kept")
REVISION_V7 = ("figure v7 (25 September 2026), review round 4: the whiskers of (b) are the AR(1) residual bootstrap interval of the Sen slope "
            "(one method for all 12 series, water years fixed) at the percentile level calibrated by Monte Carlo to 95 % coverage over the "
            "surge and tide designs, with the coverage of every series checked on independent simulations (v6: moving-block bootstrap of "
            "the pairs with one block length of 10 water years, not calibrated: too wide for surge and tide, under or over coverage for the "
            "mean-level series); the four mean-level whiskers are not drawn, text Interval not drawn (no method is calibrated for a curved "
            "rise with residual lag-1 autocorrelation 0.95 to 0.98; their intervals and Monte Carlo coverage are recorded); fill where the "
            "interval excludes 0 (the same 4 filled and 8 open markers as v6); no bootstrap p value; key Sen slope, 95 % bootstrap "
            "interval with the entries Interval excludes 0 and Interval includes 0; y label Sen slope (mm per decade); y axis -5 to 30 with "
            "a tick at -5 (v6: -5 to 40, ticks from 0); group labels on shared baselines; hidden and fused whisker arms tested arm by arm; "
            "(c) colour bar 0.04 degrees higher (frame at least 1 mm from the spines); the residual circular block bootstrap with a Wilks "
            "block length per series and the v6 rows are kept as not_drawn; v4 numbers and the figure v3, v5 and v6 rows unchanged; figure "
            "v1 to v6 kept")

# layout in cm from the lower left corner of the 17.0 cm wide figure
WIDTH = FI.WIDTH_FULL_CM                   # 17.0
MAP_BOX = MH.BOX_DEFAULT                   # (25, 45, 35.3, 42.7)
MAP_X0, MAP_Y0, MAP_W = 1.45, 0.55, 14.95
MAP_H = MAP_W * (MAP_BOX[3] - MAP_BOX[2]) * MH.ASPECT / (MAP_BOX[1] - MAP_BOX[0])      # 7.12 cm at the map aspect of 39° N
RIGHT = MAP_X0 + MAP_W                     # 16.40: right edge of the map and of the top row
TOP_Y0, TOP_H = round(MAP_Y0 + MAP_H + 1.18, 3), 4.60     # v4: 4.60 cm (v3: 4.25 cm and 0.78 cm above for the sub-panel titles)
RECT_A = (1.45, TOP_Y0, 6.30, TOP_H)
B_X0 = 9.10
RECT_B = (B_X0, TOP_Y0, round(RIGHT - B_X0, 4), TOP_H)
HEIGHT = round(TOP_Y0 + TOP_H + 0.40, 2)


# ------------------------------------------------------------------------------------------------ values
def add_v3_rows(df, log):
    """Rows added in figure v3, computed from the v4 rows (full precision): the OLS trend line of the level term per station and of
    the sea median level-term series, the change of every drawn trend line since water year 1980 (mm), and the slopes over W1 (water
    years 1981 to 2023; not drawn). Returns a DataFrame of the new rows."""
    y0, y1 = int(YEARS[0]), int(YEARS[-1])
    span = y1 - y0
    add = []
    one = lambda q, st: df[(df.quantity == q) & (df.p1_station == st)]            # noqa: E731
    # level term: station trend lines (the slope row exists in v4 as level_term_slope)
    a = df[(df.panel == "a") & (df.quantity == "level_term")]
    lt_fit = {}
    for st, g in a.groupby("p1_station", sort=False):
        g = g.sort_values("water_year")
        assert list(g.water_year) == [int(y) for y in YEARS], st
        sl, f0, f1 = F85.ols_fit(YEARS, g.value.to_numpy(float))
        v4sl = float(one("level_term_slope", st).value.iloc[0])
        assert abs(sl * 1000.0 - v4sl) < 1e-9, ("level term slope differs from v4", st, sl * 1000.0, v4sl)
        base = dict(sea_r2=g.sea_r2.iloc[0], p1_station=int(st), hyriv=g.hyriv.iloc[0])
        lt_fit[int(st)] = (base, sl, f0, f1)
        add += [dict(base, panel="b_input", quantity="level_term_trend_fit", water_year=yy, value=f, unit="m") for yy, f in ((y0, f0), (y1, f1))]
    # change of the station trend lines since water year 1980 (mm): 0 at 1980, (fit 2023 - fit 1980) x 1,000 = slope x 43 at 2023
    for q in ("level_term", "surge", "tide"):
        if q == "level_term":
            items = [(st, b_, sl * 1000.0, f0, f1) for st, (b_, sl, f0, f1) in lt_fit.items()]
        else:
            items = []
            for st in df[df.quantity == q + "_station_slope"].p1_station.tolist():
                fit = one(q + "_trend_fit", st).sort_values("water_year")
                assert list(fit.water_year) == [y0, y1], (q, st)
                r0 = fit.iloc[0]
                items.append((int(st), dict(sea_r2=r0.sea_r2, p1_station=int(st), hyriv=r0.hyriv), float(one(q + "_station_slope", st).value.iloc[0]),
                              float(fit.value.iloc[0]), float(fit.value.iloc[1])))
        for st, base, sl_mm, f0, f1 in items:
            ch = (f1 - f0) * 1000.0
            assert abs(ch - sl_mm * span) < 1e-6, ("trend change differs from slope x %d" % span, q, st, ch, sl_mm * span)
            add += [dict(base, panel="b", quantity=q + "_trend_change", water_year=y0, value=0.0, unit="mm"),
                    dict(base, panel="b", quantity=q + "_trend_change", water_year=y1, value=ch, unit="mm")]
    # sea medians: trend of the sea median level-term series; change of the bold lines since 1980 for the three components
    for sea in FI.SEA_ORDER:
        med = df[(df.quantity == "level_term_sea_median") & (df.sea_r2 == sea)].sort_values("water_year")
        assert list(med.water_year) == [int(y) for y in YEARS], sea
        n_ = int(med.n.iloc[0])
        sl, f0, f1 = F85.ols_fit(YEARS, med.value.to_numpy(float))
        base = dict(sea_r2=sea, p1_station=-1, hyriv="", n=n_)
        add.append(dict(base, panel="b", quantity="level_term_sea_median_slope", water_year=-1, value=sl * 1000.0, unit="mm per year"))
        add += [dict(base, panel="b_input", quantity="level_term_trend_fit_sea_median", water_year=yy, value=f, unit="m") for yy, f in ((y0, f0), (y1, f1))]
        fits = {"level_term": (sl * 1000.0, f0, f1, n_)}
        for q in ("surge", "tide"):
            fm = df[(df.quantity == q + "_trend_fit_sea_median") & (df.sea_r2 == sea)].sort_values("water_year")
            sm = df[(df.quantity == q + "_sea_median_slope") & (df.sea_r2 == sea)]
            assert list(fm.water_year) == [y0, y1] and len(sm) == 1, (q, sea)
            fits[q] = (float(sm.value.iloc[0]), float(fm.value.iloc[0]), float(fm.value.iloc[1]), int(sm.n.iloc[0]))
        for q, (sl_mm, f0_, f1_, nq) in fits.items():
            ch = (f1_ - f0_) * 1000.0
            assert abs(ch - sl_mm * span) < 1e-6, ("sea trend change differs from slope x %d" % span, q, sea)
            b2 = dict(sea_r2=sea, p1_station=-1, hyriv="", n=nq)
            add += [dict(b2, panel="b", quantity=q + "_trend_change_sea_median", water_year=y0, value=0.0, unit="mm"),
                    dict(b2, panel="b", quantity=q + "_trend_change_sea_median", water_year=y1, value=ch, unit="mm")]
    # W1 (water years 1981 to 2023): slopes of the sea median series and medians of the station slopes, recorded, not drawn
    series = {"level_term": ("level_term", "level_term_sea_median"), "surge": ("surge_annual_mean", "surge_annual_mean_sea_median"),
              "tide": ("tide_annual_max", "tide_annual_max_sea_median")}
    w1 = {}
    for sea in FI.SEA_ORDER:
        for q, (q_st, q_med) in series.items():
            med = df[(df.quantity == q_med) & (df.sea_r2 == sea) & (df.water_year >= W1_YEARS[0])].sort_values("water_year")
            assert list(med.water_year) == [int(y) for y in W1_YEARS], (q, sea)
            sl_med = F85.ols_fit(W1_YEARS, med.value.to_numpy(float))[0] * 1000.0
            st_rows = df[(df.quantity == q_st) & (df.sea_r2 == sea) & (df.water_year >= W1_YEARS[0])]
            sls = []
            for st, g in st_rows.groupby("p1_station", sort=False):
                g = g.sort_values("water_year")
                assert list(g.water_year) == [int(y) for y in W1_YEARS], (q, st)
                sls.append(F85.ols_fit(W1_YEARS, g.value.to_numpy(float))[0] * 1000.0)
            base = dict(sea_r2=sea, p1_station=-1, hyriv="", water_year=-1, unit="mm per year", panel="not_drawn")
            add.append(dict(base, quantity=q + "_sea_median_slope_w1", value=sl_med, n=int(med.n.iloc[0])))
            add.append(dict(base, quantity=q + "_station_slope_median_w1", value=float(np.median(sls)), n=len(sls)))
            w1["%s %s" % (q, sea)] = (round(sl_med, 3), round(float(np.median(sls)), 3), len(sls))
    new = pd.DataFrame(add)
    log("v3 rows: %s added (%s); W1 slopes (sea median series, median of station slopes, stations) %s" % (
        FI.fmt_thousands(len(new)), dict(new.groupby("quantity").size()), w1))
    return new


def add_v4_rows(df, log):
    """Rows added in figure v4 (drawn in (b)): for each component and sea, the ordinary least squares trend of the sea median annual
    series over water years 1980 to 2023 (44 values) in mm per decade, its standard error, the 95 % interval (Student t with 42 degrees
    of freedom), the two-sided p value of the slope, the Kendall tau of the series against the water year and its p value, and the
    lag-1 autocorrelation and standard deviation (ddof 2) of the OLS residuals. The slope is asserted equal to the sea median slope
    rows of v4 and v3 (numpy polyfit). Descriptive statistics of single input series; no dependence statistic (gate G2)."""
    from scipy import stats
    add, rec = [], {}
    yrs = np.asarray(YEARS, float)
    nd = len(yrs) - 2
    tcrit = float(stats.t.ppf(0.975, nd))
    for q, _ in B_COMPONENTS:
        for sea in FI.SEA_ORDER:
            med = df[(df.quantity == B_SERIES[q]) & (df.sea_r2 == sea)].sort_values("water_year")
            assert list(med.water_year) == [int(y) for y in YEARS], (q, sea)
            y = 1000.0 * med.value.to_numpy(float)                            # mm
            assert np.isfinite(y).all(), (q, sea)
            r = stats.linregress(yrs, y)
            v4s = df[(df.quantity == B_SLOPE_V4[q]) & (df.sea_r2 == sea)]
            assert len(v4s) == 1 and abs(float(v4s.value.iloc[0]) - r.slope) < 1e-9, ("slope differs from the v4 or v3 row", q, sea, r.slope)
            res = y - (r.intercept + r.slope * yrs)
            r1 = float(np.corrcoef(res[:-1], res[1:])[0, 1])
            kt = stats.kendalltau(yrs, y)
            tr, se = r.slope * DECADE, r.stderr * DECADE
            lo, hi = tr - tcrit * se, tr + tcrit * se
            assert (r.pvalue < ALPHA_TEST) == (lo > 0 or hi < 0), ("p value and interval disagree", q, sea, r.pvalue, lo, hi)
            n_ = int(med.n.iloc[0])
            base = dict(sea_r2=sea, p1_station=-1, hyriv="", water_year=-1, n=n_)
            pre = q + "_sea_median_trend"
            add += [dict(base, panel="b", quantity=pre + "_decade", value=tr, unit="mm per decade"),
                    dict(base, panel="b", quantity=pre + "_ci95_low", value=lo, unit="mm per decade"),
                    dict(base, panel="b", quantity=pre + "_ci95_high", value=hi, unit="mm per decade"),
                    dict(base, panel="b", quantity=pre + "_p", value=float(r.pvalue), unit="none"),
                    dict(base, panel="b_input", quantity=pre + "_se", value=se, unit="mm per decade"),
                    dict(base, panel="not_drawn", quantity=q + "_sea_median_kendall_tau", value=float(kt.statistic), unit="none"),
                    dict(base, panel="not_drawn", quantity=q + "_sea_median_kendall_p", value=float(kt.pvalue), unit="none"),
                    dict(base, panel="not_drawn", quantity=q + "_sea_median_resid_lag1", value=r1, unit="none"),
                    dict(base, panel="not_drawn", quantity=q + "_sea_median_resid_sd", value=float(np.std(res, ddof=2)), unit="mm")]
            rec["%s %s" % (q, sea)] = dict(trend=round(tr, 3), ci95=(round(lo, 3), round(hi, 3)), p=float("%.3g" % r.pvalue),
                                           kendall_p=float("%.3g" % kt.pvalue), r1=round(r1, 2))
    new = pd.DataFrame(add)
    log("v4 rows: %s added; t(0.975, %d) = %.4f; trends (mm per decade) %s" % (FI.fmt_thousands(len(new)), nd, tcrit, rec))
    return new, dict(tcrit=tcrit, dof=nd, stats=rec)


def sen_slopes_batch(X, Y, iu):
    """Theil-Sen slope of each row of X (water years) and Y (values): median of (Y_j - Y_i) / (X_j - X_i) over the pairs i < j of
    the row with X_j != X_i (pairs of a repeated water year in a bootstrap replicate carry no slope and are left out)."""
    dx = X[:, iu[1]] - X[:, iu[0]]
    dy = Y[:, iu[1]] - Y[:, iu[0]]
    with np.errstate(invalid="ignore", divide="ignore"):
        s = np.where(dx != 0, dy / dx, np.nan)
    assert np.isfinite(s).any(axis=1).all(), "a bootstrap replicate without two distinct water years"
    return np.nanmedian(s, axis=1)


def mbb_sen(yrs, y, block_len, seed_key):
    """SEN_B moving-block bootstrap replicates of the Theil-Sen slope (per year) of the pairs (yrs, y): each replicate joins
    ceil(n / L) blocks of L consecutive pairs with start indices drawn uniformly with replacement from 0 to n - L, keeps the first n
    pairs and takes the Sen slope over its pairs with distinct water years. Generator numpy default_rng(seed_key)."""
    n = len(yrs)
    L = int(block_len)
    assert 1 <= L <= n
    rng = np.random.default_rng(list(seed_key))
    k = int(np.ceil(n / L))
    iu = np.triu_indices(n, 1)
    out = np.empty(SEN_B)
    for c0 in range(0, SEN_B, SEN_CHUNK):
        b = min(SEN_CHUNK, SEN_B - c0)
        st = rng.integers(0, n - L + 1, size=(b, k))
        idx = (st[:, :, None] + np.arange(L)[None, None, :]).reshape(b, -1)[:, :n]
        out[c0:c0 + b] = sen_slopes_batch(yrs[idx], y[idx], iu)
    return out


def wilks_block_len(n, r1):
    """Block length of Wilks (1997, J. Climate 10, 65-82) for a series of n values with lag-1 autocorrelation r1: the fixed point of
    L = (n - L + 1)^((2/3)(1 - n'/n)), n' = n (1 - r1) / (1 + r1) (at least 1)."""
    n_eff = n * (1.0 - r1) / (1.0 + r1)
    a = (2.0 / 3.0) * (1.0 - min(n_eff, n) / n)
    L = 1.0
    for _ in range(1000):
        L_new = (n - L + 1.0) ** a
        if abs(L_new - L) < 1e-12:
            break
        L = L_new
    return max(1.0, float(L_new))


def boot_interval(bs):
    """95 % percentile interval (numpy quantile, linear) and two-sided bootstrap p (2 x the smaller share of replicates at or on
    either side of 0, at most 1) of the bootstrap slopes bs."""
    lo, hi = (float(v) for v in np.quantile(bs, [0.5 * (1.0 - SEN_LEVEL), 1.0 - 0.5 * (1.0 - SEN_LEVEL)]))
    p = float(min(1.0, 2.0 * min(np.mean(bs <= 0.0), np.mean(bs >= 0.0))))
    return lo, hi, p


def add_v6_rows(df, log):
    """Rows added in figure v6 (drawn in (b)): for each component and sea, the Theil-Sen slope of the sea median annual series over
    water years 1980 to 2023 (44 values, mm) in mm per decade with its 95 % moving-block bootstrap interval (block length
    SEN_BLOCK_LEN, SEN_B replicates, seed SEN_SEED), the two-sided bootstrap p value and standard deviation, the Sen (1968) 95 %
    interval under independence (scipy.stats.theilslopes), the lag-1 autocorrelation of the residuals from the Sen line, the block
    length of the Wilks (1997) rule for that series, and the bootstrap intervals at the block lengths SEN_BLOCK_SENS (not drawn).
    The drawn block length is the Wilks rule at the largest residual lag-1 autocorrelation of the 12 series, rounded (asserted equal
    to SEN_BLOCK_LEN). Descriptive statistics of single input series; no dependence statistic (gate G2)."""
    from scipy import stats
    yrs = np.asarray(YEARS, float)
    n = len(yrs)
    iu = np.triu_indices(n, 1)
    series, sen = {}, {}
    for gi, (q, _) in enumerate(B_COMPONENTS):
        for si, sea in enumerate(FI.SEA_ORDER):
            med = df[(df.quantity == B_SERIES[q]) & (df.sea_r2 == sea)].sort_values("water_year")
            assert list(med.water_year) == [int(y) for y in YEARS], (q, sea)
            y = 1000.0 * med.value.to_numpy(float)                            # mm
            assert np.isfinite(y).all(), (q, sea)
            ts = stats.theilslopes(y, yrs, alpha=SEN_LEVEL)
            own = float(sen_slopes_batch(yrs[None, :], y[None, :], iu)[0])
            assert abs(own - ts.slope) < 1e-12, ("Sen slope differs from scipy", q, sea, own, ts.slope)
            res = y - (ts.intercept + ts.slope * yrs)
            r1 = float(np.corrcoef(res[:-1], res[1:])[0, 1])
            series[(q, sea)] = (gi, si, y, int(med.n.iloc[0]))
            sen[(q, sea)] = dict(slope=float(ts.slope), low=float(ts.low_slope), high=float(ts.high_slope), r1=r1, wilks=wilks_block_len(n, r1))
    r1_max_key = max(sen, key=lambda k_: sen[k_]["r1"])
    L_rule = sen[r1_max_key]["wilks"]
    assert int(round(L_rule)) == SEN_BLOCK_LEN, ("Wilks block length differs from SEN_BLOCK_LEN", L_rule, SEN_BLOCK_LEN, r1_max_key)
    add, rec = [], {}
    for (q, sea), (gi, si, y, n_) in series.items():
        s = sen[(q, sea)]
        base = dict(sea_r2=sea, p1_station=-1, hyriv="", water_year=-1, n=n_)
        pre = q + "_sea_median_sen"
        bs = mbb_sen(yrs, y, SEN_BLOCK_LEN, (SEN_SEED, gi, si, SEN_BLOCK_LEN)) * DECADE
        lo, hi, p = boot_interval(bs)
        tr = s["slope"] * DECADE
        excl = bool(lo > 0.0 or hi < 0.0)
        assert excl == (p < 1.0 - SEN_LEVEL), ("bootstrap p and interval disagree", q, sea, lo, hi, p)
        assert lo <= tr <= hi, ("Sen slope outside its bootstrap interval", q, sea, lo, tr, hi)
        add += [dict(base, panel="b", quantity=pre + "_decade", value=tr, unit="mm per decade"),
                dict(base, panel="b", quantity=pre + "_mbb95_low", value=lo, unit="mm per decade"),
                dict(base, panel="b", quantity=pre + "_mbb95_high", value=hi, unit="mm per decade"),
                dict(base, panel="b_input", quantity=pre + "_mbb_p", value=p, unit="none"),
                dict(base, panel="not_drawn", quantity=pre + "_mbb_sd", value=float(np.std(bs, ddof=1)), unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_iid95_low", value=s["low"] * DECADE, unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_iid95_high", value=s["high"] * DECADE, unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_resid_lag1", value=s["r1"], unit="none"),
                dict(base, panel="not_drawn", quantity=pre + "_wilks_block_len", value=s["wilks"], unit="water years")]
        sens = {}
        for L in SEN_BLOCK_SENS:
            assert L != SEN_BLOCK_LEN
            lo_l, hi_l, _ = boot_interval(mbb_sen(yrs, y, L, (SEN_SEED, gi, si, L)) * DECADE)
            add += [dict(base, panel="not_drawn", quantity=pre + "_mbb95_low_l%02d" % L, value=lo_l, unit="mm per decade"),
                    dict(base, panel="not_drawn", quantity=pre + "_mbb95_high_l%02d" % L, value=hi_l, unit="mm per decade")]
            sens[L] = (round(lo_l, 2), round(hi_l, 2), bool(lo_l > 0.0 or hi_l < 0.0) == excl)
        rec["%s %s" % (q, sea)] = dict(sen=round(tr, 3), mbb95=(round(lo, 3), round(hi, 3)), p=float("%.3g" % p), excludes_0=excl,
                                       iid95=(round(s["low"] * DECADE, 3), round(s["high"] * DECADE, 3)), r1=round(s["r1"], 3),
                                       wilks=round(s["wilks"], 2), other_block_lengths=sens)
    new = pd.DataFrame(add)
    same_fill = all(v_[2] for r_ in rec.values() for v_ in r_["other_block_lengths"].values())
    info = dict(block_len=SEN_BLOCK_LEN, block_len_rule=L_rule, r1_max=sen[r1_max_key]["r1"], r1_max_series="%s %s" % r1_max_key,
                replicates=SEN_B, seed=SEN_SEED, level=SEN_LEVEL, sens_block_lens=SEN_BLOCK_SENS, fill_same_at_all_block_lengths=same_fill, stats=rec)
    log("v6 rows: %s added; block length %d (Wilks rule %.2f at the largest residual lag-1 autocorrelation %.3f, %s), %s replicates, seed %d; "
        "fill state the same at block lengths %s: %s; Sen slopes (mm per decade) %s" % (
            FI.fmt_thousands(len(new)), SEN_BLOCK_LEN, L_rule, sen[r1_max_key]["r1"], info["r1_max_series"], FI.fmt_thousands(SEN_B), SEN_SEED,
            SEN_BLOCK_SENS, same_fill, rec))
    return new, info


def sen_line(yrs, y, iu, dx):
    """Sen slope (median of the pairwise slopes, per year), intercept median(y) - slope x median(yrs) (as scipy.stats.theilslopes),
    residuals and their lag-1 autocorrelation (numpy corrcoef of the residuals and their lag, as the *_sen_resid_lag1 rows)."""
    s = float(np.median((y[iu[1]] - y[iu[0]]) / dx))
    a = float(np.median(y) - s * np.median(yrs))
    e = y - (a + s * yrs)
    return s, a, e, float(np.corrcoef(e[:-1], e[1:])[0, 1])


def phi_bc(r1, n):
    """AR(1) coefficient of the bootstrap: the lag-1 autocorrelation r1 of the residuals corrected for its small-sample bias,
    E(r1) = phi - (1 + 4 phi) / n for a series with an estimated mean (Kendall 1954, Biometrika 41, 403-404), solved for phi:
    (n r1 + 1) / (n - 4), capped at +-ARB_PHI_CLIP."""
    return float(np.clip((n * r1 + 1.0) / (n - 4.0), -ARB_PHI_CLIP, ARB_PHI_CLIP))


def arb_dev(e, phi, B, rng, iu, dx):
    """B replicates of the AR(1) residual bootstrap: the Sen slope (per year) of each replicate residual series e* (the replicate slope
    of the series is the Sen slope plus this value, because every pairwise slope of the Sen line plus e* is the Sen slope plus that
    of e*). e* : e*_1 a centred residual drawn at random, e*_t = phi e*_(t-1) + u*_t, u*_t drawn with replacement from the centred
    innovations of the centred residuals."""
    n = len(e)
    phi = float(np.clip(phi, -ARB_PHI_CLIP, ARB_PHI_CLIP))
    ec = e - e.mean()
    u = ec[1:] - phi * ec[:-1]
    u = u - u.mean()
    out = np.empty(B)
    for c0 in range(0, B, ARB_CHUNK):
        m = min(ARB_CHUNK, B - c0)
        E = np.empty((m, n))
        E[:, 0] = ec[rng.integers(0, n, size=m)]
        U = u[rng.integers(0, n - 1, size=(m, n - 1))]
        for t in range(1, n):
            E[:, t] = phi * E[:, t - 1] + U[:, t - 1]
        out[c0:c0 + m] = np.median((E[:, iu[1]] - E[:, iu[0]]) / dx, axis=1)
    return out


def cbb_dev(e, L, B, rng, iu, dx):
    """B replicates of the residual circular block bootstrap (comparison, not drawn): e* joins ceil(n / L) blocks of L consecutive
    residuals (circular: the series wraps), block starts drawn uniformly with replacement from all n positions, the first n kept; the
    Sen slope (per year) of e* over its pairs whose two residuals come from different water years (a pair of one residual drawn twice
    has a slope of exactly 0 and is left out)."""
    n = len(e)
    k = int(np.ceil(n / L))
    out = np.empty(B)
    for c0 in range(0, B, ARB_CHUNK):
        m = min(ARB_CHUNK, B - c0)
        st = rng.integers(0, n, size=(m, k))
        idx = ((st[:, :, None] + np.arange(L)[None, None, :]).reshape(m, -1)[:, :n]) % n
        E = e[idx]
        sl = (E[:, iu[1]] - E[:, iu[0]]) / dx
        sl = np.where(idx[:, iu[1]] == idx[:, iu[0]], np.nan, sl)
        out[c0:c0 + m] = np.nanmedian(sl, axis=1)
    return out


def ar1_noise(rng, phi, sd, ns, n):
    """ns stationary Gaussian AR(1) series of length n with coefficient phi and standard deviation sd (start drawn from the stationary
    distribution, MC_BURN burn-in steps)."""
    phi = float(np.clip(phi, -ARB_PHI_CLIP, ARB_PHI_CLIP))
    z = rng.normal(0.0, sd * np.sqrt(1.0 - phi * phi), size=(ns, n + MC_BURN))
    o = np.empty_like(z)
    o[:, 0] = rng.normal(0.0, sd, ns)
    for t in range(1, n + MC_BURN):
        o[:, t] = phi * o[:, t - 1] + z[:, t]
    return o[:, MC_BURN:]


def interval_at(d, level):
    """Percentile interval (numpy quantile, linear) of the bootstrap slopes d at the two-sided level."""
    lo, hi = np.quantile(d, [0.5 * (1.0 - level), 0.5 * (1.0 + level)])
    return float(lo), float(hi)


def mc_run(truth, beta, phi, sd, rng, yrs, iu, dx, level=None, method="arb"):
    """MC_NS simulated series truth + AR(1) noise (phi, sd); for each, the procedure as applied to the data (Sen line, phi = lag-1
    autocorrelation of its residuals, MC_B bootstrap replicates; method arb, or cbb with the Wilks block length of that series).
    Returns the covering level |2 F(beta) - 1| of each series (F the share of replicates at or below beta), the Sen slopes, and, when
    level is given, the coverage and widths at that level and at 0.95, and the share of intervals at level that exclude 0."""
    Z = ar1_noise(rng, phi, sd, MC_NS, len(yrs))
    g, bh, hit, hit95, w, w95, ex0 = [], [], 0, 0, [], [], 0
    for k in range(MC_NS):
        y = truth + Z[k]
        s, a, e, r1 = sen_line(yrs, y, iu, dx)
        if method == "arb":
            d = s + arb_dev(e, phi_bc(r1, len(yrs)), MC_B, rng, iu, dx)
        else:
            d = s + cbb_dev(e, max(1, int(round(wilks_block_len(len(yrs), max(r1, 0.0))))), MC_B, rng, iu, dx)
        bh.append(s)
        g.append(abs(2.0 * float(np.mean(d <= beta)) - 1.0))
        lo95, hi95 = interval_at(d, 0.95)
        hit95 += int(lo95 <= beta <= hi95); w95.append(hi95 - lo95)
        if level is not None:
            lo, hi = interval_at(d, level)
            hit += int(lo <= beta <= hi); w.append(hi - lo); ex0 += int(lo > 0.0 or hi < 0.0)
    bh = np.asarray(bh)
    sd_b = float(np.std(bh, ddof=1))
    out = dict(gamma=np.asarray(g), sen=bh, sen_sd=sd_b, coverage95=hit95 / MC_NS, width_ratio95=float(np.mean(w95)) / (2.0 * 1.959964 * sd_b),
               max_abs_sen=float(np.max(np.abs(bh))))
    if level is not None:
        out.update(coverage=hit / MC_NS, width_ratio=float(np.mean(w)) / (2.0 * 1.959964 * sd_b), excludes_0=ex0 / MC_NS)
    return out


def add_v7_rows(df, log):
    """Rows added in figure v7. For each component and sea (the sea median annual series in mm, water years 1980 to 2023): the AR(1)
    residual bootstrap interval of the Sen slope at the calibrated level (drawn for the surge and the tide; for the mean-level
    component behind the marker fill only), the same bootstrap at the plain 2.5 and 97.5 percentiles, its median and standard
    deviation, the residual standard deviation, and the Monte Carlo coverage at the calibrated level and at 0.95 on independent
    simulations; for the mean-level component also the coverage under a curved model (quadratic plus AR(1) noise of the quadratic's
    residuals) and the largest Sen slope of trend-free simulations; for the surge and the tide the residual circular block bootstrap
    interval (Wilks block length of the series) and its coverage (comparison, not drawn). The calibrated level is the 95th percentile of
    the covering levels of the pooled calibration simulations of the eight surge and tide designs. Descriptive statistics of single
    input series; no dependence statistic (gate G2)."""
    t0 = time.time()
    yrs = np.asarray(YEARS, float)
    n = len(yrs)
    iu = np.triu_indices(n, 1)
    dx = yrs[iu[1]] - yrs[iu[0]]
    ser = {}
    for gi, (q, _) in enumerate(B_COMPONENTS):
        for si, sea in enumerate(FI.SEA_ORDER):
            med = df[(df.quantity == B_SERIES[q]) & (df.sea_r2 == sea)].sort_values("water_year")
            assert list(med.water_year) == [int(y) for y in YEARS], (q, sea)
            y = 1000.0 * med.value.to_numpy(float)
            s, a, e, r1 = sen_line(yrs, y, iu, dx)
            pre = q + "_sea_median_sen"
            one = lambda suf: float(df[(df.quantity == pre + suf) & (df.sea_r2 == sea)].value.iloc[0])     # noqa: E731
            assert abs(s * DECADE - one("_decade")) < 1e-6 and abs(r1 - one("_resid_lag1")) < 1e-6, ("Sen line differs from the v6 rows", q, sea)
            assert abs(r1) < ARB_PHI_CLIP, (q, sea, r1)
            ser[(q, sea)] = dict(gi=gi, si=si, y=y, s=s, a=a, e=e, r1=r1, sd=float(np.std(e)), n=int(med.n.iloc[0]))
    rng_of = lambda stage, gi, si: np.random.default_rng([ARB_SEED, ARB_STAGES[stage], gi, si])      # noqa: E731
    # 1. calibration: pooled covering levels of the surge and tide designs (truth = the Sen line, AR(1) noise at r1 and sd)
    cal_g, cal = [], {}
    for (q, sea), v_ in ser.items():
        if q == "level_term":
            continue
        r = mc_run(v_["a"] + v_["s"] * yrs, v_["s"], v_["r1"], v_["sd"], rng_of("calibration", v_["gi"], v_["si"]), yrs, iu, dx)
        cal_g.append(r["gamma"]); cal[(q, sea)] = r
    cal_g = np.concatenate(cal_g)
    level = float(np.quantile(cal_g, ARB_TARGET))
    cal_cov = float(np.mean(cal_g <= level))
    assert 0.95 < level < 0.999, ("calibrated level out of range", level)
    log("v7 calibration: %s simulated series (8 designs x %d, %d replicates each), covering level 95th percentile %.5f (pooled share covered %.4f); "
        "plain 95 %% coverage per design %s; %.0f s" % (FI.fmt_thousands(len(cal_g)), MC_NS, MC_B, level, cal_cov,
                                                        {"%s %s" % k_: round(r_["coverage95"], 3) for k_, r_ in cal.items()}, time.time() - t0))
    # 2. observed intervals, checks on independent simulations, level-term models, block bootstrap comparison
    add, rec = [], {}
    for (q, sea), v_ in ser.items():
        gi, si, y, s, e, r1 = v_["gi"], v_["si"], v_["y"], v_["s"], v_["e"], v_["r1"]
        rng = rng_of("observed", gi, si)
        phi = phi_bc(r1, n)
        d = s + arb_dev(e, phi, ARB_B, rng, iu, dx)
        e_rev = (e - e.mean())[::-1]                      # identity check: Sen(line + e*) = Sen slope + Sen(e*) for any e*
        full = float(np.median(((v_["a"] + s * yrs + e_rev)[iu[1]] - (v_["a"] + s * yrs + e_rev)[iu[0]]) / dx))
        assert abs(full - (s + float(np.median((e_rev[iu[1]] - e_rev[iu[0]]) / dx)))) < 1e-9, ("slope shift identity fails", q, sea)
        lo, hi = (DECADE * t_ for t_ in interval_at(d, level))
        lo95, hi95 = (DECADE * t_ for t_ in interval_at(d, 0.95))
        tr = s * DECADE
        excl = bool(lo > 0.0 or hi < 0.0)
        assert lo <= tr <= hi, ("Sen slope outside its interval", q, sea, lo, tr, hi)
        base = dict(sea_r2=sea, p1_station=-1, hyriv="", water_year=-1, n=v_["n"])
        pre = q + "_sea_median_sen"
        p_iv = "b" if B_WHISKER[q] else "b_input"
        chk_ = mc_run(v_["a"] + s * yrs, s, r1, v_["sd"], rng_of("check", gi, si), yrs, iu, dx, level=level)
        add += [dict(base, panel=p_iv, quantity=pre + "_arb_low", value=lo, unit="mm per decade"),
                dict(base, panel=p_iv, quantity=pre + "_arb_high", value=hi, unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_arb_level", value=level, unit="none"),
                dict(base, panel="not_drawn", quantity=pre + "_arb_phi", value=phi, unit="none"),
                dict(base, panel="not_drawn", quantity=pre + "_arb95_low", value=lo95, unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_arb95_high", value=hi95, unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_arb_median", value=float(np.median(d)) * DECADE, unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_arb_sd", value=float(np.std(d, ddof=1)) * DECADE, unit="mm per decade"),
                dict(base, panel="not_drawn", quantity=pre + "_resid_sd", value=v_["sd"], unit="mm"),
                dict(base, panel="not_drawn", quantity=pre + "_arb_mc_coverage", value=chk_["coverage"], unit="none"),
                dict(base, panel="not_drawn", quantity=pre + "_arb_mc_coverage95", value=chk_["coverage95"], unit="none"),
                dict(base, panel="not_drawn", quantity=pre + "_arb_mc_width_ratio", value=chk_["width_ratio"], unit="none")]
        r_ = dict(sen=round(tr, 3), arb=(round(lo, 3), round(hi, 3)), arb95=(round(lo95, 3), round(hi95, 3)), excludes_0=excl, r1=round(r1, 3), phi=round(phi, 3),
                  resid_sd_mm=round(v_["sd"], 3), boot_median=round(float(np.median(d)) * DECADE, 3), mc_coverage=round(chk_["coverage"], 3),
                  mc_coverage95=round(chk_["coverage95"], 3), mc_width_ratio=round(chk_["width_ratio"], 3), whisker_drawn=B_WHISKER[q])
        if q == "level_term":
            # curved model: quadratic fitted to the series (true value its Sen slope) plus AR(1) noise of the quadratic's residuals
            xc = yrs - yrs.mean()
            quad = np.polyval(np.polyfit(xc, y, 2), xc)
            rq = y - quad
            phq = float(np.corrcoef(rq[:-1], rq[1:])[0, 1])
            bq = float(np.median((quad[iu[1]] - quad[iu[0]]) / dx))
            cq = mc_run(quad, bq, max(phq, 0.0), float(np.std(rq)), rng_of("curved", gi, si), yrs, iu, dx, level=level)
            tf = mc_run(np.zeros(n), 0.0, r1, v_["sd"], rng_of("trend_free", gi, si), yrs, iu, dx, level=level)
            add += [dict(base, panel="not_drawn", quantity=pre + "_arb_mc_coverage_curved", value=cq["coverage"], unit="none"),
                    dict(base, panel="not_drawn", quantity=pre + "_arb_mc_width_ratio_curved", value=cq["width_ratio"], unit="none"),
                    dict(base, panel="not_drawn", quantity=pre + "_curved_sen_decade", value=bq * DECADE, unit="mm per decade"),
                    dict(base, panel="not_drawn", quantity=pre + "_curved_resid_lag1", value=phq, unit="none"),
                    dict(base, panel="not_drawn", quantity=pre + "_curved_resid_sd", value=float(np.std(rq)), unit="mm"),
                    dict(base, panel="not_drawn", quantity=pre + "_trend_free_max_abs_sen", value=tf["max_abs_sen"] * DECADE, unit="mm per decade"),
                    dict(base, panel="not_drawn", quantity=pre + "_trend_free_excludes_0", value=tf["excludes_0"], unit="none")]
            r_.update(curved=dict(coverage=round(cq["coverage"], 3), width_ratio=round(cq["width_ratio"], 3), sen=round(bq * DECADE, 3), phi=round(phq, 3),
                                  sd=round(float(np.std(rq)), 3)),
                      trend_free=dict(max_abs_sen=round(tf["max_abs_sen"] * DECADE, 3), excludes_0=round(tf["excludes_0"], 3)))
        else:
            L = max(1, int(round(wilks_block_len(n, max(r1, 0.0)))))
            dc = s + cbb_dev(e, L, ARB_B, rng_of("cbb_observed", gi, si), iu, dx)
            clo, chi = (DECADE * t_ for t_ in interval_at(dc, 0.95))
            cc = mc_run(v_["a"] + s * yrs, s, r1, v_["sd"], rng_of("cbb_check", gi, si), yrs, iu, dx, method="cbb")
            add += [dict(base, panel="not_drawn", quantity=pre + "_cbb95_low", value=clo, unit="mm per decade"),
                    dict(base, panel="not_drawn", quantity=pre + "_cbb95_high", value=chi, unit="mm per decade"),
                    dict(base, panel="not_drawn", quantity=pre + "_cbb_block_len", value=float(L), unit="water years"),
                    dict(base, panel="not_drawn", quantity=pre + "_cbb_mc_coverage95", value=cc["coverage95"], unit="none"),
                    dict(base, panel="not_drawn", quantity=pre + "_cbb_mc_width_ratio95", value=cc["width_ratio95"], unit="none")]
            r_.update(cbb=dict(block_len=L, interval95=(round(clo, 3), round(chi, 3)), mc_coverage95=round(cc["coverage95"], 3),
                               mc_width_ratio95=round(cc["width_ratio95"], 3)))
        rec["%s %s" % (q, sea)] = r_
        log("v7 %s %s: %s (%.0f s)" % (q, sea, r_, time.time() - t0))
    new = pd.DataFrame(add)
    st = [r_ for k_, r_ in rec.items() if not k_.startswith("level_term")]
    info = dict(level=level, calibration_series=int(len(cal_g)), calibration_share_covered=cal_cov, target=ARB_TARGET, replicates=ARB_B, seed=ARB_SEED,
                stages=ARB_STAGES, mc_series_per_design=MC_NS, mc_replicates=MC_B, mc_burn=MC_BURN, phi_clip=ARB_PHI_CLIP,
                calibration_coverage95={"%s %s" % k_: round(r_["coverage95"], 4) for k_, r_ in cal.items()},
                check_coverage_surge_tide=(min(r_["mc_coverage"] for r_ in st), max(r_["mc_coverage"] for r_ in st)),
                check_coverage_surge_tide_pooled=float(np.mean([r_["mc_coverage"] for r_ in st])),
                check_coverage95_surge_tide=(min(r_["mc_coverage95"] for r_ in st), max(r_["mc_coverage95"] for r_ in st)),
                cbb_coverage95=(min(r_["cbb"]["mc_coverage95"] for r_ in st), max(r_["cbb"]["mc_coverage95"] for r_ in st)),
                stats=rec, runtime_s=round(time.time() - t0, 1))
    log("v7 rows: %s added; calibrated level %.5f; check coverage surge and tide %s (pooled %.4f), at 0.95 %s; block bootstrap at 0.95 %s; %.0f s" % (
        FI.fmt_thousands(len(new)), level, info["check_coverage_surge_tide"], info["check_coverage_surge_tide_pooled"], info["check_coverage95_surge_tide"],
        info["cbb_coverage95"], time.time() - t0))
    return new, info


def add_v8_rows(df, with_sea_median, log):
    """Rows added in figure v8 (drawn in (b)), descriptive statistics of single input series only (no test, no p value, no
    interval; gate G2): for each component and sea, the Theil-Sen slope (median of the 946 pairwise slopes, per year x 10, mm per
    decade) of the annual series (mm, water years 1980 to 2023) of every station of that sea (panel b_input: behind the whisker),
    the 10th and 90th percentiles (numpy quantile, linear interpolation), minimum, maximum and median of these station slopes (the
    percentiles drawn as the whisker when the sea has at least STATION_MIN_N stations, otherwise the minimum and maximum), and, when
    with_sea_median (the default run, without the figure v6 rows), the Theil-Sen slope of the sea median annual series (the marker;
    the *_sea_median_sen_decade quantity of figure v6 and v7). Station sets: those of the sea median rows (their n, asserted)."""
    from scipy import stats
    yrs = np.asarray(YEARS, float)
    n = len(yrs)
    iu = np.triu_indices(n, 1)
    dx = yrs[iu[1]] - yrs[iu[0]]
    add, rec = [], {}
    n_checked = 0
    for gi, (q, _) in enumerate(B_COMPONENTS):
        for si, sea in enumerate(FI.SEA_ORDER):
            med = df[(df.quantity == B_SERIES[q]) & (df.sea_r2 == sea)].sort_values("water_year")
            assert list(med.water_year) == [int(y) for y in YEARS], (q, sea)
            y_med = 1000.0 * med.value.to_numpy(float)
            assert np.isfinite(y_med).all(), (q, sea)
            s_med = float(np.median((y_med[iu[1]] - y_med[iu[0]]) / dx))
            assert abs(s_med - float(stats.theilslopes(y_med, yrs).slope)) < 1e-12, ("sea median Sen slope differs from scipy", q, sea)
            n_med = int(med.n.iloc[0])
            st_rows = df[(df.quantity == B_STATION_SERIES[q]) & (df.sea_r2 == sea)]
            sls = []
            for st, g in st_rows.groupby("p1_station", sort=True):
                g = g.sort_values("water_year")
                assert list(g.water_year) == [int(y) for y in YEARS], (q, sea, st)
                y = 1000.0 * g.value.to_numpy(float)
                assert np.isfinite(y).all(), (q, sea, st)
                s = float(np.median((y[iu[1]] - y[iu[0]]) / dx))
                if n_checked < 12:                                    # scipy cross-check on the first station of every sea and component
                    assert abs(s - float(stats.theilslopes(y, yrs).slope)) < 1e-12, ("station Sen slope differs from scipy", q, sea, st)
                    n_checked += 1
                sls.append(s * DECADE)
                add.append(dict(panel="b_input", quantity=q + "_station_sen_decade", sea_r2=sea, p1_station=int(st), hyriv=g.hyriv.iloc[0],
                                water_year=-1, value=s * DECADE, unit="mm per decade", n=n))
            sls = np.asarray(sls)
            n_st = len(sls)
            assert n_st == n_med, ("station count differs from the n of the sea median series", q, sea, n_st, n_med)
            p_lo, p_hi = (float(v) for v in np.quantile(sls, [STATION_PCT[0] / 100.0, STATION_PCT[1] / 100.0]))
            use_pct = n_st >= STATION_MIN_N
            base = dict(sea_r2=sea, p1_station=-1, hyriv="", water_year=-1, n=n_st, unit="mm per decade")
            add += [dict(base, panel="b" if use_pct else "not_drawn", quantity=q + "_station_sen_p10", value=p_lo),
                    dict(base, panel="b" if use_pct else "not_drawn", quantity=q + "_station_sen_p90", value=p_hi),
                    dict(base, panel="not_drawn" if use_pct else "b", quantity=q + "_station_sen_min", value=float(sls.min())),
                    dict(base, panel="not_drawn" if use_pct else "b", quantity=q + "_station_sen_max", value=float(sls.max())),
                    dict(base, panel="not_drawn", quantity=q + "_station_sen_median", value=float(np.median(sls)))]
            if with_sea_median:
                add.append(dict(base, panel="b", quantity=q + "_sea_median_sen_decade", value=s_med * DECADE, n=n_med))
            tr = s_med * DECADE
            lo, hi = (p_lo, p_hi) if use_pct else (float(sls.min()), float(sls.max()))
            rec["%s %s" % (q, sea)] = dict(sea_median_sen=round(tr, 3), whisker=(round(lo, 3), round(hi, 3)), whisker_kind="p10 to p90" if use_pct else "range",
                                           station_range=(round(float(sls.min()), 3), round(float(sls.max()), 3)), station_median=round(float(np.median(sls)), 3),
                                           n_stations=n_st, marker_in_whisker=bool(lo <= tr <= hi), marker_in_range=bool(sls.min() <= tr <= sls.max()))
    new = pd.DataFrame(add)
    info = dict(stats=rec, n_station_rows=int((new.quantity.str.endswith("_station_sen_decade")).sum()), pct=STATION_PCT, min_n=STATION_MIN_N,
                any_range=any(v["whisker_kind"] == "range" for v in rec.values()))
    log("v8 rows: %s added (station Theil-Sen slopes %s; sea median Sen slope rows %s); whiskers %s" % (
        FI.fmt_thousands(len(new)), FI.fmt_thousands(info["n_station_rows"]), "added" if with_sea_median else "from the figure v6 rows", rec))
    return new, info


def compare_sen_rows(df, ref_path, log):
    """The *_sea_median_sen_decade rows of this table (the v8 rows of the default run) against those of a reference values table
    (figure v7), matched by quantity and sea: n and value to the 6 written decimals (asserted)."""
    ref = pd.read_csv(ref_path, dtype={"hyriv": str, "sea_r2": str, "panel": str, "quantity": str, "unit": str})
    out = {}
    for q in BOOT_KEEP:
        for sea in FI.SEA_ORDER:
            a = ref[(ref.quantity == q) & (ref.sea_r2 == sea)]
            b = df[(df.quantity == q) & (df.sea_r2 == sea)]
            assert len(a) == 1 and len(b) == 1, (q, sea, len(a), len(b))
            va, vb = float(a.value.iloc[0]), round(float(b.value.iloc[0]), 6)
            assert abs(va - vb) <= 5e-7 and int(a.n.iloc[0]) == int(b.n.iloc[0]) and a.panel.iloc[0] == b.panel.iloc[0] == "b", (q, sea, va, vb)
            out["%s %s" % (q.replace("_sea_median_sen_decade", ""), sea)] = va
    log("sea median Sen slope rows compared with %s: 12 rows, values, n and panel identical %s" % (ref_path, out))
    return dict(table=ref_path, rows=12, identical_values=True, values=out)


def build_table(log, bootstrap=False):
    """v4 rows (build_values of script 85), then the figure v3 and v4 rows, with bootstrap the figure v6 and v7 rows, then the
    figure v8 rows; the panel column set by PANEL_ROLES (figure v8 role; quantities of figure v6 and v7 that the default run does
    not compute are skipped)."""
    df, facts = F85.build_values(log)
    new3 = add_v3_rows(df, log)
    n_v4 = len(df)
    both = pd.concat([df, new3], ignore_index=True)
    new4, tstat = add_v4_rows(both, log)
    upto5 = pd.concat([both, new4], ignore_index=True)
    sinfo = ainfo = None
    upto7 = upto5
    n_v6 = n_v7 = None
    if bootstrap:
        new6, sinfo = add_v6_rows(upto5, log)
        upto6 = pd.concat([upto5, new6], ignore_index=True)
        new7, ainfo = add_v7_rows(upto6, log)
        upto7 = pd.concat([upto6, new7], ignore_index=True)
        n_v6, n_v7 = len(upto6), len(upto7)
    new8, vinfo = add_v8_rows(upto7, not bootstrap, log)
    out = pd.concat([upto7, new8], ignore_index=True)
    skipped = []
    for q, roles in PANEL_ROLES.items():
        sel = out.quantity == q
        if not sel.any():
            assert not bootstrap and roles[2] is None and q.startswith(BOOT_ONLY_PREFIX), q
            skipped.append(q)
            continue
        out.loc[sel, "panel"] = roles[-1]
    if not bootstrap:
        left = [q for q in out.quantity.unique() if q.startswith(BOOT_ONLY_PREFIX) and q not in BOOT_KEEP]
        assert not left, ("bootstrap rows in the default run", left)
    log("panel roles set (figure v8); %d quantities of figure v6 and v7 not computed in this run%s" % (len(skipped), "" if bootstrap else " (no --bootstrap)"))
    out["n"] = out["n"].astype("Int64")
    return out[COLS], facts, n_v4, len(both), len(upto5), n_v6, n_v7, tstat, sinfo, ainfo, vinfo


def compare_rows(df, n_rows, ref_path, role_index, label, log, prefix=False):
    """Row by row comparison of the first n_rows rows with the reference values table ref_path: same order, keys, units and values
    to the 6 written decimals; the panel column equal to the reference except for the quantities of PANEL_ROLES, where the reference
    holds the role of column role_index (0 batch 1 v4, 1 figure v3, 2 figure v4 and v5, 3 figure v6, 4 figure v7) and this table
    the figure v8 role (the last column, asserted). With prefix (v8) the reference may hold more rows and only its first n_rows are
    compared. Raises on any difference."""
    ref = pd.read_csv(ref_path, dtype={"hyriv": str, "sea_r2": str, "panel": str, "quantity": str, "unit": str})
    n_ref = len(ref)
    if prefix:
        assert n_ref >= n_rows, "%s holds %d rows, fewer than %d" % (label, n_ref, n_rows)
        ref = ref.iloc[:n_rows].reset_index(drop=True)
    new = pd.read_csv(io.StringIO(df.iloc[:n_rows][COLS].to_csv(index=False, float_format="%.6f")),
                      dtype={"hyriv": str, "sea_r2": str, "panel": str, "quantity": str, "unit": str})
    assert len(ref) == len(new) == n_rows, "row count %d differs from %s (%d)" % (len(new), label, len(ref))
    for c in ("quantity", "sea_r2", "hyriv", "unit"):
        a, b = ref[c].fillna(""), new[c].fillna("")
        assert (a == b).all(), "column %s differs from %s in %d rows" % (c, label, int((a != b).sum()))
    present = set(new.quantity)
    pmap = {q: (roles[role_index], roles[-1]) for q, roles in PANEL_ROLES.items()
            if roles[role_index] is not None and roles[role_index] != roles[-1] and q in present}
    remapped = new.quantity.isin(list(pmap))
    assert (ref.panel[~remapped] == new.panel[~remapped]).all(), "panel differs from %s outside the remapped quantities" % label
    for q, (p_old, p_new) in pmap.items():
        s = new.quantity == q
        assert s.any() and (ref.panel[s] == p_old).all() and (new.panel[s] == p_new).all(), (label, q, p_old, p_new)
    for c in ("p1_station", "water_year", "n", "lon", "lat", "value"):
        a, b = ref[c].to_numpy(float), new[c].to_numpy(float)
        same_nan = np.array_equal(np.isnan(a), np.isnan(b))
        d = np.nanmax(np.abs(a - b)) if np.isfinite(a).any() else 0.0
        assert same_nan and d <= 5e-7, "column %s differs from %s (max abs difference %g, NaN pattern equal %s)" % (c, label, d, same_nan)
    out = dict(table=ref_path, rows=int(len(ref)), rows_in_table=int(n_ref), prefix=bool(prefix), identical_values=True, panel_remapped_rows=int(remapped.sum()),
               panel_map={q: "%s to %s" % pm for q, pm in pmap.items()},
               max_abs_value_difference=float(np.nanmax(np.abs(ref.value.to_numpy(float) - new.value.to_numpy(float)))))
    log("values compared with %s: %s rows%s, keys and values identical (largest difference %.1e), panel remapped in %s rows %s" % (
        label, FI.fmt_thousands(out["rows"]), " (the first rows of %s)" % FI.fmt_thousands(n_ref) if prefix else "", out["max_abs_value_difference"],
        FI.fmt_thousands(out["panel_remapped_rows"]), out["panel_map"]))
    return out


def definitions(bootstrap=False):
    """Definitions of the values table (meta). Without bootstrap the definitions of the figure v6 and v7 bootstrap rows (not in the
    table then) are left out."""
    d = _definitions_all()
    d.update(_definitions_v8())
    if not bootstrap:
        boot_keys = [k for k in d if (k.startswith("*_sea_median_sen_") and not k.startswith("*_sea_median_sen_decade")) or k in ("seed rule of figure v7", "unit water years")]
        for k in boot_keys:
            del d[k]
        d["bootstrap rows of figure v6 and v7"] = ("not computed in this run (the bootstrap flag of %s, off by default): the moving-block and AR(1) bootstrap "
                                                   "intervals, their Monte Carlo checks and the Sen (1968) interval under independence are in the values "
                                                   "tables of figure v6 and v7 (tables/IJC/figvalues/p2_fig02_water_level_components_ijc_values_v6.csv and _v7.csv)" % SCRIPT)
    return d


def _definitions_v8():
    lo, hi = STATION_PCT
    return {
        "*_sea_median_sen_decade": "figure v6 to v8, drawn in (b) as the marker: Theil-Sen slope (median of the 946 pairwise slopes; scipy.stats.theilslopes, asserted equal to the script's own median to 1e-12) of the sea median annual series in mm over water years 1980 to 2023 (44 values), x 10, in mm per decade; n is the number of stations behind the sea median; in figure v8 no interval, test or p value goes with it",
        "*_station_sen_decade": "figure v8 (panel b_input, behind the whisker of (b)): Theil-Sen slope (median of the 946 pairwise slopes) of the annual series in mm of one station (p1_station; hyriv the set B mouths that share it) over water years 1980 to 2023, x 10, in mm per decade; station series: level_term (mean-level component), surge_annual_mean (mean daily max surge), tide_annual_max (annual max tide); n is the number of annual values (44)",
        "*_station_sen_p10, *_station_sen_p90": "figure v8, drawn in (b) as the whisker (panel b) when the sea has at least %d stations: the %s and %s percentiles (numpy quantile, linear interpolation) of the *_station_sen_decade rows of the stations of that sea and component, in mm per decade; n is the number of stations; a description of the spread of the station slopes, not an interval of the sea median slope" % (STATION_MIN_N, ordinal(lo), ordinal(hi)),
        "*_station_sen_min, *_station_sen_max": "figure v8: the smallest and largest station slope of that sea and component (mm per decade); drawn as the whisker (panel b) only when the sea has fewer than %d stations (none in this run), otherwise not drawn" % STATION_MIN_N,
        "*_station_sen_median": "figure v8, not drawn: median of the station slopes of that sea and component (mm per decade); differs from *_sea_median_sen_decade, the slope of the series of the station medians of each water year",
        "panel": "a, b, c: drawn in that panel; b_input: annual series behind the markers of b and the station Theil-Sen slopes behind the whiskers of b (not drawn as such); not_drawn: recorded, not drawn",
    }


def _definitions_all():
    return {
        "water_year": "1 September y to 31 August y + 1, labelled by the start year y; water years 1980 to 2023 (44; 1 September 1980 to 31 August 2024), equal to level_years of series v2; W1 of spec 2.5 is water years 1981 to 2023 (43; 15,706 days)",
        "level_term": "L_p1_plain_m of series v2 (the level term L_y of spec 3.2): median over the screened days of the water year of twl_dmax minus surge_dmax minus (tide_dmax_utide_plain minus coef_mean) at the P1 station (m); zero is the zero of the GTSM water levels (no datum shift applied); drawn in (a) in mm (value x 1,000) with the label Mean-level component (figure v3: Mean-level term)",
        "surge_annual_mean": "mean over the screened days of the water year of S_p1 (surge_dmax, the daily maximum surge at the P1 station, whole-date spike exclusion) (m): the annual mean of the daily maximum surge, sub-panel title Mean daily max surge",
        "tide_annual_max": "maximum over the days of the water year of tide_dmax_utide_plain minus coef_mean at the P1 station (m); the tide prediction has no screened days; sub-panel title Annual max tide",
        "surge_station_slope, tide_station_slope, level_term_slope": "ordinary least squares slope of the 44 annual values (water years 1980 to 2023) of the station against the water year, in mm per year (numpy polyfit degree 1); the tilt of the thin lines of (b) in figure v3, not drawn in figure v4",
        "surge_trend_fit, tide_trend_fit, level_term_trend_fit": "value of that OLS line at water year 1980 and at water year 2023 (m); the drawn lines of figure v1 and v2 and of batch 1 v4; not drawn in figure v4",
        "surge_annual_mean_sea_median, tide_annual_max_sea_median, level_term_sea_median": "median over the distinct P1 stations of the set B mouths of that sea per water year (n recorded); the series behind the trends of (b)",
        "surge_sea_median_slope, tide_sea_median_slope, level_term_sea_median_slope, *_trend_fit_sea_median": "OLS slope (mm per year) and fitted values at water years 1980 and 2023 (m) of the sea median annual series: the bold lines of (b) in figure v3; in figure v4 and v5 the slope is drawn x 10 as *_sea_median_trend_decade (panel b_input then), the fitted values are not drawn; not drawn in figure v6 (panel not_drawn)",
        "level_term_trend_change, surge_trend_change, tide_trend_change": "change of the station OLS line since water year 1980 in mm: 0 at 1980, (fitted 2023 minus fitted 1980) x 1,000 = slope x 43 at 2023; the end points of the thin lines of (b) in figure v3, not drawn in figure v4 to v6",
        "*_trend_change_sea_median": "the same for the OLS line of the sea median annual series: the end points of the bold lines of (b) in figure v3, not drawn in figure v4 to v6",
        "*_sea_median_trend_decade": "figure v4 and v5, drawn in (b) as the marker; not drawn in figure v6 (panel not_drawn): OLS slope of the sea median annual series over water years 1980 to 2023 (44 values; scipy.stats.linregress on the series in mm) x 10, in mm per decade; equal to the *_sea_median_slope row x 10 (asserted to 1e-9 mm per year)",
        "*_sea_median_trend_ci95_low, *_sea_median_trend_ci95_high": "figure v4 and v5, drawn in (b) as the whisker; not drawn in figure v6: OLS slope plus and minus t(0.975, 42) x standard error, in mm per decade; the interval assumes independent residuals, which the lag-1 autocorrelation of the residuals (0.95 to 0.98 for the mean-level component) does not support",
        "*_sea_median_trend_p": "figure v4 and v5, drawn in (b) as the marker fill; not drawn in figure v6: two-sided p value of the OLS slope (Student t, 42 degrees of freedom, independent residuals assumed); p values below 0.0000005 are written 0.000000 (6 decimals; the log of the script gives them in full)",
        "*_sea_median_trend_se": "standard error of the OLS slope in mm per decade (panel b_input in figure v4 and v5, not_drawn in figure v6)",
        "*_sea_median_sen_decade": "figure v6 and v7, drawn in (b) as the marker: Theil-Sen slope (median of the 946 pairwise slopes; scipy.stats.theilslopes, asserted equal to the script's own median to 1e-12) of the sea median annual series in mm over water years 1980 to 2023 (44 values), x 10, in mm per decade",
        "*_sea_median_sen_mbb95_low, *_sea_median_sen_mbb95_high": "figure v6, drawn in (b) as the whisker; not drawn in figure v7 (not calibrated as a 95 %% interval at n = 44: too wide for the near-independent surge and tide series, bootstrap distribution off the Sen slope, first and last water years under-sampled): 2.5 and 97.5 percentiles (numpy quantile, linear) of %s moving-block bootstrap replicates of the Sen slope, in mm per decade; a replicate joins %d blocks of %d consecutive (water year, value) pairs, block starts drawn uniformly with replacement from the %d possible starts, keeps the first %d pairs and takes the Sen slope over its pairs with distinct water years; generator numpy default_rng([%d, component index, sea index, block length]), component index 0 mean-level component, 1 surge, 2 tide, sea index 0 Black Sea, 1 Sea of Marmara, 2 Aegean Sea, 3 Mediterranean Sea; the block length %d is the rule of Wilks (1997, J. Climate 10, 65-82) at the largest lag-1 autocorrelation of the residuals from the Sen line over the 12 series, rounded, and is used for all 12 series" % (
            FI.fmt_thousands(SEN_B), int(np.ceil(len(YEARS) / SEN_BLOCK_LEN)), SEN_BLOCK_LEN, len(YEARS) - SEN_BLOCK_LEN + 1, len(YEARS), SEN_SEED, SEN_BLOCK_LEN),
        "*_sea_median_sen_mbb_p": "figure v6 (panel b_input then), not drawn in figure v7: 2 x the smaller share of the %s moving-block replicates at or below 0 and at or above 0 (at most 1; resolution 0.0002), below 0.05 exactly where the v6 interval excludes 0; this is the inversion of the percentile interval, not a test p value (the replicates are not generated under a null and their distribution is off the Sen slope); 0.000000 means that no replicate reached 0, a bound (below 0.0001, 1 / 10,000), not a p of 0; figure v7 computes no p value" % FI.fmt_thousands(SEN_B),
        "*_sea_median_sen_arb_low, *_sea_median_sen_arb_high": "figure v7: the interval of the Sen slope in mm per decade, drawn in (b) as the whisker for the surge and the tide (panel b) and behind the marker fill only for the mean-level component (panel b_input; whisker not drawn): percentiles (1 - level) / 2 and (1 + level) / 2 (numpy quantile, linear) of %s replicates of the AR(1) residual bootstrap at the calibrated level (the *_arb_level row, the same for all 12 series); a replicate keeps the Sen line and the water years, rebuilds the residuals as e*_1 = a centred residual drawn at random, e*_t = phi e*_(t-1) + u*_t with u*_t drawn with replacement from the centred innovations u_t = e_t - phi e_(t-1) of the centred residuals, phi = the *_arb_phi row, and takes the Sen slope of the Sen line plus e*; generator numpy default_rng([%d, 0, component index, sea index]); the marker is filled where this interval excludes 0" % (FI.fmt_thousands(ARB_B), ARB_SEED),
        "*_sea_median_sen_arb_level": "figure v7: the calibrated two-sided percentile level of the interval, the same for all 12 series: the 95th percentile of the covering levels |2 F(b) - 1| (F the share of the %s bootstrap replicates at or below the true slope b) of the %s calibration simulations, %s for each of the eight surge and tide series (truth: the Sen line of the series plus stationary Gaussian AR(1) noise with the lag-1 autocorrelation and standard deviation of its residuals, the procedure repeated on each simulated series with its own phi; stage 1 of the seed rule), so that the interval covers the true slope in 95 %% of the pooled simulations (calibration of the confidence coefficient, Loh 1987)" % (FI.fmt_thousands(MC_B), FI.fmt_thousands(8 * MC_NS), FI.fmt_thousands(MC_NS)),
        "*_sea_median_sen_arb_phi": "figure v7, not drawn: AR(1) coefficient of the bootstrap, (44 r1 + 1) / 40 with r1 the *_sen_resid_lag1 row (bias correction of the lag-1 autocorrelation of a series with an estimated mean, Kendall 1954, Biometrika 41, 403-404), capped at %.2f (the four mean-level series reach the cap)" % ARB_PHI_CLIP,
        "*_sea_median_sen_arb95_low, *_sea_median_sen_arb95_high": "figure v7, not drawn: the same bootstrap replicates at the plain 2.5 and 97.5 percentiles (uncalibrated), in mm per decade",
        "*_sea_median_sen_arb_median, *_sea_median_sen_arb_sd": "figure v7, not drawn: median and standard deviation (ddof 1) of the bootstrap replicates of the Sen slope in mm per decade",
        "*_sea_median_sen_resid_sd": "figure v7, not drawn: standard deviation (ddof 0) of the residuals from the Sen line in mm, the noise level of the Monte Carlo designs",
        "*_sea_median_sen_arb_mc_coverage, *_sea_median_sen_arb_mc_coverage95, *_sea_median_sen_arb_mc_width_ratio": "figure v7, not drawn: check on %s independent simulations of the series (the design of the calibration, stage 2 of the seed rule; for the mean-level component this is the persistent linear model): share of the intervals at the calibrated level (coverage) and at the plain 0.95 level (coverage95) that contain the true slope, and the mean width of the calibrated interval divided by 2 x 1.96 x the standard deviation of the simulated Sen slopes (1 for an ideal normal 95 %% interval)" % FI.fmt_thousands(MC_NS),
        "*_sea_median_sen_arb_mc_coverage_curved, *_sea_median_sen_arb_mc_width_ratio_curved, *_sea_median_sen_curved_*": "figure v7, mean-level component only, not drawn: the same check under a curved model: truth the quadratic fitted (numpy polyfit, degree 2, centred water years) to the series, true value its Sen slope (curved_sen_decade), noise stationary Gaussian AR(1) with the lag-1 autocorrelation (curved_resid_lag1) and standard deviation (curved_resid_sd, mm) of the residuals from the quadratic; stage 3 of the seed rule",
        "*_sea_median_sen_trend_free_max_abs_sen, *_sea_median_sen_trend_free_excludes_0": "figure v7, mean-level component only, not drawn: %s trend-free simulations (AR(1) noise at the lag-1 autocorrelation and standard deviation of the residuals from the Sen line, stage 4 of the seed rule): the largest absolute Sen slope in mm per decade and the share of calibrated intervals that exclude 0" % FI.fmt_thousands(MC_NS),
        "*_sea_median_sen_cbb95_low, *_sea_median_sen_cbb95_high, *_sea_median_sen_cbb_block_len, *_sea_median_sen_cbb_mc_coverage95, *_sea_median_sen_cbb_mc_width_ratio95": "figure v7, surge and tide only, not drawn (comparison, the method suggested in review round 3): residual circular block bootstrap of the Sen slope, block length the Wilks (1997) rule of the series rounded (at least 1 water year), %s replicates (stage 5 of the seed rule), residuals joined in blocks with circular wrap, pairs of one residual drawn twice left out, plain 2.5 and 97.5 percentiles in mm per decade; its coverage and width ratio on %s simulations as for the AR(1) bootstrap (stage 6)" % (FI.fmt_thousands(ARB_B), FI.fmt_thousands(MC_NS)),
        "*_sea_median_sen_mbb_sd": "standard deviation (ddof 1) of the bootstrap replicates of the Sen slope in mm per decade; not drawn",
        "*_sea_median_sen_iid95_low, *_sea_median_sen_iid95_high": "95 % interval of the Sen slope of Sen (1968) under independence (scipy.stats.theilslopes, alpha 0.95; ranks of the pairwise slopes from the normal approximation of the Kendall statistic), in mm per decade; not drawn, for comparison with the bootstrap interval",
        "*_sea_median_sen_resid_lag1": "lag-1 autocorrelation of the residuals from the Sen line (intercept median(y) minus slope x median(water year), scipy.stats.theilslopes); not drawn; its largest value over the 12 series sets the block length",
        "*_sea_median_sen_wilks_block_len": "block length of the Wilks (1997) rule for this series alone (water years, not rounded): the fixed point of L = (n - L + 1)^((2/3)(1 - n'/n)) with n = 44 and n' = n (1 - r1) / (1 + r1), r1 the *_sen_resid_lag1 row; not drawn",
        "*_sea_median_sen_mbb95_low_lNN, *_sea_median_sen_mbb95_high_lNN": "the bootstrap interval of the Sen slope as *_sen_mbb95_low and _high with block length NN water years (%s; 01 is the pairs bootstrap without blocks), %s replicates each, same seed rule; not drawn (sensitivity to the block length)" % (", ".join("%d" % L for L in SEN_BLOCK_SENS), FI.fmt_thousands(SEN_B)),
        "*_sea_median_kendall_tau, *_sea_median_kendall_p": "Kendall tau (tau-b, scipy.stats.kendalltau) of the sea median annual series against the water year and its two-sided p value (Mann-Kendall trend test without a correction for serial correlation); recorded, not drawn; values below 0.0000005 are written 0.000000",
        "*_sea_median_resid_lag1, *_sea_median_resid_sd": "lag-1 autocorrelation of the OLS residuals and their standard deviation in mm (ddof 2); recorded, not drawn; for the mean-level component the residuals of the straight line carry the curvature of the accelerating rise (spec 3.2)",
        "surge_station_slope_median, tide_station_slope_median, level_term_slope_median": "median over the stations of the sea of the station slopes over water years 1980 to 2023 (mm per year); recorded, not drawn",
        "*_sea_median_slope_w1, *_station_slope_median_w1": "the same slopes over W1 (water years 1981 to 2023, 43 annual values): OLS slope of the sea median series and median of the station slopes (mm per year); recorded for the author, not drawn",
        "tide_p99": "tide_p99_m of tables/p2_tide_p99_v1.csv (script 72; 99th percentile over 1 January 1980 to 31 December 2024, 16,437 days, of tide_dmax_utide_plain minus coef_mean) at the mouth's P1 station; empty where the station is outside the tide cache (İzmit 20597551, station 27606); held in m here and drawn in (c) in cm (value x 100, the unit of Table 2, table02_mouths_by_sea_v4) in six classes of 5 cm from 0 to 30 cm (a value v is in the class with lower edge e when e <= v < e + 5 cm, so a mouth at 15 cm (0.15 m) or more is in a class above the H4a threshold); figure v4 and v5 drew the same classes in m",
        "panel": "a, b, c: drawn in that panel; b_input: annual series behind the markers of b and the mean-level intervals behind the marker fill of b (not drawn as such); not_drawn: recorded, not drawn",
        "unit none": "dimensionless (p values, Kendall tau, autocorrelation, bootstrap levels, Monte Carlo coverage and width ratios)",
        "unit water years": "block length of the Wilks (1997) rule",
        "seed rule of figure v7": "numpy default_rng([%d, stage, component index, sea index]); stage %s; component index 0 mean-level component, 1 surge, 2 tide; sea index 0 Black Sea, 1 Sea of Marmara, 2 Aegean Sea, 3 Mediterranean Sea" % (
            ARB_SEED, ", ".join("%d %s" % (v, k.replace("_", " ")) for k, v in ARB_STAGES.items())),
        "water_year = -1": "row without a water year (slopes, tide p99)",
        "hyriv": "HydroRIVERS id of the mouth (panel c) or the ids of the set B mouths that share the P1 station, comma separated"}


# ------------------------------------------------------------------------------------------------ layout helpers
def letter(fig, ax, txt):
    """Panel letter of p2_figstyle_ijc with its box LETTER_INSET_CM inside the left and top spines at any axes size, opaque fill."""
    fig.canvas.draw()
    pos = ax.get_position()
    w_cm, h_cm = pos.width * fig.get_figwidth() * 2.54, pos.height * fig.get_figheight() * 2.54
    pad_cm = 0.25 * FI.FS_TITLE / 72.0 * 2.54                     # bbox pad of p2_map_helpers.panel_letter (0.25 of the font size)
    t = FI.panel_letter(ax, txt, x=(LETTER_INSET_CM + pad_cm) / w_cm, y=1.0 - (LETTER_INSET_CM + pad_cm) / h_cm)
    t.get_bbox_patch().set_alpha(1.0)
    return t


def letter_margins(fig, axes, log):
    """Gap in mm between each letter box and the left and top spines of its axes (asserted at least 0.5 mm, inside the axes)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    out = {}
    for ax in axes:
        axb = ax.get_window_extent(ren)
        for t in [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LETTER]:
            bb = t.get_bbox_patch().get_window_extent(ren)
            gl, gt = (bb.x0 - axb.x0) / mm, (axb.y1 - bb.y1) / mm
            out[t.get_text()] = dict(left_mm=round(float(gl), 2), top_mm=round(float(gt), 2))
            assert gl >= 0.5 and gt >= 0.5, "letter %s box too close to the spines: %.2f mm, %.2f mm" % (t.get_text(), gl, gt)
    log("letter boxes inside the spines: %s" % out)
    return out


def b_scale(fig, ax):
    """mm on the page per unit of the x and y axes of (b)."""
    pos = ax.get_position()
    w_mm, h_mm = pos.width * fig.get_figwidth() * 25.4, pos.height * fig.get_figheight() * 25.4
    return w_mm / (B_XLIM[1] - B_XLIM[0]), h_mm / (B_YLIM[1] - B_YLIM[0])


def marker_outer_mm(filled):
    """Outer radius of a (b) marker in mm: half the marker size plus half its edge width (matplotlib strokes the edge on the path)."""
    return (0.5 * B_MS + 0.5 * (B_MEW_FILLED if filled else B_MEW_OPEN)) * 25.4 / 72.0


def ylabel_extent(fig, ax, log):
    """Length of the y label of (b) on the page against the axes height (mm), and its gap to the figure edges (asserted inside)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    lb = ax.yaxis.label.get_window_extent(ren)
    axb = ax.get_window_extent(ren)
    W, H = fig.canvas.get_width_height()
    out = dict(label_mm=round(lb.height / mm, 2), axes_mm=round(axb.height / mm, 2), top_gap_mm=round((H - lb.y1) / mm, 2), bottom_gap_mm=round(lb.y0 / mm, 2))
    assert lb.y0 > 0 and lb.y1 < H and lb.x0 > 0, "y label of (b) outside the figure: %s" % out
    log("(b) y label extent: %s" % out)
    return out


def ring_radii_mm():
    """Outer and inner radius in mm of the ring marker of (b) (v8): half the marker size plus and minus half its edge width."""
    return (0.5 * B_MS + 0.5 * B_MEW_OPEN) * 25.4 / 72.0, (0.5 * B_MS - 0.5 * B_MEW_OPEN) * 25.4 / 72.0


def b_geometry_v8(fig, ax, drawn, log):
    """Printed geometry of (b) in figure v8: the gap in mm between neighbouring rings of a group (asserted larger than 0.5 mm), and
    for every whisker (drawn over its ring, B_WHISKER_CAP ends (v9 round, v8 butt), no caps) its length on the page and the signed offset of each end from the
    marker centre in mm, classed against the ring: on the white face (|offset| below the inner radius: the end shows inside the
    ring), on the ring stroke (between the inner and outer radius: the end merges with the ring), beyond the ring (outside the outer
    radius); a whisker shorter than B_DOT_MM reads as a dot or does not show; whether the marker lies inside its whisker."""
    fig.canvas.draw()
    mm_x, mm_y = b_scale(fig, ax)
    r_out, r_in = ring_radii_mm()
    ext = 0.5 * B_ELW * 25.4 / 72.0 if B_WHISKER_CAP in ("round", "projecting") else 0.0     # v9: the round end reaches half the width beyond the data end
    gap = min(np.diff(B_SEA_OFFSETS)) * mm_x - 2.0 * r_out
    assert gap > 0.5, "rings of (b) closer than 0.5 mm: %.2f mm" % gap
    ws = []
    for d in drawn:
        ends = {}
        for end, v in (("lower", d["lo"]), ("upper", d["hi"])):
            o = (float(v) - d["trend"]) * mm_y
            tip = o + (ext if end == "upper" else -ext)                # drawn tip of the line (the data end with butt ends)
            a = abs(tip)
            ends[end] = dict(offset_mm=round(o, 2), tip_mm=round(tip, 2), status="on the white face" if a < r_in else ("on the ring stroke" if a <= r_out else "beyond the ring"))
        length = (d["hi"] - d["lo"]) * mm_y
        ws.append(dict(component=d["component"], sea=d["sea"], length_mm=round(float(length), 2), dot=bool(length < B_DOT_MM), marker_inside=bool(d["lo"] <= d["trend"] <= d["hi"]),
                       lower=ends["lower"], upper=ends["upper"]))
    count = {s_: sum(1 for w in ws for e in ("lower", "upper") if w[e]["status"] == s_) for s_ in ("on the white face", "on the ring stroke", "beyond the ring")}
    out = dict(mm_per_unit_y=round(float(mm_y), 3), ring_outer_radius_mm=round(r_out, 3), ring_inner_radius_mm=round(r_in, 3), whisker_width_mm=round(B_ELW * 25.4 / 72.0, 3),
               whisker_ends=B_WHISKER_CAP, end_extension_mm=round(ext, 3),
               marker_gap_mm=round(float(gap), 2), end_counts=count, dots=sum(1 for w in ws if w["dot"]), marker_outside_whisker=sum(1 for w in ws if not w["marker_inside"]),
               whiskers=ws)
    log("(b) geometry (v8): %s" % out)
    return out


def b_geometry(fig, ax, drawn, log):
    """Figure v7 (not used in figure v8). Printed geometry of (b): the gap in mm between neighbouring markers of a group (asserted larger than 0.5 mm), and every whisker
    arm tested on its own (v6 tested the symmetric half-length): the arm from the marker centre to the cap, (Sen - low) or (high -
    Sen) in mm, against the outer radius R of its marker (0.5 x (size + edge width); open markers have the wider edge); the cap is a
    stroke of width w (B_ELW, 1.0 pt) and half-length c (B_CAPSIZE, 2.0 pt) centred at the arm end. Status hidden: arm and cap wholly
    under the marker (the far corners of the cap stroke, sqrt(c^2 + (arm + w/2)^2), within R); cap on outline: the arm lies under the
    marker (arm not longer than R) but the ends of the cap show as short marks at the outline; fused: the cap lies within one whisker
    width outside the marker edge, so it reads as part of the outline; visible otherwise. Mean-level arms are not drawn (v7) and are
    listed as such."""
    fig.canvas.draw()
    mm_x, mm_y = b_scale(fig, ax)
    d_mm = B_MS * 25.4 / 72.0
    gap = min(np.diff(B_SEA_OFFSETS)) * mm_x - d_mm
    assert gap > 0.5, "markers of (b) closer than 0.5 mm: %.2f mm" % gap
    elw_mm = B_ELW * 25.4 / 72.0
    cap_mm = B_CAPSIZE * 25.4 / 72.0
    arms = []
    for d in drawn:
        R = marker_outer_mm(d["filled"])
        for arm, length in (("lower", d["trend"] - d["lo"]), ("upper", d["hi"] - d["trend"])):
            L = float(length) * mm_y
            if not d["whisker"]:
                status = "not drawn"
            elif np.hypot(cap_mm, L + 0.5 * elw_mm) <= R:
                status = "hidden"
            elif L <= R:
                status = "cap on outline"
            elif L <= R + elw_mm:
                status = "fused"
            else:
                status = "visible"
            arms.append(dict(component=d["component"], sea=d["sea"], arm=arm, length_mm=round(L, 2), outer_radius_mm=round(R, 2), status=status))
    count = {s_: sum(1 for a_ in arms if a_["status"] == s_) for s_ in ("visible", "fused", "cap on outline", "hidden", "not drawn")}
    out = dict(mm_per_unit_y=round(float(mm_y), 3), marker_diameter_mm=round(d_mm, 2), marker_outer_radius_mm=dict(filled=round(marker_outer_mm(True), 3), open=round(marker_outer_mm(False), 3)),
               whisker_width_mm=round(elw_mm, 3), cap_half_length_mm=round(cap_mm, 3), marker_gap_mm=round(float(gap), 2), arm_counts=count, arms=arms)
    log("(b) geometry: %s" % out)
    return out


def marker_overlaps(fig, ax, vals, log):
    """Pairs of mouth markers of (c) whose centres are closer than one marker diameter (sqrt(MARKER_S) pt) on the printed map, with
    their distance, values and classes (the reviewer's count of figure v3: 13 pairs)."""
    fig.canvas.draw()
    c = vals[(vals.panel == "c") & (vals.quantity == "tide_p99")].reset_index(drop=True)
    xy = ax.transData.transform(c[["lon", "lat"]].to_numpy(float))
    px_per_mm = fig.dpi / 25.4
    d_px = np.sqrt(MARKER_S) * fig.dpi / 72.0
    out = []
    for i in range(len(c)):
        for j in range(i + 1, len(c)):
            dist = float(np.hypot(*(xy[i] - xy[j])))
            if dist < d_px:
                vi, vj = c.value.iloc[i], c.value.iloc[j]
                both = pd.notna(vi) and pd.notna(vj)
                out.append(dict(a=c.hyriv.iloc[i], b=c.hyriv.iloc[j], dist_mm=round(dist / px_per_mm, 2), dist_px300=round(dist * 300.0 / fig.dpi, 1),
                                va=None if pd.isna(vi) else round(float(vi), 4), vb=None if pd.isna(vj) else round(float(vj), 4),
                                diff=round(abs(float(vi) - float(vj)), 4) if both else None,
                                same_class=bool(tide_class([vi])[0] == tide_class([vj])[0]) if both else None,
                                same_station=bool(vals[(vals.panel == "c") & (vals.hyriv == c.hyriv.iloc[i])].p1_station.iloc[0]
                                                  == vals[(vals.panel == "c") & (vals.hyriv == c.hyriv.iloc[j])].p1_station.iloc[0])))
    log("(c) overlapping mouth markers (centres closer than %.2f mm): %d pairs %s" % (d_px / px_per_mm, len(out), out))
    return out, round(d_px / px_per_mm, 2)


def median_proximity(fig, ax, vals, log):
    """Water years in which two sea medians of (a) lie closer than one bold line width on the page (LW_MEDIAN converted to mm of the
    y axis); there one line necessarily covers the other."""
    fig.canvas.draw()
    h_mm = ax.get_position().height * fig.get_figheight() * 25.4
    lw_data = LW_MEDIAN * 25.4 / 72.0 * (A_YLIM_MM[1] - A_YLIM_MM[0]) / h_mm
    med = vals[(vals.panel == "a") & (vals.quantity == "level_term_sea_median")].pivot(index="water_year", columns="sea_r2", values="value") * 1000.0
    out = {}
    for i, s1 in enumerate(FI.SEA_ORDER):
        for s2 in FI.SEA_ORDER[i + 1:]:
            out["%s and %s" % (FI.sea_display(s1), FI.sea_display(s2))] = int((np.abs(med[s1] - med[s2]) < lw_data).sum())
    log("(a) water years with two medians closer than one bold line width (%.2f mm of the axis): %s" % (lw_data, out))
    return dict(line_width_axis_mm=round(float(lw_data), 2), pairs=out)


def median_visibility(png_path, fig, ax, log, tol=12, run_px=4):
    """Reviewer test of figure v3 on the exported PNG: for each sea and each water-year column of (a), is there a solid vertical run of
    at least run_px pixels within tol (per channel, 0 to 255) of the pure sea colour inside the axes? Returns {sea: columns found}."""
    from PIL import Image
    from matplotlib.colors import to_rgb
    im = np.asarray(Image.open(png_path).convert("RGB")).astype(int)
    Hpx, Wpx = im.shape[:2]
    fig.canvas.draw()
    W0, H0 = fig.canvas.get_width_height()
    sx, sy = Wpx / W0, Hpx / H0
    bb = ax.get_window_extent()
    r0, r1 = int(np.ceil((H0 - bb.y1) * sy)) + 2, int(np.floor((H0 - bb.y0) * sy)) - 2
    out = {}
    for sea in FI.SEA_ORDER:
        rgb = np.round(255 * np.array(to_rgb(FI.sea_colour(sea)))).astype(int)
        found = 0
        for y in YEARS:
            xc = int(round(ax.transData.transform((float(y), 0.0))[0] * sx))
            col = im[r0:r1, xc, :]
            ok = (np.abs(col - rgb).max(axis=1) <= tol).astype(int)
            best, cur = 0, 0
            for v in ok:
                cur = cur + 1 if v else 0
                best = max(best, cur)
            found += int(best >= run_px)
        out[FI.sea_display(sea)] = found
    log("(a) median visibility on the PNG (solid run of %d px within %d of the sea colour per water-year column, of %d): %s" % (run_px, tol, len(YEARS), out))
    return out


def square_legend(leg):
    fr = leg.get_frame()
    fr.set_boxstyle("square", pad=0.0); fr.set_edgecolor(KEY_EDGE); fr.set_linewidth(KEY_LW); fr.set_facecolor("white"); fr.set_alpha(1.0)
    return leg


def close_corner(coast, log):
    """Coast dict with the Rioni delta corner of Georgia (CORNER_BOX, outside Türkiye) closed: binary closing of the land mask with a
    disk of CORNER_CLOSE_PX mask pixels and holes filled inside the box (land only added), coast segments rebuilt with the batch 1
    pipeline (p2_coastmask.coast_segments, min_km 15, simplify_dp 0.0015 degrees). Asserts that the rebuild of the unmodified mask
    equals the cached segments and that no vertex outside the box moves by more than 0.002 degrees. Nothing is written."""
    from scipy import ndimage as ndi
    from p2_coastmask import coast_segments
    glat, glon, land = coast["glat"], coast["glon"], coast["land"]
    lon0, lat0, lon1, lat1 = CORNER_BOX
    m = pd.read_csv(C.OUTPUTS["OUTLETS_MASTER_V4"])
    b = m[m.set_b == 1]

    def in_box(x, y, mg=0.0):                  # v4: the whole box (v3 tested only the lower left corner, so the box ran north-east unbounded)
        return (x >= lon0 - mg) & (x <= lon1 + mg) & (y >= lat0 - mg) & (y <= lat1 + mg)
    assert not in_box(b.lon_mouth.to_numpy(float), b.lat_mouth.to_numpy(float)).any(), "a set B mouth lies in the corner box"

    def rebuild(mask):
        return [MH.simplify_dp(s, MH.COAST_SIMPLIFY_DEG) for s in coast_segments(mask, glat, glon, min_km=MH.COAST_MIN_KM)]
    same = rebuild(land)
    assert len(same) == len(coast["segments"]) and all(np.array_equal(a, b_) for a, b_ in zip(same, coast["segments"])), "rebuild differs from the cache"
    rs = (glat >= lat0) & (glat <= lat1); cs = (glon >= lon0) & (glon <= lon1)
    sub = land[np.ix_(rs, cs)]
    r = CORNER_CLOSE_PX
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = (xx * xx + yy * yy) <= r * r
    p = r + 2
    cl = ndi.binary_closing(np.pad(sub, p, mode="edge"), structure=disk)[p:-p, p:-p]
    cl = ndi.binary_fill_holes(cl) | sub
    land2 = land.copy()
    land2[np.ix_(rs, cs)] = cl
    n_changed = int((land2 != land).sum())
    segs = rebuild(land2)

    def inside(xy, mg=0.0):
        return in_box(xy[:, 0], xy[:, 1], mg)
    old_out = np.vstack([s[~inside(s, 0.02)] for s in coast["segments"]])
    new_out = np.vstack([s[~inside(s, 0.02)] for s in segs])
    from scipy.spatial import cKDTree
    d_new = cKDTree(old_out).query(new_out)[0]; d_old = cKDTree(new_out).query(old_out)[0]
    dmax = float(max(d_new.max(), d_old.max()))
    assert dmax <= 0.002, "coast outside the corner box moved by %.4f degrees" % dmax
    n_in_old = int(sum(inside(s).sum() for s in coast["segments"])); n_in_new = int(sum(inside(s).sum() for s in segs))
    closed_old = sum(1 for s in coast["segments"] if inside(s).all()); closed_new = sum(1 for s in segs if inside(s).all())
    rec = dict(box_deg=CORNER_BOX, close_disk_radius_px=r, mask_px_deg=round(float(np.diff(glon[:2])[0]), 6), mask_px_set_to_land=n_changed,
               vertices_in_box_before=n_in_old, vertices_in_box_after=n_in_new, segments_inside_box_before=closed_old, segments_inside_box_after=closed_new,
               segments_before=len(coast["segments"]), segments_after=len(segs), max_shift_outside_box_deg=round(dmax, 6),
               rebuild_of_unmodified_mask_equals_cache=True)
    log("corner closed: %s" % rec)
    out = dict(coast); out.update(land=land2, segments=segs, corner=rec)
    return out, rec


def sea_label_artist(ax, text):
    for t in ax.texts:
        if t.get_gid() == MH.GID_BASEMAP and t.get_text().replace("\n", " ") == text:
            return t
    raise KeyError(text)


def keep_labels_off_spines(fig, ax, labels, coast, mouths, log):
    """Move a sea label inward when its text extent lies less than LABEL_GAP_MM from a map spine (the frame check of p2_map_helpers
    covers only the outer figure frame); the moved box keeps its sea (or land) fraction and 0.15 degrees from every mouth."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); mm = fig.dpi / 25.4
    axb = ax.get_window_extent(ren)
    out = {}
    for key, rec in labels.items():
        t = sea_label_artist(ax, rec["text"])
        bb = t.get_window_extent(ren)
        gaps = dict(left=(bb.x0 - axb.x0) / mm, right=(axb.x1 - bb.x1) / mm, bottom=(bb.y0 - axb.y0) / mm, top=(axb.y1 - bb.y1) / mm)
        dx_px = max(0.0, LABEL_GAP_MM - gaps["left"]) * mm - max(0.0, LABEL_GAP_MM - gaps["right"]) * mm
        dy_px = max(0.0, LABEL_GAP_MM - gaps["bottom"]) * mm - max(0.0, LABEL_GAP_MM - gaps["top"]) * mm
        moved = None
        if dx_px or dy_px:
            x, y = t.get_position()
            px, py = ax.transData.transform((x, y))
            nx, ny = ax.transData.inverted().transform((px + dx_px + np.sign(dx_px) * 1.0, py + dy_px + np.sign(dy_px) * 1.0))
            t.set_position((nx, ny))
            x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t)
            frac = MH.mask_fraction(coast, x0, y0, x1, y1, "land" if rec.get("on_land") else "sea")
            need = 1.0 - 1e-9 if rec.get("on_land") else 0.995
            dxm = np.clip(np.abs(mouths[:, 0] - 0.5 * (x0 + x1)) - 0.5 * (x1 - x0), 0, None); dym = np.clip(np.abs(mouths[:, 1] - 0.5 * (y0 + y1)) - 0.5 * (y1 - y0), 0, None)
            dm = float(np.hypot(dxm, dym).min())
            assert frac >= need and dm >= 0.15, "sea label %s moved off the spine breaks its checks: fraction %.3f, mouth distance %.3f" % (key, frac, dm)
            rec.update(lon=float(nx), lat=float(ny), sea_fraction=MH.mask_fraction(coast, x0, y0, x1, y1, "sea"), box=(x0, y0, x1, y1), moved=True)
            moved = dict(shift_deg=(round(float(nx - x), 3), round(float(ny - y), 3)), fraction=round(float(frac), 4), mouth_distance_deg=round(dm, 3))
            fig.canvas.draw(); bb = t.get_window_extent(ren)
            gaps = dict(left=(bb.x0 - axb.x0) / mm, right=(axb.x1 - bb.x1) / mm, bottom=(bb.y0 - axb.y0) / mm, top=(axb.y1 - bb.y1) / mm)
        assert min(gaps.values()) >= LABEL_GAP_MM - 0.05, "sea label %s still %.2f mm from a spine" % (key, min(gaps.values()))
        out[key] = dict(min_gap_mm=round(float(min(gaps.values())), 2), moved=moved)
    log("sea labels off the spines (at least %.1f mm): %s" % (LABEL_GAP_MM, out))
    return out


def marmara_leader(fig, ax, labels, coast, mouths, log):
    """Thin leader from the bottom of the Sea of Marmara label on Thracian land to a sea point of the Sea of Marmara (basemap artist,
    sea text colour); the end point is sea on the mask and the leader keeps 0.15 degrees from every mouth."""
    rec = labels["Marmara"]
    assert rec.get("on_land"), "the Sea of Marmara label is in the sea; no leader needed"
    t = sea_label_artist(ax, rec["text"])
    x0, y0, x1, y1 = MH._text_box_deg(fig, ax, t)
    ex, ey = MARMARA_LEADER_END
    sx, sy = 0.5 * (x0 + x1) + 0.12, y0 - 0.02
    assert MH.mask_fraction(coast, ex - 0.03, ey - 0.03, ex + 0.03, ey + 0.03, "sea") >= 1.0 - 1e-9, "leader end is not sea"
    A = np.array([sx, sy]); B = np.array([ex, ey]); d = B - A
    tt = np.clip(((mouths - A) @ d) / float(d @ d), 0.0, 1.0)
    dist = float(np.min(np.hypot(*(mouths - (A + tt[:, None] * d)).T)))
    assert dist >= 0.15, "Marmara leader passes %.3f degrees from a mouth" % dist
    ln = Line2D([sx, ex], [sy, ey], color=FI.NEUTRALS["sea_text"], linewidth=0.5, zorder=MH.Z_SEALABEL, gid=MH.GID_BASEMAP, solid_capstyle="round")
    ax.add_line(ln)
    out = dict(start=(round(sx, 3), round(sy, 3)), end=(ex, ey), mouth_distance_deg=round(dist, 3), end_sea_fraction=1.0)
    log("Sea of Marmara leader: %s" % out)
    return out


# ------------------------------------------------------------------------------------------------ panels
def draw_a(fig, ax, vals, log):
    a = vals[(vals.panel == "a") & (vals.quantity == "level_term")]
    med = vals[(vals.panel == "a") & (vals.quantity == "level_term_sea_median")]
    n_lines = 0
    for sea in FI.SEA_ORDER:
        col = FI.sea_colour(sea)
        for st, g in a[a.sea_r2 == sea].groupby("p1_station"):
            g = g.sort_values("water_year")
            ax.plot(g.water_year.values, 1000.0 * g.value.values, color=col, linewidth=LW_STATION, alpha=ALPHA_STATION, zorder=2.0, solid_capstyle="round")
            n_lines += 1
    # v4: medians dark to light (the light Aegean Sea and Sea of Marmara medians on top) with a 0.25 pt white casing
    assert sorted(A_MEDIAN_ORDER) == sorted(FI.SEA_ORDER)
    casing = [pe.Stroke(linewidth=LW_MEDIAN + 2.0 * MEDIAN_CASING_PT, foreground="white"), pe.Normal()]
    for i, sea in enumerate(A_MEDIAN_ORDER):
        g = med[med.sea_r2 == sea].sort_values("water_year")
        ax.plot(g.water_year.values, 1000.0 * g.value.values, color=FI.sea_colour(sea), linewidth=LW_MEDIAN, zorder=3.0 + 0.01 * i,
                solid_capstyle="round", path_effects=casing, gid="median_%s" % sea)
    ax.set_xlim(YEARS[0] - 0.5, YEARS[-1] + 0.5); ax.set_ylim(*A_YLIM_MM)
    assert 1000.0 * a.value.min() > A_YLIM_MM[0] and 1000.0 * a.value.max() < A_YLIM_MM[1], "level term outside the axis range"
    ax.set_xticks([1980, 1990, 2000, 2010, 2020]); ax.set_yticks(list(A_YTICKS_MM))
    ax.set_xlabel("Water year", fontsize=FI.FS_LABEL, labelpad=2.0); ax.set_ylabel("Mean-level component (mm)", fontsize=FI.FS_LABEL, labelpad=2.5)
    ax.tick_params(labelsize=FI.FS_BASE)
    FI.box_panel(ax)
    x_leg = F85.letter_right_axes(fig, ax) + 0.015
    handles = [Line2D([0], [0], color=FI.sea_colour(s), linewidth=LW_MEDIAN) for s in FI.SEA_ORDER]
    leg1 = ax.legend(handles, [FI.sea_display(s) for s in FI.SEA_ORDER], loc="upper left", bbox_to_anchor=(x_leg, 1.0 - 0.10 / TOP_H * 1.0), fontsize=FI.FS_LEGEND,
                     handlelength=1.6, borderpad=0.4, labelspacing=0.28, handletextpad=0.5, borderaxespad=0.0, fancybox=False)
    square_legend(leg1); leg1.set_zorder(6)
    ax.add_artist(leg1)
    grey = FI.NEUTRALS["reference"]
    h2 = [Line2D([0], [0], color=grey, linewidth=LW_STATION, alpha=ALPHA_STATION), Line2D([0], [0], color=grey, linewidth=LW_MEDIAN)]
    leg2 = ax.legend(h2, ["Station", "Sea median"], loc="lower right", fontsize=FI.FS_LEGEND,
                     handlelength=1.6, borderpad=0.4, labelspacing=0.28, handletextpad=0.5, borderaxespad=0.35, fancybox=False)
    square_legend(leg2); leg2.set_zorder(6)
    log("panel a: %d station lines, 4 sea medians (order %s, white casing %.2f pt), %d water years, drawn in mm" % (
        n_lines, ", ".join(A_MEDIAN_ORDER), MEDIAN_CASING_PT, len(YEARS)))
    return dict(station_lines=n_lines, sea_medians=4, years=len(YEARS)), [leg1, leg2]


def group_labels(fig, ax, log):
    """Group labels of (b) drawn line by line (v7) so that the lines of the three labels share baselines (v6: two-line tick labels,
    whose tops and baselines differed by the glyphs of each label): line k of every label at -(B_GROUP_PAD_PT + ascent) - k x line
    height in points below the axes, ascent and line height of the string 'lp' at the tick label size (the multi-line layout of
    matplotlib at a line spacing of 1.0, as the v6 tick labels)."""
    from matplotlib.font_manager import FontProperties
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    fp = FontProperties(size=FI.FS_BASE)
    _, h, d = ren.get_text_width_height_descent("lp", fp, ismath=False)
    px2pt = 72.0 / fig.dpi
    asc_pt, step_pt = (h - d) * px2pt, h * px2pt
    arts = []
    for gx, (_, lab) in enumerate(B_COMPONENTS):
        for k, line in enumerate(lab.split("\n")):
            arts.append(ax.annotate(line, xy=(float(gx), 0.0), xycoords=("data", "axes fraction"), xytext=(0.0, -(B_GROUP_PAD_PT + asc_pt) - k * step_pt),
                                    textcoords="offset points", ha="center", va="baseline", fontsize=FI.FS_BASE, annotation_clip=False))
    fig.canvas.draw()
    base = {}
    for a_ in arts:
        base.setdefault(round(a_.xyann[1], 4), []).append(a_.get_text())
    out = dict(first_baseline_pt=round(-(B_GROUP_PAD_PT + asc_pt), 3), line_step_pt=round(step_pt, 3), lines=int(len(arts)),
               baselines={"%.3f pt" % k_: v_ for k_, v_ in base.items()})
    assert len(base) == 2 and all(len(v_) == 3 for v_ in base.values()), out
    log("(b) group labels on shared baselines: %s" % out)
    return out


def draw_b_v8(fig, ax, vals, log):
    """Figure v8, purely descriptive dot and whisker chart on one shared axis in mm per decade (decision of 25 September 2026): for
    each component and sea the marker is the Theil-Sen slope of the sea median annual series over water years 1980 to 2023 (row
    *_sea_median_sen_decade) and the whisker spans the 10th to 90th percentile of the Theil-Sen slopes of the stations of that sea
    (rows *_station_sen_p10 and _p90; the minimum and maximum where the sea has fewer than STATION_MIN_N stations). Every marker is
    the same ring (white face, sea-colour edge; no filled or open distinction), the whisker is drawn over it in the sea colour with
    round ends (v9; v8 butt) and no caps, so that a spread shorter than the ring radius shows on the white face. No test, p value or
    interval is drawn. v10: the key glyph of the whisker is the ring with the bar over it.
    Returns (drawn records, legend, group label record)."""
    g0 = ax.axhline(0.0, color=FI.NEUTRALS["grid"], linewidth=0.5, zorder=1.0)            # zero reference (not data)
    g0.set_gid(MH.GID_BASEMAP)
    drawn, allv = [], []

    def one(q, sea, pn):
        r_ = vals[(vals.quantity == q) & (vals.sea_r2 == sea)]
        assert len(r_) == 1 and r_.panel.iloc[0] == pn, (q, sea, pn, list(r_.panel))
        return r_.iloc[0]
    for gi, (q, _) in enumerate(B_COMPONENTS):
        for si, sea in enumerate(FI.SEA_ORDER):
            r_tr = one(q + "_sea_median_sen_decade", sea, "b")
            n_st = int(one(q + "_station_sen_median", sea, "not_drawn").n)
            use_pct = n_st >= STATION_MIN_N
            r_lo = one(q + ("_station_sen_p10" if use_pct else "_station_sen_min"), sea, "b")
            r_hi = one(q + ("_station_sen_p90" if use_pct else "_station_sen_max"), sea, "b")
            tr, lo, hi = float(r_tr.value), float(r_lo.value), float(r_hi.value)
            assert lo <= hi and int(r_lo.n) == int(r_hi.n) == n_st, (q, sea, lo, hi)
            n_st_rows = int(((vals.quantity == q + "_station_sen_decade") & (vals.sea_r2 == sea)).sum())
            assert n_st_rows == n_st, (q, sea, n_st_rows, n_st)
            x = gi + B_SEA_OFFSETS[si]
            col = FI.sea_colour(sea)
            ax.plot([x], [tr], linestyle="none", marker="o", markersize=B_MS, markerfacecolor="white", markeredgecolor=col,
                    markeredgewidth=B_MEW_OPEN, zorder=3.0)
            ax.plot([x, x], [lo, hi], color=col, linewidth=B_ELW, solid_capstyle=B_WHISKER_CAP, zorder=3.5)     # over the ring (v9: round ends)
            drawn.append(dict(component=q, sea=sea, x=x, trend=tr, lo=lo, hi=hi, kind="p10 to p90" if use_pct else "range", n_stations=n_st,
                              n_median=int(r_tr.n), whisker=True))
            allv += [tr, lo, hi]
    assert min(allv) > B_YLIM[0] and max(allv) < B_YLIM[1], "(b) values %.2f to %.2f outside %s" % (min(allv), max(allv), B_YLIM)
    ax.set_xlim(*B_XLIM); ax.set_ylim(*B_YLIM)
    ax.set_xticks([])
    ax.set_yticks(list(B_YTICKS))                                  # default formatter: the minus sign of (a)
    ax.set_ylabel(B_YLABEL_V8, fontsize=FI.FS_LABEL, labelpad=2.5)
    ax.tick_params(labelsize=FI.FS_BASE)
    FI.box_panel(ax)
    grp = group_labels(fig, ax, log)
    grey = FI.NEUTRALS["reference"]
    h_med = Line2D([], [], linestyle="none", marker="o", markersize=B_MS, markerfacecolor="white", markeredgecolor=grey, markeredgewidth=B_MEW_OPEN)
    from matplotlib.markers import MarkerStyle
    h_st = Line2D([], [], linestyle="none", marker=MarkerStyle("|", capstyle=B_WHISKER_CAP), markersize=B_KEY_WHISKER_PT, markeredgewidth=B_ELW, color=grey)
    any_range = any(d["kind"] == "range" for d in drawn)
    labels = [B_KEY_V8[0], B_KEY_V8_RANGE if any_range else B_KEY_V8[1]]
    # v10: the whisker glyph is the same grey ring with the bar drawn over it (HandlerTuple overlays the handles in one box, the
    # bar last, as the whisker is drawn over its ring in the plot); v8 and v9: the bar alone
    from matplotlib.legend_handler import HandlerTuple
    h_ring = Line2D([], [], linestyle="none", marker="o", markersize=B_MS, markerfacecolor="white", markeredgecolor=grey, markeredgewidth=B_MEW_OPEN)
    h_second = (h_ring, h_st) if B_KEY_RING_WITH_BAR else h_st
    leg = ax.legend([h_med, h_second], labels, loc="upper right", fontsize=FI.FS_LEGEND, handler_map={tuple: HandlerTuple(ndivide=1, pad=0.0)},
                    handlelength=1.6, handleheight=1.6, borderpad=0.4, labelspacing=0.28, handletextpad=0.5, borderaxespad=0.35, fancybox=False)
    square_legend(leg); leg.set_zorder(6)
    fig.canvas.draw()
    kb = leg.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transData.inverted())
    key_span = dict(y_low=round(float(kb.y0), 1), y_high=round(float(kb.y1), 1), x_left=round(float(kb.x0), 2), x_right=round(float(kb.x1), 2))
    log("(b) key frame spans %.1f to %.1f mm per decade on the y axis (x %.2f to %.2f)" % (kb.y0, kb.y1, kb.x0, kb.x1))
    log("panel b (v8): %d markers (rings), %d whiskers (%s), Sen slope of the sea median series [whisker] (mm per decade) %s" % (
        len(drawn), len(drawn), "some station ranges" if any_range else "all 10th to 90th percentiles",
        ["%s %s %.2f [%.2f, %.2f] n %d" % (d["component"], d["sea"], d["trend"], d["lo"], d["hi"], d["n_stations"]) for d in drawn]))
    return drawn, leg, dict(group_labels=grp, key=labels, any_range=any_range, key_span=key_span,
                            key_glyphs=["grey ring", "grey ring with the grey bar drawn over it" if B_KEY_RING_WITH_BAR else "grey bar"])


def draw_b(fig, ax, vals, log):
    """Figure v7 (not used in figure v8). Dot and whisker chart on one shared axis in mm per decade: Theil-Sen slope of the sea median annual series over water years
    1980 to 2023 for the mean-level component, the mean daily maximum surge and the annual maximum tide; the four seas side by side in
    each group; the interval of every series is the AR(1) residual bootstrap interval at the calibrated level (one method for all 12);
    filled marker where it excludes 0, open marker otherwise; whiskers drawn for the surge and the tide, not for the mean-level
    component (text B_LEVEL_NOTE under that group) (v6: moving-block bootstrap of the pairs, all 12 whiskers; v5: OLS slope,
    Student t interval, fill by the OLS p). Returns (drawn records, legend, note text artist, group label record)."""
    from matplotlib.container import ErrorbarContainer
    from matplotlib.collections import LineCollection
    g0 = ax.axhline(0.0, color=FI.NEUTRALS["grid"], linewidth=0.5, zorder=1.0)            # zero reference (not data)
    g0.set_gid(MH.GID_BASEMAP)
    drawn, allv = [], []
    one = lambda q, sea, pn: vals[(vals.panel == pn) & (vals.quantity == q) & (vals.sea_r2 == sea)]      # noqa: E731
    for gi, (q, _) in enumerate(B_COMPONENTS):
        pre = q + "_sea_median_sen"
        p_iv = "b" if B_WHISKER[q] else "b_input"
        for si, sea in enumerate(FI.SEA_ORDER):
            r_tr = one(pre + "_decade", sea, "b")
            r_lo, r_hi = one(pre + "_arb_low", sea, p_iv), one(pre + "_arb_high", sea, p_iv)
            assert all(len(r_) == 1 for r_ in (r_tr, r_lo, r_hi)), (q, sea)
            tr, lo, hi = (float(r_.value.iloc[0]) for r_ in (r_tr, r_lo, r_hi))
            assert lo <= tr <= hi, (q, sea, lo, tr, hi)
            x = gi + B_SEA_OFFSETS[si]
            col = FI.sea_colour(sea)
            sig = bool(lo > 0.0 or hi < 0.0)                                   # the interval excludes 0
            if B_WHISKER[q]:
                ax.errorbar([x], [tr], yerr=[[tr - lo], [hi - tr]], fmt="none", ecolor=col, elinewidth=B_ELW, capsize=B_CAPSIZE, capthick=B_ELW, zorder=2.0)
                allv += [lo, hi]
            ax.plot([x], [tr], linestyle="none", marker="o", markersize=B_MS, markerfacecolor=col if sig else "white", markeredgecolor=col,
                    markeredgewidth=B_MEW_FILLED if sig else B_MEW_OPEN, zorder=3.0)
            drawn.append(dict(component=q, sea=sea, x=x, trend=tr, lo=lo, hi=hi, filled=bool(sig), whisker=bool(B_WHISKER[q]), n=int(r_tr.n.iloc[0])))
            allv.append(tr)
    assert min(allv) > B_YLIM[0] and max(allv) < B_YLIM[1], "(b) values %.2f to %.2f outside %s" % (min(allv), max(allv), B_YLIM)
    ax.set_xlim(*B_XLIM); ax.set_ylim(*B_YLIM)
    ax.set_xticks([])
    ax.set_yticks(list(B_YTICKS))                                  # default formatter: the minus sign of (a)
    ax.set_ylabel(B_YLABEL, fontsize=FI.FS_LABEL, labelpad=2.5)
    ax.tick_params(labelsize=FI.FS_BASE)
    FI.box_panel(ax)
    grp = group_labels(fig, ax, log)
    # text under the mean-level markers (their whiskers are not drawn)
    fig.canvas.draw()
    _, mm_y = b_scale(fig, ax)
    lev = [d for d in drawn if d["component"] == "level_term"]
    y_note = min(d["trend"] for d in lev) - (max(marker_outer_mm(d["filled"]) for d in lev) + B_LEVEL_NOTE_GAP_MM) / mm_y
    note = ax.text(0.0, y_note, B_LEVEL_NOTE, ha="center", va="top", fontsize=FI.FS_LEGEND, linespacing=1.1, zorder=4.0,
                   gid=MH.GID_LEGEND)                            # a key text: tested against the data by chart_layout_check, not as data itself
    # key: marker fill (interval excludes or includes 0) with the whisker in the handle; grey, as the line-weight key of (a)
    grey = FI.NEUTRALS["reference"]

    def handle(filled):
        ln = Line2D([], [], linestyle="none", marker="o", markersize=B_MS, markerfacecolor=grey if filled else "white", markeredgecolor=grey,
                    markeredgewidth=B_MEW_FILLED if filled else B_MEW_OPEN)
        caps = (Line2D([], [], linestyle="none", marker="_", markersize=2 * B_CAPSIZE, markeredgewidth=B_ELW, color=grey),
                Line2D([], [], linestyle="none", marker="_", markersize=2 * B_CAPSIZE, markeredgewidth=B_ELW, color=grey))
        bars = (LineCollection([], colors=grey, linewidths=B_ELW),)
        return ErrorbarContainer((ln, caps, bars), has_xerr=False, has_yerr=True)
    leg = ax.legend([handle(True), handle(False)], B_KEY_ENTRIES, loc="upper right", fontsize=FI.FS_LEGEND,
                    title=B_KEY_TITLE, title_fontsize=FI.FS_LEGEND, alignment="left",
                    handlelength=1.6, handleheight=1.6, borderpad=0.4, labelspacing=0.28, handletextpad=0.5, borderaxespad=0.35, fancybox=False)
    square_legend(leg); leg.set_zorder(6)
    n_open = sum(1 for d in drawn if not d["filled"])
    fig.canvas.draw()
    nb = note.get_window_extent(fig.canvas.get_renderer())
    note_rec = dict(text=B_LEVEL_NOTE.replace("\n", " "), x=0.0, y_top=round(float(y_note), 3), gap_mm=B_LEVEL_NOTE_GAP_MM,
                    width_mm=round(nb.width / fig.dpi * 25.4, 2), height_mm=round(nb.height / fig.dpi * 25.4, 2))
    log("panel b: dot and whisker chart, %d markers (%d filled, %d open), whiskers %d, Sen slopes and bootstrap intervals at the calibrated level (mm per decade) %s; note %s" % (
        len(drawn), len(drawn) - n_open, n_open, sum(1 for d in drawn if d["whisker"]),
        ["%s %s %.2f [%.2f, %.2f]%s" % (d["component"], d["sea"], d["trend"], d["lo"], d["hi"], "" if d["whisker"] else " (whisker not drawn)") for d in drawn], note_rec))
    return drawn, leg, note, dict(group_labels=grp, note=note_rec)


def tide_classes():
    """The six grey levels of (c) (RGBA rows sampled from grayC_r at TIDE_FRACS) and the ListedColormap of the colour bar."""
    from matplotlib.colors import ListedColormap
    base = FI.cmap(CMAP_TIDE)
    rows = np.array([base(f) for f in TIDE_FRACS])
    assert len(rows) == len(TIDE_EDGES) - 1 and np.allclose(np.diff(TIDE_EDGES), 0.05)
    return rows, ListedColormap(rows, name="grayC_r_classes")


def tide_class(v):
    """Class index of tide p99 values (m): e_i <= v < e_(i+1) (a value of 0.15 m or more is above the threshold)."""
    v = np.asarray(v, float)
    assert np.all(v >= TIDE_EDGES[0]) and np.all(v < TIDE_EDGES[-1]), "tide p99 outside the classes"
    return np.digitize(v, TIDE_EDGES[1:-1], right=False)


def tide_rgba(v):
    rows, _ = tide_classes()
    return rows[tide_class(v)]


def draw_c(fig, ax, vals, coast, log):
    c = vals[(vals.panel == "c") & (vals.quantity == "tide_p99")].copy()
    rows, cm_ = tide_classes()
    have = c[c.value.notna()]; miss = c[c.value.isna()]
    assert have.value.min() >= VMIN and have.value.max() < VMAX, "tide p99 outside the colour range"
    counts = FI.draw_basemap(ax, coast, log=log)
    cls = tide_class(have.value.values)
    cols = rows[cls]
    assert ((have.value.values >= THRESHOLD_M) == (cls >= TIDE_EDGES.index(THRESHOLD_M))).all(), "class split differs from the threshold"
    counts.update(class_counts={"%d to %d cm" % (TIDE_EDGES_CM[i], TIDE_EDGES_CM[i + 1]): int((cls == i).sum()) for i in range(len(TIDE_EDGES) - 1)},
                  mouths_at_or_above_threshold=int((have.value.values >= THRESHOLD_M).sum()))
    ax.scatter(have.lon.values, have.lat.values, s=MARKER_S, c=cols, marker="o", edgecolors="black", linewidths=0.45, zorder=MH.Z_DATA)
    nodata = dict(o=dict(marker="o", s=MARKER_S, facecolor="white", edgecolor="black", linewidth=0.45),
                  x=dict(marker="x", s=0.42 * MARKER_S, c="black", linewidths=0.75))
    if len(miss):
        ax.scatter(miss.lon.values, miss.lat.values, s=nodata["o"]["s"], c=nodata["o"]["facecolor"], marker="o", edgecolors="black", linewidths=0.45, zorder=MH.Z_DATA)
        ax.scatter(miss.lon.values, miss.lat.values, s=nodata["x"]["s"], c="black", marker="x", linewidths=0.75, zorder=MH.Z_DATA + 0.01)
    counts.update(mouths_coloured=int(len(have)), mouths_no_tide=int(len(miss)))
    # colour bar in the Syrian and Iraqi strip in cm (v6; v5 in m): label above, ticks below, the 15 cm threshold as a black line with
    # a white edge and a bold tick label; the class colours are those of tide_class on the m values (edges x 100 asserted)
    assert np.allclose(np.array(TIDE_EDGES) * M_TO_CM, TIDE_EDGES_CM) and THRESHOLD_CM in TIDE_EDGES_CM
    lon0, lat0, lon1, lat1 = CBAR_LON[0], CBAR_LAT[0], CBAR_LON[1], CBAR_LAT[1]
    bar_box = FI.deg_colorbar(ax, cm_, VMIN_CM, VMAX_CM, lon0, lat0, lon1, lat1, ticks=list(CBAR_TICKS), label="Tide, 99th percentile (cm)", fmt="%d",
                              n=CBAR_N, orientation="horizontal", label_side="top", tick_len_deg=0.05, pad_deg=0.035)
    x_thr = lon0 + (THRESHOLD_CM - VMIN_CM) / (VMAX_CM - VMIN_CM) * (lon1 - lon0)
    thr = Line2D([x_thr, x_thr], [lat0 - THR_BELOW_DEG, lat1 + THR_ABOVE_DEG], color="black", linewidth=1.1, zorder=MH.Z_KEY + 1.3, gid=MH.GID_LEGEND,
                 solid_capstyle="butt", path_effects=[pe.withStroke(linewidth=2.3, foreground="white")])
    ax.add_line(thr)
    n_bold = 0
    for t in ax.texts:
        if t.get_gid() == MH.GID_LEGEND and t.get_text() == "%d" % THRESHOLD_CM:
            t.set_fontweight("bold"); n_bold += 1
    assert n_bold == 1, "threshold tick label not found once: %d" % n_bold
    boxes = {}
    x0, y0, x1, y1 = bar_box
    boxes["colour_bar"] = MH.deg_box(ax, x0 - 0.08, max(y0 - 0.05, CBAR_FRAME_FLOOR), x1 + 0.08, y1 + 0.06)
    # key of the no-tide marker in the Georgian zone north of the border
    kx, ky = 42.20, 42.2
    MH.key_marker(ax, kx, ky, nodata["o"])
    MH.key_marker(ax, kx, ky, dict(nodata["x"]), zorder=MH.Z_KEY + 1.01)
    kt = FI.key_text(ax, kx + 0.22, ky, "No tide series")
    tx0, ty0, tx1, ty1 = MH._text_box_deg(fig, ax, kt)
    boxes["no_tide_key"] = MH.deg_box(ax, kx - 0.2, ty0 - 0.08, tx1 + 0.1, ty1 + 0.08)
    assert boxes["no_tide_key"][2] <= MAP_BOX[1] - 0.1, "no-tide key box reaches the map edge: %s" % (boxes["no_tide_key"],)
    # v7: gap of each key frame to the map spines on the page (mm), at least KEY_SPINE_GAP_MM
    mmx, mmy = 10.0 * MAP_W / (MAP_BOX[1] - MAP_BOX[0]), 10.0 * MAP_H / (MAP_BOX[3] - MAP_BOX[2])
    gaps = {}
    for k_, (bx0, by0, bx1, by1) in boxes.items():
        g_ = dict(left=(bx0 - MAP_BOX[0]) * mmx, right=(MAP_BOX[1] - bx1) * mmx, bottom=(by0 - MAP_BOX[2]) * mmy, top=(MAP_BOX[3] - by1) * mmy)
        gaps[k_] = {s_: round(float(v_), 2) for s_, v_ in g_.items()}
        assert min(g_.values()) >= KEY_SPINE_GAP_MM - 1e-9, "key %s frame %.2f mm from a map spine" % (k_, min(g_.values()))
    counts["key_spine_gaps_mm"] = gaps
    log("(c) key frames to the map spines (mm): %s" % gaps)
    log("panel c: %d mouths in %d classes of %s %s, %d at or above %.2f m, %d without tide series, colour bar box %s, key box %s" % (
        len(have), len(TIDE_EDGES) - 1, CMAP_TIDE, counts["class_counts"], counts["mouths_at_or_above_threshold"], THRESHOLD_M, len(miss),
        tuple(round(v, 2) for v in boxes["colour_bar"]), tuple(round(v, 2) for v in boxes["no_tide_key"])))
    return counts, boxes


def cmap_sea_distance(vals, log):
    """CIEDE2000 from the drawn marker colour of every mouth of (c) to the four sea colours under normal vision and the three simulated
    deficiencies (p2_cvd): minimum, and the nearest sea per mouth (the reviewer's cross-panel test of figure v2)."""
    import p2_cvd
    from matplotlib.colors import to_rgb
    c = vals[(vals.panel == "c") & (vals.quantity == "tide_p99")].dropna(subset=["value"])
    rgba = tide_rgba(c.value.values)
    sea_rgb = {s: np.array(to_rgb(FI.sea_colour(s))) for s in FI.SEA_ORDER}
    worst = {}
    for k in p2_cvd.KINDS:
        d = [float(p2_cvd.delta_e_2000(p2_cvd.rgb_to_lab(p2_cvd.simulate(np.array(col[:3]), k)),
                                       p2_cvd.rgb_to_lab(p2_cvd.simulate(sea_rgb[s], k)))) for col in rgba for s in FI.SEA_ORDER]
        worst[k] = round(min(d), 2)
    rows, _ = tide_classes()
    lstar = [round(float(p2_cvd.rgb_to_lab(np.array(r_[:3]))[0]), 1) for r_ in rows]
    steps = [round(a - b, 1) for a, b in zip(lstar[:-1], lstar[1:])]
    log("(c) marker colours against the sea colours, CIEDE2000 minimum: %s; class L* %s, steps %s" % (worst, lstar, steps))
    return worst, dict(lstar=lstar, steps=steps)


# ------------------------------------------------------------------------------------------------ notes
def finalise_notes(raw_path, final_path, rec, log):
    """Text fixes of the notes written by p2_figstyle_ijc.write_notes (batch 1 format), written to final_path (never overwritten):
    thousands separators in the markdown Counts list (the json block keeps integers), the PNG size computed from its pixels, and the
    widths of spec r9 in the Style line (the style layer lists a 12.0 cm intermediate width that spec r9 does not name), and (v4) the
    file paths of the Files section with forward slashes (v3 mixed them); no backslash is left in the file."""
    txt = open(raw_path, encoding="utf-8").read()
    lines = txt.split("\n")
    sec = None; n_fix = dict(counts=0, png=0, style=0, paths=0)
    for i, l in enumerate(lines):
        if l.startswith("## "):
            sec = l[3:].strip()
            continue
        if l.startswith("```"):
            sec = "json"
            continue
        if sec == "Counts":
            m = re.match(r"^- (\w+): (-?\d+)$", l)
            if m and abs(int(m.group(2))) >= 1000:
                lines[i] = "- %s: %s" % (m.group(1), FI.fmt_thousands(int(m.group(2)))); n_fix["counts"] += 1
        elif sec == "Files" and l.startswith("- PNG: "):
            wpx, hpx = rec["png_px"]; dpi = float(rec["dpi"])
            lines[i] = "- PNG: %s, %s x %s px, %.1f dpi, %.2f x %.2f cm from the pixel count (page %.2f x %.2f cm; the pixel count is the page size at %d dpi rounded down), %s bytes" % (
                rec["png"], FI.fmt_thousands(wpx), FI.fmt_thousands(hpx), dpi, wpx / dpi * 2.54, hpx / dpi * 2.54, rec["width_cm"], rec["height_cm"], int(dpi),
                FI.fmt_thousands(rec["png_bytes"]))
            n_fix["png"] += 1
        elif sec == "Files" and "\\" in l:
            lines[i] = l.replace("\\", "/"); n_fix["paths"] += 1
        elif sec == "Style" and "(template widths" in l:
            lines[i] = re.sub(r"\(template widths [^)]*\)", "(IJC widths 8.3 cm single column and 17.0 cm full width, provisional, spec r9 retarget section, consequence 2)", l)
            n_fix["style"] += 1
    assert n_fix["png"] == 1 and n_fix["style"] == 1, n_fix
    out = "\n".join(lines)
    assert "\\" not in out, "backslash left in the notes"
    FI.assert_text_rules([out], "notes %s" % os.path.basename(final_path), allow_turkey=True)
    with open(final_path, "x", encoding="utf-8") as f:
        f.write(out)
    log("notes finalised from %s: %s" % (raw_path, n_fix))
    return final_path, n_fix


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study IJC figure 2: water-level components (17.0 cm)")
    ap.add_argument("--scratch", action="store_true", help="development run: every output under <SCRATCH>/fig02_ijc_dev, nothing in the workspace")
    ap.add_argument("--bootstrap", action="store_true", help="also compute the bootstrap rows of figure v6 and v7 (about 12 minutes; appended, not drawn); off by default")
    ap.add_argument("--quick", action="store_true", help="with --scratch and --bootstrap only: 60 simulated series per design and 2,000 bootstrap replicates (the bootstrap rows differ)")
    args = ap.parse_args(argv)
    if args.quick:
        if not (args.scratch and args.bootstrap):
            raise SystemExit("--quick needs --scratch and --bootstrap (development runs only)")
        global MC_NS, ARB_B
        MC_NS, ARB_B = 60, 2000
    if args.scratch:
        base = C.SCRATCH + "/fig02_ijc_dev"
        figures_dir, values_dir = base + "/figures", base + "/tables"
        for d in (figures_dir, values_dir):
            os.makedirs(d, exist_ok=True)
        log = C.logger(base + "/%s.log" % LOG_STEM)
    else:
        FI.ensure_dirs()
        figures_dir, values_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
        log = FI.logger(LOG_STEM)
    T0 = time.time()
    log("=== %s %s (%s)" % (SCRIPT, SCRIPT_VERSION, " ".join(sys.argv[1:])))
    inputs = dict(master_v4=C.OUTPUTS["OUTLETS_MASTER_V4"], series_v2=C.OUTPUTS["MOUTH_SERIES_V2"], tide_r2=C.PATHS["TIDE_R2"][0], tide_p99_v1=C.OUTPUTS["TIDE_P99"])
    FI.assert_allowed_inputs(list(inputs.values()) + [V4_VALUES, IJC_V3_VALUES, IJC_V5_VALUES, IJC_V6_VALUES, IJC_V7_VALUES, TABLE02_V4])
    k = FI.next_version(NAME, figures_dir=figures_dir)
    log("figure version v%d (first free) in %s; layout %.2f x %.2f cm; bootstrap rows %s" % (k, figures_dir, WIDTH, HEIGHT, "computed (--bootstrap)" if args.bootstrap else "not computed (default)"))

    # values: script 85 computation plus the v3 and v4 rows, with --bootstrap the v6 and v7 rows, then the v8 rows; compared with batch 1
    # v4 and figure v3, v5 and v7 (with --bootstrap also figure v6 and the whole of v7), written, read back
    df, facts, n_v4, n_v3, n_v5, n_v6, n_v7, tstat, sinfo, ainfo, vinfo = build_table(log, bootstrap=args.bootstrap)
    cmp_v4 = compare_rows(df, n_v4, V4_VALUES, 0, "batch 1 v4", log)
    cmp_v3 = compare_rows(df, n_v3, IJC_V3_VALUES, 1, "figure v3", log)
    cmp_v5 = compare_rows(df, n_v5, IJC_V5_VALUES, 2, "figure v5", log)
    cmp_v6 = compare_rows(df, n_v6, IJC_V6_VALUES, 3, "figure v6", log) if args.bootstrap else None
    n_cmp7 = (n_v6 if args.quick else n_v7) if args.bootstrap else n_v5          # --quick changes the v7 bootstrap rows: compare up to the v6 rows then
    cmp_v7 = compare_rows(df, n_cmp7, IJC_V7_VALUES, 4, "figure v7", log, prefix=True)
    cmp_sen7 = None if args.bootstrap else compare_sen_rows(df, IJC_V7_VALUES, log)
    n_boot_rows = (n_v7 - n_v5) if args.bootstrap else 0
    scope = ("figure values only: level term per water year, annual mean of the daily maximum surge, annual maximum plain tide, their OLS "
             "trend lines (slopes, fitted values at the first and last water year, change since water year 1980) and sea medians, the OLS "
             "trend of the sea median series in mm per decade with its Student t interval, standard error, p value, Kendall tau and its p value and "
             "residual statistics (figure v4 and v5, not drawn since v6), %sthe Theil-Sen slope of the sea median series in mm per decade (drawn, figure v6 to v8), "
             "the Theil-Sen slope of every station series and the 10th and 90th percentiles, range and median of the station slopes of each sea "
             "(figure v8; the percentiles drawn), the slopes over W1 (not drawn), tide p99 per set B mouth; descriptive statistics of single input series; "
             "no threshold exceedance, dependence statistic, null, copula or return period" % (
                 "the figure v6 and v7 bootstrap rows (moving-block and AR(1) residual bootstrap intervals of the Sen slope, Monte Carlo checks; not drawn), "
                 if args.bootstrap else ""))
    boot_meta = {}
    if args.bootstrap:
        boot_meta = bootstrap_meta(sinfo, ainfo)
    v8_meta = dict(method="figure v8 to v10, drawn, purely descriptive (decision of 25 September 2026): marker, the Theil-Sen slope (median of the 946 pairwise slopes) of each "
                          "sea median annual series (mm) against the water year, 44 values, water years 1980 to 2023, x 10 in mm per decade; whisker, the %s "
                          "(numpy quantile, linear interpolation) of the Theil-Sen slopes of the annual series of the individual stations of that sea "
                          "(the minimum and maximum where a sea has fewer than %d stations); no significance test, p value, interval or marker fill is drawn (the OLS "
                          "rows of figure v4 and v5 with their Student t and Mann-Kendall p values are computed and kept, not drawn; key trend_test_ols_not_drawn)" % (
                              PCT_TXT, STATION_MIN_N),
                   stations_min_for_percentiles=STATION_MIN_N, percentiles=list(STATION_PCT), any_range=vinfo["any_range"],
                   station_slope_rows=vinfo["n_station_rows"], numpy_version=np.__version__,
                   stats={kk: {k2: (list(v2) if isinstance(v2, tuple) else v2) for k2, v2 in vv.items()} for kk, vv in vinfo["stats"].items()},
                   bootstrap_rows="computed with the bootstrap flag of the script (rows of figure v6 and v7, panel not_drawn)" if args.bootstrap else
                                  "not computed (the bootstrap flag of the script off); see the values tables of figure v6 and v7")
    ols_meta = dict(method="figure v4 and v5 (not drawn since v6): scipy.stats.linregress of the sea median annual series (mm) on the water year, 44 values; "
                           "95 %% interval slope plus and minus t(0.975, %d) x standard error; two-sided p of the slope; scipy.stats.kendalltau (tau-b) "
                           "against the water year; residuals assumed independent" % tstat["dof"],
                    t_crit=round(tstat["tcrit"], 6), dof=tstat["dof"], alpha=ALPHA_TEST)
    cmp_extra = dict(compared_with_v4=dict(cmp_v4, v4_facts=FI.file_facts(V4_VALUES)),
                     compared_with_figure_v3=dict(cmp_v3, v3_facts=FI.file_facts(IJC_V3_VALUES)),
                     compared_with_figure_v5=dict(cmp_v5, v5_facts=FI.file_facts(IJC_V5_VALUES)),
                     compared_with_figure_v7=dict(cmp_v7, v7_facts=FI.file_facts(IJC_V7_VALUES)))
    if args.bootstrap:
        cmp_extra["compared_with_figure_v6"] = dict(cmp_v6, v6_facts=FI.file_facts(IJC_V6_VALUES))
    else:
        cmp_extra["sea_median_sen_compared_with_figure_v7"] = cmp_sen7
    n_before_v8 = n_v7 if args.bootstrap else n_v5
    vals_rec = FI.write_values(df[COLS], NAME, k, SCRIPT, scope, definitions(args.bootstrap), inputs=inputs, tables_dir=values_dir,
                               extra=dict(counts={k_: v for k_, v in facts.items() if k_ != "inputs"},
                                          row_counts={q: int(n) for q, n in df.groupby("quantity").size().items()},
                                          trend_test=v8_meta, trend_test_ols_not_drawn=ols_meta, **boot_meta, **cmp_extra,
                                          tide_p99_unit="m in this table; drawn in (c) in cm (value x 100), 0 to 30 cm in classes of 5 cm, 15 cm mark, the unit of tables/IJC/table02_mouths_by_sea_v4.csv",
                                          computed_by="build_values of code/85_p2_fig02_water_level_components.py (imported, not edited) for the v4 rows; "
                                                      "add_v3_rows of %s for rows %s to %s (figure v3 rows); add_v4_rows for rows %s to %s (figure v4 rows); %s"
                                                      "add_v8_rows of %s %s for the rows after row %s" % (
                                                          SCRIPT, FI.fmt_thousands(n_v4 + 1), FI.fmt_thousands(n_v3), FI.fmt_thousands(n_v3 + 1), FI.fmt_thousands(n_v5),
                                                          ("add_v6_rows and add_v7_rows (the bootstrap flag of the script) for rows %s to %s; " % (FI.fmt_thousands(n_v5 + 1), FI.fmt_thousands(n_v7)))
                                                          if args.bootstrap else "", SCRIPT, SCRIPT_VERSION, FI.fmt_thousands(n_before_v8)),
                                          periods=dict(panels_a_b="water years 1980 to 2023 (44; 1 September 1980 to 31 August 2024)",
                                                       panel_c="tide p99 over 1 January 1980 to 31 December 2024 (16,437 days)",
                                                       w1_rows="water years 1981 to 2023 (43; 1 September 1981 to 31 August 2024; 15,706 days)"),
                                          revision=REVISION, bootstrap_flag=bool(args.bootstrap),
                                          spec="design_spec_paper2_2026-09-11_r9.md: retarget section, 2.4, 2.5, 3.2, 3.3, 6; r10 (24 September 2026): 12 figures in the paper"))
    log("wrote %s (%s rows, SHA-256 %s) and %s" % (vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"]), vals_rec["sha256"][:16], vals_rec["meta"]))
    vals = pd.read_csv(vals_rec["csv"], dtype={"hyriv": str}, keep_default_na=True)          # the panels are drawn from the written table
    vals["hyriv"] = vals["hyriv"].fillna("")
    assert len(vals) == len(df)
    return _figure_and_notes(args, log, T0, k, figures_dir, inputs, vals, vals_rec, facts, n_v4, n_v3, n_v5, n_v6, n_v7, n_before_v8, n_boot_rows,
                             cmp_v4, cmp_v3, cmp_v5, cmp_v6, cmp_v7, cmp_sen7, vinfo)


def bootstrap_meta(sinfo, ainfo):
    """Values meta of the figure v6 and v7 bootstrap rows (only with --bootstrap; not drawn in figure v8)."""
    stats_rows = {kk: dict(vv, other_block_lengths={"%d" % L_: list(t_) for L_, t_ in vv["other_block_lengths"].items()},
                           p=("< 0.0001 (no replicate reached 0; bound, not 0)" if vv["p"] == 0 else vv["p"]))
                  for kk, vv in sinfo["stats"].items()}
    arb_meta = dict(method="figure v7 (not drawn in figure v8): Theil-Sen slope (median of the 946 pairwise slopes) of each sea median annual series (mm) against the water "
                           "year, 44 values, water years 1980 to 2023, x 10 in mm per decade; interval: AR(1) residual bootstrap (design kept: the water "
                           "years are fixed; the Sen line kept; residuals rebuilt as e*_1 = a centred residual drawn at random, e*_t = phi e*_(t-1) + u*_t, "
                           "u*_t drawn with replacement from the centred innovations u_t = e_t - phi e_(t-1) of the centred residuals, phi = (44 r1 + 1) / 40 "
                           "capped at 0.99 (bias correction of Kendall 1954, Biometrika 41, 403-404), r1 the lag-1 autocorrelation of the residuals from "
                           "the Sen line; the replicate slope is the Sen slope of the Sen line plus e*), percentile "
                           "interval (numpy quantile, linear) at the two-sided level calibrated by Monte Carlo (Loh 1987, J. Am. Stat. Assoc. 82, 155-162): "
                           "the 95th percentile of the covering levels |2 F(b) - 1| of the pooled calibration simulations of the eight surge and tide series "
                           "(truth the Sen line of the series, stationary Gaussian AR(1) noise with the lag-1 autocorrelation and residual standard "
                           "deviation of the series, the whole procedure repeated on each simulated series); the same level, replicates and seed rule for "
                           "all 12 series; the coverage of every series checked on independent simulations; whiskers drawn for the surge and the tide, not "
                           "for the mean-level component; marker filled where the interval excludes 0; no p value",
                    calibrated_level=ainfo["level"], calibration_series=ainfo["calibration_series"], calibration_share_covered=ainfo["calibration_share_covered"],
                    target_coverage=ainfo["target"], replicates=ARB_B, seed=ARB_SEED,
                    generator="numpy.random.default_rng([seed, stage, component index, sea index]) (PCG64); stages %s; component index 0 level_term, 1 surge, "
                              "2 tide; sea index 0 Black Sea, 1 Marmara, 2 Aegean, 3 Mediterranean" % json.dumps(ARB_STAGES),
                    monte_carlo=dict(series_per_design=MC_NS, replicates_per_series=MC_B, burn_in=MC_BURN, phi_cap=ARB_PHI_CLIP,
                                     calibration_coverage_at_0p95=ainfo["calibration_coverage95"],
                                     check_coverage_surge_tide_range=list(ainfo["check_coverage_surge_tide"]),
                                     check_coverage_surge_tide_mean=ainfo["check_coverage_surge_tide_pooled"],
                                     check_coverage_at_0p95_surge_tide_range=list(ainfo["check_coverage95_surge_tide"]),
                                     block_bootstrap_coverage_at_0p95_range=list(ainfo["cbb_coverage95"])),
                    mean_level_whiskers="not drawn: the residuals from the Sen line of the four mean-level series hold the curvature of the accelerating rise "
                                        "(lag-1 autocorrelation 0.95 to 0.98); the interval is not calibrated under a persistent linear model nor under a curved "
                                        "model (coverage rows *_arb_mc_coverage and *_arb_mc_coverage_curved); the interval stays behind the marker fill",
                    numpy_version=np.__version__, runtime_s=ainfo["runtime_s"],
                    stats={kk: {k2: (list(v2) if isinstance(v2, tuple) else v2) for k2, v2 in vv.items()} for kk, vv in ainfo["stats"].items()})
    sen_meta = dict(method="figure v6 (not drawn in figure v7): Theil-Sen slope (median of the pairwise slopes, scipy.stats.theilslopes) of each sea median annual series (mm) against the water year, "
                           "44 values, water years 1980 to 2023, x 10 in mm per decade; 95 % percentile interval (numpy quantile, linear) of a moving-block "
                           "bootstrap (Künsch 1989) of the (water year, value) pairs: each replicate joins ceil(44 / L) blocks of L consecutive pairs with start "
                           "indices drawn uniformly with replacement from the 44 - L + 1 possible starts, keeps the first 44 pairs and takes the Sen slope over "
                           "its pairs with distinct water years; the same method, block length and number of replicates for all 12 series; marker filled where "
                           "the interval excludes 0; p = 2 x the smaller share of replicates at or on either side of 0 (below 0.05 exactly where the interval "
                           "excludes 0, asserted), the inversion of the percentile interval, not a test p value; a p of 0 means that no replicate of 10,000 "
                           "reached 0 (below 0.0001); not calibrated as a 95 % interval at n = 44 (review round 4)",
                    block_length_water_years=SEN_BLOCK_LEN,
                    block_length_rule="Wilks (1997, J. Climate 10, 65-82): L = (n - L + 1)^((2/3)(1 - n'/n)), n' = n (1 - r1) / (1 + r1), n = 44, at the largest "
                                      "lag-1 autocorrelation r1 of the residuals from the Sen line over the 12 series (%s, r1 %.4f, L %.3f), rounded" % (
                                          sinfo["r1_max_series"], sinfo["r1_max"], sinfo["block_len_rule"]),
                    blocks_per_replicate=int(np.ceil(len(YEARS) / SEN_BLOCK_LEN)), block_starts=len(YEARS) - SEN_BLOCK_LEN + 1,
                    replicates=SEN_B, seed=SEN_SEED,
                    generator="numpy.random.default_rng([seed, component index, sea index, block length]) (PCG64); component index 0 level_term, 1 surge, "
                              "2 tide; sea index 0 Black Sea, 1 Marmara, 2 Aegean, 3 Mediterranean",
                    level=SEN_LEVEL, sensitivity_block_lengths=list(SEN_BLOCK_SENS),
                    fill_state_same_at_every_sensitivity_block_length=sinfo["fill_same_at_all_block_lengths"],
                    numpy_version=np.__version__, stats=stats_rows)
    return dict(trend_test_v7_not_drawn=arb_meta, trend_test_v6_not_drawn=sen_meta)


def _figure_and_notes(args, log, T0, k, figures_dir, inputs, vals, vals_rec, facts, n_v4, n_v3, n_v5, n_v6, n_v7, n_before_v8, n_boot_rows,
                      cmp_v4, cmp_v3, cmp_v5, cmp_v6, cmp_v7, cmp_sen7, vinfo):
    """Figure v8 from the written values table, the layout checks, the export and the notes (facts only; no caption)."""
    # figure
    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT)
    ax_a = FI.add_axes_cm(fig, *RECT_A)
    ax_b = FI.add_axes_cm(fig, *RECT_B)
    ax_c = FI.add_axes_cm(fig, MAP_X0, MAP_Y0, MAP_W, MAP_H)
    letter(fig, ax_a, "(a)"); letter(fig, ax_b, "(b)")
    counts_a, legs_a = draw_a(fig, ax_a, vals, log)
    drawn_b, leg_b, rec_b = draw_b_v8(fig, ax_b, vals, log)
    coast0 = MH.load_coast(log=log)
    coast, corner = close_corner(coast0, log)
    counts_c, boxes = draw_c(fig, ax_c, vals, coast, log)
    letter(fig, ax_c, "(c)")
    mouths = vals[(vals.panel == "c")][["lon", "lat"]].to_numpy(float)
    labels = FI.place_sea_labels(fig, ax_c, coast, avoid=mouths, log=log)
    assert labels["Marmara"].get("placed") and labels["Marmara"]["text"] == "Sea of Marmara", "Sea of Marmara not written in full: %r" % labels["Marmara"]
    assert all(v.get("placed") for v in labels.values()), "a sea label was not placed: %s" % labels
    spine_gaps = keep_labels_off_spines(fig, ax_c, labels, coast, mouths, log)
    leader = marmara_leader(fig, ax_c, labels, coast, mouths, log)
    line_cvd = F85.thin_line_cvd(log)
    cmap_de, class_l = cmap_sea_distance(vals, log)
    raster = FI.rasterise_dense(ax_c)
    FI.outer_frame(fig)
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = F85.assert_no_text_overlap(fig, [ax_a, ax_b], log)
    lay_a = F85.chart_layout_check(fig, ax_a, legs_a, "a", log)
    lay_b = F85.chart_layout_check(fig, ax_b, [leg_b], "b", log)                  # v8: one key (v7: key and the mean-level text)
    geo_b = b_geometry_v8(fig, ax_b, drawn_b, log)
    ylab_b = ylabel_extent(fig, ax_b, log)
    prox_a = median_proximity(fig, ax_a, vals, log)
    margins = letter_margins(fig, [ax_a, ax_b, ax_c], log)
    ovl, marker_d_mm = marker_overlaps(fig, ax_c, vals, log)
    checks = MH.check_layout(fig, ax_c, boxes, coast, log=log)
    MH.assert_layout_ok(checks)
    checks["sea_labels"] = labels
    rec = FI.save_figure(fig, NAME, figures_dir=figures_dir, log=log, expect_width_cm=WIDTH, metadata=dict(Author="Anonymous"))
    assert rec["version"] == k, (rec["version"], k)
    for key_ in ("png", "pdf", "notes"):
        rec[key_] = rec[key_].replace("\\", "/")
    vis_a = median_visibility(rec["png"], fig, ax_a, log)
    plt.close(fig)

    # notes: facts only (the caption is the author's text)
    fnum = F85.fnum
    fmt = FI.fmt_thousands
    med_a = vals[vals.quantity == "level_term_sea_median"]
    y0, y1 = int(YEARS[0]), int(YEARS[-1])

    def one(q, sea=None, st=None, wy=-1):
        g = vals[(vals.quantity == q) & (vals.water_year == wy)]
        g = g[g.sea_r2 == sea] if sea is not None else g
        g = g[g.p1_station == st] if st is not None else g
        assert len(g) == 1, (q, sea, st, wy, len(g))
        return g.iloc[0]

    def med_at(s, wy):
        return 1000.0 * float(med_a[(med_a.sea_r2 == s) & (med_a.water_year == wy)].value.iloc[0])

    comp_name = dict(level_term="mean-level component", surge="mean daily max surge", tide="annual max tide")
    comp_short = dict(level_term="mean-level", surge="surge", tide="tide")

    def b_line_v8(q):
        out = []
        for s in FI.SEA_ORDER:
            d_ = [d for d in drawn_b if d["component"] == q and d["sea"] == s]
            assert len(d_) == 1
            d_ = d_[0]
            assert abs(d_["trend"] - one(q + "_sea_median_sen_decade", s).value) < 1e-12
            out.append("%s %s [%s, %s; range %s to %s; median %s] (%d stations)" % (
                FI.sea_display(s), fnum(d_["trend"], 2), fnum(one(q + "_station_sen_p10", s).value, 2), fnum(one(q + "_station_sen_p90", s).value, 2),
                fnum(one(q + "_station_sen_min", s).value, 2), fnum(one(q + "_station_sen_max", s).value, 2), fnum(one(q + "_station_sen_median", s).value, 2),
                d_["n_stations"]))
        return "; ".join(out)

    def outside_list():
        out = []
        for d in drawn_b:
            if d["lo"] <= d["trend"] <= d["hi"]:
                continue
            mn, mx = float(one(d["component"] + "_station_sen_min", d["sea"]).value), float(one(d["component"] + "_station_sen_max", d["sea"]).value)
            out.append("%s %s %s against %s to %s (%s the station range %s to %s)" % (
                comp_name[d["component"]], FI.sea_display(d["sea"]), fnum(d["trend"], 3), fnum(d["lo"], 3), fnum(d["hi"], 3),
                "inside" if mn <= d["trend"] <= mx else "also outside", fnum(mn, 3), fnum(mx, 3)))
        return "; ".join(out) if out else "none"

    def end_list(status):
        a_ = ["%s %s %s %s" % (comp_short[w["component"]], FI.sea_display(w["sea"]), e, "0.00" if abs(w[e]["offset_mm"]) < 0.005 else "%+.2f" % w[e]["offset_mm"])
              for w in geo_b["whiskers"] for e in ("lower", "upper")
              if w[e]["status"] == status]
        return "; ".join(a_) if a_ else "none"

    def n_ends(n_):
        return "%d end%s" % (n_, "" if n_ == 1 else "s")

    def dot_list():
        a_ = ["%s %s %.2f mm" % (comp_short[w["component"]], FI.sea_display(w["sea"]), w["length_mm"]) for w in geo_b["whiskers"] if w["dot"]]
        return "; ".join(a_) if a_ else "none"

    def w1_line(q):
        return "; ".join("%s %s and %s" % (FI.sea_display(s), fnum(one(q + "_sea_median_slope_w1", s).value, 3), fnum(one(q + "_station_slope_median_w1", s).value, 3)) for s in FI.SEA_ORDER)

    c = vals[(vals.panel == "c") & (vals.quantity == "tide_p99")]
    p99 = c.value.dropna()
    n_b = {q: {FI.sea_display(s): d["n_stations"] for d in drawn_b for s in [d["sea"]] if d["component"] == q} for q, _ in B_COMPONENTS}
    for q, _ in B_COMPONENTS:                     # the station count of each whisker equals the n of the sea median series (and of the v4 OLS rows)
        for s in FI.SEA_ORDER:
            assert n_b[q][FI.sea_display(s)] == int(one(q + "_sea_median_trend_decade", s).n) == int(one(q + "_sea_median_sen_decade", s).n), (q, s)
    ch_all = {q: vals[(vals.quantity == q + "_trend_change") & (vals.water_year == y1)].value for q, _ in B_COMPONENTS}
    n_lt5 = [d for d in drawn_b if d["n_stations"] < STATION_MIN_N]
    n_out = sum(1 for d in drawn_b if not (d["lo"] <= d["trend"] <= d["hi"]))
    # v10: the band of (b) without data (between the highest surge or tide value and the lowest mean-level value, markers and percentiles)
    band_lo = max(max(d["hi"], d["trend"]) for d in drawn_b if d["component"] != "level_term")
    band_hi = min(min(d["lo"], d["trend"]) for d in drawn_b if d["component"] == "level_term")
    # v10: stations outside each whisker (station slope below the lower or above the upper whisker end), from the drawn rows
    st_out = []
    for d in drawn_b:
        sl = vals[(vals.quantity == d["component"] + "_station_sen_decade") & (vals.sea_r2 == d["sea"])].value.to_numpy(float)
        assert len(sl) == d["n_stations"], (d["component"], d["sea"], len(sl))
        n_below, n_above = int((sl < d["lo"]).sum()), int((sl > d["hi"]).sum())
        st_out.append(dict(component=d["component"], sea=d["sea"], n=len(sl), below=n_below, above=n_above))
    # v10: print-size reading of (b): whiskers wholly inside the ring outer radius (both drawn tips within it), dots, and the spread in
    # mm per decade below which a whisker reads as a dot
    r_out_mm = geo_b["ring_outer_radius_mm"]
    w_inside = [w for w in geo_b["whiskers"] if w["lower"]["status"] != "beyond the ring" and w["upper"]["status"] != "beyond the ring"]
    w_beyond = [w for w in geo_b["whiskers"] if w not in w_inside]
    dot_decade = B_DOT_MM / geo_b["mm_per_unit_y"]
    inside_decade = r_out_mm / geo_b["mm_per_unit_y"]
    # v10: markers outside their whisker at print: distance on the page from the ring centre to the nearer whisker end, against the
    # round-end extension (a distance below it means that the drawn whisker reaches over the centre)
    gap_out = [min(abs(w["lower"]["offset_mm"]), abs(w["upper"]["offset_mm"])) for w in geo_b["whiskers"] if not w["marker_inside"]]
    out_print_txt = ("" if not gap_out else
                     "; on the page the ring centre lies %.2f mm or less from the nearer whisker end, %s the %.2f mm by which the round end reaches beyond it, so "
                     "the drawn whisker %s over the ring centre in %s" % (
                         max(gap_out), "within" if max(gap_out) < geo_b["end_extension_mm"] else "beyond", geo_b["end_extension_mm"],
                         "reaches" if max(gap_out) < geo_b["end_extension_mm"] else "does not reach", "both" if len(gap_out) == 2 else "each"))
    above = c[c.value >= THRESHOLD_M]
    near = c[(c.value - THRESHOLD_M).abs() <= 0.02]
    # (c) shows set B; Table 2 v4 counts set A: both counts recomputed from tables/p2_tide_p99_v1.csv and compared
    tp = pd.read_csv(inputs["tide_p99_v1"])
    tp = tp[tp.row_type == "mouth"]
    cnt = {nm: {s_: int(((g_.sea_r2 == s_) & (g_.tide_p99_m >= THRESHOLD_M)).sum()) for s_ in FI.SEA_ORDER} for nm, g_ in (("A", tp[tp.set_a_pre_g1 == 1]), ("B", tp[tp.set_b == 1]))}
    nA, nB = int((tp.set_a_pre_g1 == 1).sum()), int((tp.set_b == 1).sum())
    b_not_a = tp[(tp.set_b == 1) & (tp.set_a_pre_g1 != 1)]
    a_not_b = tp[(tp.set_a_pre_g1 == 1) & (tp.set_b != 1)]
    assert int((b_not_a.tide_p99_m >= THRESHOLD_M).sum()) - int((a_not_b.tide_p99_m >= THRESHOLD_M).sum()) == sum(cnt["B"].values()) - sum(cnt["A"].values())
    assert sum(cnt["B"].values()) == len(above) and nB == len(c), ("set B count differs from (c)", cnt["B"], len(above))
    t2 = pd.read_csv(TABLE02_V4)
    t2r = t2[t2.key == "n_tide_ge_0p15"]
    assert len(t2r) == 1, "Table 2 v4 row n_tide_ge_0p15 not found"
    t2v = {s_: int(t2r[FI.sea_display(s_)].iloc[0]) for s_ in FI.SEA_ORDER}
    assert t2v == cnt["A"] and int(t2r["All seas"].iloc[0]) == sum(cnt["A"].values()), ("Table 2 v4 set A count differs", t2v, cnt["A"])
    log("(c) set B count at or above %d cm %s (total %d of %d mouths); set A %s (total %d of %d), equal to Table 2 v4 %s" % (
        THRESHOLD_CM, cnt["B"], sum(cnt["B"].values()), nB, cnt["A"], sum(cnt["A"].values()), nA, t2v))
    if args.bootstrap:
        rows_txt = ("the %s rows of figure v6 are unchanged (compared row by row, values identical; panel column changed in %s rows); the first %s rows of the figure v7 "
                    "values table (%s rows in all) are unchanged (compared row by row, values identical; panel column changed in %s rows, the AR(1) bootstrap rows of "
                    "(b) now not drawn); the %s bootstrap rows of figure v6 and v7 (the bootstrap flag of the script) follow the figure v5 rows, panel not_drawn" % (
                        fmt(cmp_v6["rows"]), fmt(cmp_v6["panel_remapped_rows"]), fmt(cmp_v7["rows"]), fmt(cmp_v7["rows_in_table"]), fmt(cmp_v7["panel_remapped_rows"]),
                        fmt(n_boot_rows)))
    else:
        rows_txt = ("the first %s rows of the figure v7 values table (%s rows in all) are unchanged (compared row by row, values identical; panel column changed in %s "
                    "rows); the 12 Theil-Sen slopes of the sea median series equal the figure v7 rows (values, n and panel identical); the bootstrap rows of figure v6 "
                    "and v7 are not in this table (the bootstrap flag of the script, off in this run; they stay in the values tables of figure v6 and v7)" % (
                        fmt(cmp_v7["rows"]), fmt(cmp_v7["rows_in_table"]), fmt(cmp_v7["panel_remapped_rows"])))
    drawn = [
        "layout at 17.0 cm: (a) top left, (b) top right (one boxed axes), (c) the map across the full width below; the numbers of "
        "fig02_water_level_components_v4 are unchanged (values table compared row by row: %s rows, keys and values identical to the 6 written decimals; the panel column of %s rows "
        "records their changed role); the %s rows of figure v3 are unchanged (compared row by row, values identical; panel column changed in %s rows); the %s rows of "
        "figure v5 are unchanged (compared row by row, values identical; panel column changed in %s rows, the OLS rows of (b) not drawn); %s; figure v4 added %s rows "
        "and figure v8 adds %s rows (the Theil-Sen slope of every station series, the 10th and 90th percentiles, range and median of the station slopes of each sea and "
        "component%s)" % (
            fmt(cmp_v4["rows"]), fmt(cmp_v4["panel_remapped_rows"]), fmt(cmp_v3["rows"]), fmt(cmp_v3["panel_remapped_rows"]), fmt(cmp_v5["rows"]),
            fmt(cmp_v5["panel_remapped_rows"]), rows_txt, fmt(n_v5 - n_v3), fmt(len(vals) - n_before_v8),
            "" if args.bootstrap else ", the Theil-Sen slope of each sea median series"),
        "periods: (a) and (b) water years %d to %d (44 water years, 1 September 1980 to 31 August 2024; the level_years of series v2); (c) tide p99 over 1 January 1980 to "
        "31 December 2024 (16,437 days, calendar years 1980 to 2024); W1 of spec 2.5 (water years 1981 to 2023, 15,706 days) is not the drawn period, and the slopes over W1 are "
        "rows of the values table (panel not_drawn)" % (y0, y1),
        "(a) mean-level component (the level term L_y of spec 3.2) in mm (values table in m, drawn x 1,000) per water year %d to %d at the P1 station of the set B mouths: %d thin "
        "lines (one per distinct station with a tide series) in the sea colour and the median over the stations of each sea in bold; L_y is L_p1_plain_m of series v2, the median "
        "over the screened days of the water year of twl_dmax minus surge_dmax minus the plain tide (tide_dmax_utide_plain minus coef_mean); zero is the zero of the GTSM water "
        "levels (no datum shift applied); y label Mean-level component (mm), axis %d to %d mm, ticks every 50 mm; x ticks every 10 water years" % (
            y0, y1, counts_a["station_lines"], A_YLIM_MM[0], A_YLIM_MM[1]),
        "(a) bold medians drawn in the order %s (dark first, light last) with a %.2f pt white casing on each side; on the PNG, water-year columns (of %d) with a solid run of at "
        "least 4 px within 12 of the pure sea colour: %s" % (", ".join(FI.sea_display(s) for s in A_MEDIAN_ORDER), MEDIAN_CASING_PT, len(YEARS),
                                                              ", ".join("%s %d" % kv for kv in vis_a.items()))
        + "; water years in which two medians lie closer than one bold line width (%.2f mm of the axis), so that the lower line is covered: %s" % (
            prox_a["line_width_axis_mm"], ", ".join("%s %d" % kv for kv in prox_a["pairs"].items() if kv[1])),
        "(a) keys in square frames (edge %s, %.1f pt, opaque white): the four sea colours in the upper left, right of the panel letter; line weights (thin grey at %.2f pt and "
        "%.0f %% opacity: Station; bold grey at %.1f pt: Sea median) in the lower right; the sea colours are used in (b) too" % (KEY_EDGE, KEY_LW, LW_STATION, 100 * ALPHA_STATION, LW_MEDIAN),
        "(a) sea medians at water years %d and %d and their difference (mm): " % (y0, y1) + "; ".join("%s %s to %s, %s (%d stations)" % (
            FI.sea_display(s), fnum(med_at(s, y0), 1), fnum(med_at(s, y1), 1), fnum(med_at(s, y1) - med_at(s, y0), 1),
            int(med_a[(med_a.sea_r2 == s) & (med_a.water_year == y0)].n.iloc[0])) for s in FI.SEA_ORDER),
        "(b) dot and whisker chart on one axes, y label %s, %d to %d, ticks every 5 from %d, light grey line at 0; x groups Mean-level component (the series of (a)), Mean "
        "daily max surge (the annual mean over the screened days of the daily maximum surge S_p1) and Annual max tide (the annual maximum of the plain tide), each written in "
        "two lines at %.1f pt and drawn line by line so that the three labels share their baselines (first baseline %.2f pt below the axes, line step %.2f pt); in each group "
        "the four seas side by side at %s from the group centre (group spacing 1), in the order Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea; marker: the "
        "Theil-Sen slope x 10 of the sea median annual series (median over the stations of the sea per water year) over water years %d to %d (44 values), every marker the "
        "same ring (circle %.1f pt, white face, %.1f pt edge in the sea colour; no filled or open distinction); whisker: the %s of the station Theil-Sen slopes of that sea, "
        "%.1f pt in the sea colour, %s ends (the drawn line reaches %.2f mm on the page, %.2f mm per decade, beyond each percentile; figure v8: butt ends), no caps, drawn "
        "over the ring so that a spread shorter than the ring radius shows on its white face and a spread shorter than the line width as a dot; key (square frame, upper "
        "right, grey, no title, frame from %.1f to %.1f mm per decade on the y axis and from x %.2f to %.2f with the group centres at 0, 1 and 2, so over the surge "
        "and tide groups and %s the band without data from %.2f to %.2f mm per decade between the highest surge or tide value and the lowest mean-level value): %s (%s) "
        "and %s (%s, bar %.0f pt long, the ring as in "
        "the first entry; figure v8 and v9: the bar alone); %d markers and %d whiskers; no significance test, p value, interval or marker fill is drawn (the OLS t-test p "
        "values and 95 %% intervals and the Mann-Kendall p values of figure v4 and v5 are still computed in the default run and kept in the values table, panel "
        "not_drawn; figure v7: AR(1) bootstrap intervals, fill where the interval excluded 0, text Interval not drawn); the station OLS slopes and the OLS trends of "
        "figure v5 are not drawn (values table, panel not_drawn)" % (
            B_YLABEL_V8, B_YLIM[0], B_YLIM[1], B_YTICKS[0], FI.FS_BASE, abs(rec_b["group_labels"]["first_baseline_pt"]), rec_b["group_labels"]["line_step_pt"],
            ", ".join("%+.1f" % o for o in B_SEA_OFFSETS), y0, y1, B_MS, B_MEW_OPEN,
            "10th to 90th percentile" if not n_lt5 else "10th to 90th percentile (the full station range where a sea has fewer than %d stations)" % STATION_MIN_N,
            B_ELW, B_WHISKER_CAP, geo_b["end_extension_mm"], geo_b["end_extension_mm"] / geo_b["mm_per_unit_y"],
            rec_b["key_span"]["y_low"], rec_b["key_span"]["y_high"], rec_b["key_span"]["x_left"], rec_b["key_span"]["x_right"],
            "above" if rec_b["key_span"]["y_low"] >= band_hi else ("inside" if rec_b["key_span"]["y_high"] <= band_hi else "partly inside"), band_lo, band_hi,
            rec_b["key"][0], rec_b["key_glyphs"][0], rec_b["key"][1].replace("\n", " "), rec_b["key_glyphs"][1],
            B_KEY_WHISKER_PT, len(drawn_b), len(drawn_b)),
        "(b) method: The marker is the Theil-Sen slope (median of the 946 pairwise slopes) of the sea median annual series over water years %d to %d, x 10 in mm per decade, "
        "the same number as in figure v6 and v7. The whisker spans the %s (numpy quantile, linear interpolation) of the Theil-Sen slopes of the annual series "
        "of the individual stations of that sea over the same water years, a description of the spread of the station trends rather than an interval of the sea median "
        "slope, and no significance test or p value is drawn." % (y0, y1, PCT_TXT),
        "(b) stations per sea behind each marker and whisker (the sea median series is the median over the same stations in each water year): " + "; ".join(
            "%s %s" % (comp_name[q], ", ".join("%s %d" % (FI.sea_display(s), n_b[q][FI.sea_display(s)]) for s in FI.SEA_ORDER)) for q, _ in B_COMPONENTS)
        + "; the Sea of Marmara has %d surge stations and %d for the mean-level component and the tide (the extra surge station is 27606 of İzmit 20597551: distant pairing, "
          "outside set A, outside the tide cache, so without level term and tide); %s" % (
              n_b["surge"]["Sea of Marmara"], n_b["level_term"]["Sea of Marmara"],
              "every sea has at least %d stations in every group, so every whisker is the 10th to 90th percentile (none is a full station range)" % STATION_MIN_N if not n_lt5 else
              "fewer than %d stations, whisker the full station range: %s" % (STATION_MIN_N, "; ".join("%s %s (%d)" % (comp_name[d["component"]], FI.sea_display(d["sea"]), d["n_stations"]) for d in n_lt5))),
        "(b) mean-level component, sea median Theil-Sen slope [station 10th and 90th percentile; station range; station median] in mm per decade: %s" % b_line_v8("level_term"),
        "(b) mean daily max surge, sea median Theil-Sen slope [station 10th and 90th percentile; station range; station median] in mm per decade: %s" % b_line_v8("surge"),
        "(b) annual max tide, sea median Theil-Sen slope [station 10th and 90th percentile; station range; station median] in mm per decade: %s" % b_line_v8("tide"),
        "(b) the Theil-Sen slope of the sea median series is not the median of the station slopes (the median over the stations is taken in each water year first); "
        "markers outside their whisker (%d of %d; mm per decade to 3 decimals): %s%s" % (n_out, len(drawn_b), outside_list(), out_print_txt),
        "(b) stations outside their whisker (station Theil-Sen slope below the 10th or above the 90th percentile; with 5 stations numpy linear interpolation places "
        "the 10th percentile between the lowest two and the 90th between the highest two station slopes, so 2 of the 5 lie outside): " + "; ".join("%s %s %d of %d (%d below, %d above)" % (comp_short[o["component"]], FI.sea_display(o["sea"]), o["below"] + o["above"], o["n"],
                                                                               o["below"], o["above"]) for o in st_out),
        "(b) reading at print size: whiskers wholly inside the outer radius of their ring (%.2f mm, %.2f mm per decade; both drawn tips within it): %d of %d; reaching "
        "beyond the ring: %d (%s); a whisker shorter than %.1f mm on the page, a station spread below %.2f mm per decade, reads as a dot at the ring centre (%d: %s); "
        "the key glyph of the whisker is the ring with the bar over it" % (
            r_out_mm, inside_decade, len(w_inside), len(geo_b["whiskers"]), len(w_beyond),
            "; ".join("%s %s" % (comp_short[w["component"]], FI.sea_display(w["sea"])) for w in w_beyond) or "none",
            B_DOT_MM, dot_decade, geo_b["dots"], dot_list()),
        "(b) printed scale %.3f mm on the page per 1 mm per decade; ring outer radius %.2f mm, inner radius (white face) %.2f mm; gap between neighbouring rings of a group "
        "%.2f mm; whisker %.2f mm wide, %s ends; whisker ends by the signed offset of the percentile from the marker centre (mm on the page), classed by the drawn tip "
        "(the offset plus %.2f mm outward): beyond the ring (%s): %s; on the ring stroke, "
        "where the end merges with the ring (%s): %s; on the white face (%s): %s; whiskers shorter than %.1f mm on the page, which read as a dot (round ends) at "
        "print (%d): %s" % (
            geo_b["mm_per_unit_y"], geo_b["ring_outer_radius_mm"], geo_b["ring_inner_radius_mm"], geo_b["marker_gap_mm"], geo_b["whisker_width_mm"],
            B_WHISKER_CAP, geo_b["end_extension_mm"], n_ends(geo_b["end_counts"]["beyond the ring"]), end_list("beyond the ring"), n_ends(geo_b["end_counts"]["on the ring stroke"]), end_list("on the ring stroke"),
            n_ends(geo_b["end_counts"]["on the white face"]), end_list("on the white face"), B_DOT_MM, geo_b["dots"], dot_list()),
        "(b) y label %s: %.2f mm long on the page against the axes height of %.2f mm (%.2f mm below the top edge of the figure)" % (
            B_YLABEL_V8, ylab_b["label_mm"], ylab_b["axes_mm"], ylab_b["top_gap_mm"]),
        "not drawn: the OLS slope of figure v5 x 4.3 is the change of the figure v3 bold lines at water year %d (mm; mean-level component %s); the drawn Theil-Sen slope x 4.3 "
        "is a straight-line rate as well and differs from the %d to %d differences of the sea medians in (a)" % (
            y1, ", ".join("%s %s" % (FI.sea_display(s), fnum(one("level_term_trend_change_sea_median", s, wy=y1).value, 2)) for s in FI.SEA_ORDER), y0, y1),
        "not drawn, recorded in the values table (panel not_drawn): medians over the stations of the station OLS slopes (least squares, numpy polyfit, rows of batch 1 v4; not the "
        "Theil-Sen slopes of (b), whose station medians are in the three (b) lines above in mm per decade) over water years %d to %d, in mm per year (x 10 for mm per "
        "decade), surge " % (y0, y1) + "; ".join(
            "%s %s (%d)" % (FI.sea_display(s), fnum(one("surge_station_slope_median", s).value, 3), int(one("surge_station_slope_median", s).n)) for s in FI.SEA_ORDER)
        + "; tide " + "; ".join("%s %s (%d)" % (FI.sea_display(s), fnum(one("tide_station_slope_median", s).value, 3), int(one("tide_station_slope_median", s).n)) for s in FI.SEA_ORDER)
        + "; mean-level component (level term) " + "; ".join("%s %s (%d)" % (FI.sea_display(s), fnum(one("level_term_slope_median", s).value, 3), int(one("level_term_slope_median", s).n)) for s in FI.SEA_ORDER)
        + "; station OLS trend changes at water year %d (mm, the thin lines of figure v3): mean-level component %s to %s, surge %s to %s, tide %s to %s" % (
            y1, fnum(ch_all["level_term"].min(), 2), fnum(ch_all["level_term"].max(), 2), fnum(ch_all["surge"].min(), 2), fnum(ch_all["surge"].max(), 2),
            fnum(ch_all["tide"].min(), 2), fnum(ch_all["tide"].max(), 2)),
        "not drawn, OLS slopes over W1 (least squares, not the Theil-Sen slopes of (b); water years 1981 to 2023; sea: OLS slope of the sea median series and median of "
        "the station OLS slopes, in mm per year, x 10 for mm per decade): mean-level component %s; "
        "mean daily max surge %s; annual max tide %s" % (w1_line("level_term"), w1_line("surge"), w1_line("tide")),
    ] + ([
        "not drawn, the bootstrap flag of the script: the %s bootstrap rows of figure v6 and v7 (moving-block and AR(1) residual bootstrap intervals of the sea median Sen slope, Monte Carlo "
        "checks, Sen (1968) interval under independence) recomputed and kept after the figure v5 rows (panel not_drawn; values meta keys trend_test_v6_not_drawn and "
        "trend_test_v7_not_drawn), compared row by row with the values tables of figure v6 and v7" % fmt(n_boot_rows)] if args.bootstrap else []) + [
        "(c) tide p99 in cm (values table in m, drawn x 100; the unit of Table 2, table02_mouths_by_sea_v4) of tables/p2_tide_p99_v1.csv (1 January 1980 to 31 December 2024) "
        "at the P1 station of every set B mouth, drawn at the mouth position as a circle (%.0f pt squared) with a black edge, filled by class: six classes of 5 cm from 0 to 30 cm "
        "(lower edge included), grey levels sampled from the Scientific colour map %s at %s (CIELAB L* %s; steps %s, the largest across 15 cm); %d filled mouths (%s to %s cm); "
        "mouths per class %s; %d mouths at or above %d cm (0.15 m, H4a threshold), %d mouths within 2 cm of it; %d mouth without a tide series (İzmit 20597551, P1 station "
        "27606 outside the tide cache) as a white circle with a black cross" % (
            MARKER_S, CMAP_TIDE, ", ".join("%g" % f for f in TIDE_FRACS), ", ".join("%.1f" % v for v in class_l["lstar"]), ", ".join("%.1f" % v for v in class_l["steps"]),
            counts_c["mouths_coloured"], fnum(M_TO_CM * p99.min(), 2), fnum(M_TO_CM * p99.max(), 2), "; ".join("%s: %d" % kv for kv in counts_c["class_counts"].items()),
            len(above), THRESHOLD_CM, len(near), counts_c["mouths_no_tide"]),
        "(c) colour bar in the Syrian and Iraqi strip (%.2f to %.2f° E, bar %.2f to %.2f° N, 0.04 degrees higher than in figure v3 to v6), %d classes, label Tide, 99th "
        "percentile (cm) above, tick labels at every class edge (%s cm), the %d cm threshold as a black line with a white edge through the bar and a bold tick label; key of the "
        "no-tide marker (No tide series) in the Georgian zone north of the border; key frames to the map spines (mm, left, right, bottom, top): %s (at least %.1f mm, asserted; "
        "figure v6: colour bar frame 0.96 mm from the bottom spine)" % (
            CBAR_LON[0], CBAR_LON[1], CBAR_LAT[0], CBAR_LAT[1], len(TIDE_EDGES) - 1, ", ".join("%d" % v for v in CBAR_TICKS), THRESHOLD_CM,
            "; ".join("%s %s" % (k_.replace("_", " "), ", ".join(fnum(v_[s_], 2) for s_ in ("left", "right", "bottom", "top"))) for k_, v_ in counts_c["key_spine_gaps_mm"].items()),
            KEY_SPINE_GAP_MM),
        "(c) mouth set: (c) shows the %d set B mouths, %d of them at or above %d cm (%s); Table 2 v4 (tables/IJC/table02_mouths_by_sea_v4.csv, row Mouths at or above 15 cm) "
        "counts the %d set A mouths, %d at or above %d cm (%s); both counts recomputed here from tables/p2_tide_p99_v1.csv (set_b and set_a_pre_g1), the set A count equal to "
        "Table 2 v4 (asserted); set B holds %d mouths outside set A (%d set A mouths are outside set B), %d of them at or above %d cm: %s" % (
            nB, sum(cnt["B"].values()), THRESHOLD_CM, ", ".join("%s %d" % (FI.sea_display(s_), v_) for s_, v_ in cnt["B"].items()),
            nA, sum(cnt["A"].values()), THRESHOLD_CM, ", ".join("%s %d" % (FI.sea_display(s_), v_) for s_, v_ in cnt["A"].items()),
            len(b_not_a), len(a_not_b), int((b_not_a.tide_p99_m >= THRESHOLD_M).sum()), THRESHOLD_CM,
            "; ".join("%d (%s, %s)" % (int(r_.hyriv), FI.sea_display(r_.sea_r2), "no tide series" if pd.isna(r_.tide_p99_m) else fnum(M_TO_CM * r_.tide_p99_m, 2) + " cm")
                      for r_ in b_not_a.itertuples())),
        "(c) marker colours against the four sea colours (CIEDE2000 minimum over the 62 filled mouths): %s" % ", ".join("%s %.2f" % (k_, v) for k_, v in cmap_de.items()),
        "(c) values drawn (hyriv: tide p99 cm, the values table value x 100): " + "; ".join("%s: %s" % (r.hyriv, fnum(M_TO_CM * r.value, 2) if pd.notna(r.value) else "none") for r in c.itertuples()),
        "(c) overlapping mouth markers (centres closer than one marker diameter, %.2f mm on the page): %d pairs, %d of them less than a quarter diameter apart; every pair in "
        "one class: %s; pairs (hyriv and hyriv: distance mm, values cm, same P1 station): %s" % (
            marker_d_mm, len(ovl), sum(1 for o in ovl if o["dist_mm"] < 0.25 * marker_d_mm), all(o["same_class"] is not False for o in ovl),
            "; ".join("%s and %s: %.2f, %s and %s%s" % (o["a"], o["b"], o["dist_mm"], "none" if o["va"] is None else fnum(M_TO_CM * o["va"], 2), "none" if o["vb"] is None else fnum(M_TO_CM * o["vb"], 2),
                                                      ", same station" if o["same_station"] else "") for o in ovl)),
        "(c) basemap: sea face, EMODnet land mask raster at the print resolution (rasterised in the PDF; Bosphorus and Dardanelles open on the exported raster), vector coastline, no "
        "border line, ticks in the form 30° E every 2° and 40° N every 1°; sea names placed by p2_map_helpers.place_sea_labels at 7.0 pt: " + "; ".join(
            "%s %s" % (v["text"], "on land beside the sea" if v.get("on_land") else "in the sea") for v in labels.values())
        + "; the Sea of Marmara label has a 0.5 pt leader in the sea text colour to %.2f° E %.2f° N in the Sea of Marmara; every sea label at least %.1f mm from the map spines "
          "(smallest gap %.2f mm)" % (MARMARA_LEADER_END[0], MARMARA_LEADER_END[1], LABEL_GAP_MM, min(v["min_gap_mm"] for v in spine_gaps.values())),
        "(c) Rioni delta corner of Georgia (%.2f to %.2f° E, %.2f to %.2f° N; outside Türkiye, no mouth of set B): the land mask closed with a disk of %d mask pixels and its holes "
        "filled (%s mask pixels set to land), coast segments rebuilt with the batch 1 pipeline (%d segments before, %d after); outside the box no coast vertex moves by more than "
        "%.4f degrees (the whole box tested; vertices in the box %d before and %d after, closed segments in the box %d and %d; the same counts as the lower-left test of "
        "figure v3: %s); the cache file is not changed" % (CORNER_BOX[0], CORNER_BOX[2], CORNER_BOX[1], CORNER_BOX[3], CORNER_CLOSE_PX, fmt(corner["mask_px_set_to_land"]),
                                                            corner["segments_before"], corner["segments_after"], corner["max_shift_outside_box_deg"],
                                                            corner["vertices_in_box_before"], corner["vertices_in_box_after"], corner["segments_inside_box_before"],
                                                            corner["segments_inside_box_after"], "yes" if all(corner[k_] == v for k_, v in V3_CORNER.items()) else "no"),
    ]
    counts = dict(set_b_mouths=facts["set_b_mouths"], distinct_p1_stations=facts["distinct_p1_stations"], stations_with_level_term=facts["stations_with_level_term"],
                  stations_with_surge=facts["stations_with_surge"], stations_with_tide=facts["stations_with_tide"], water_years=facts["n_years"],
                  lines_a_station=counts_a["station_lines"], markers_b=len(drawn_b),
                  mouths_filled_c=counts_c["mouths_coloured"], mouths_no_tide_c=counts_c["mouths_no_tide"], mouths_at_or_above_threshold_c=len(above),
                  marker_overlap_pairs_c=len(ovl), coast_segments=counts_c["coast_segments"], coast_vertices=counts_c["coast_vertices"],
                  values_rows=vals_rec["n_rows"], values_rows_v4=n_v4, values_rows_figure_v3=n_v3, values_rows_figure_v5=n_v5, values_rows_bootstrap=n_boot_rows,
                  values_rows_figure_v8_added=len(vals) - n_before_v8, whiskers_b=len(drawn_b), whiskers_b_station_range=len(n_lt5),
                  station_slopes_b=vinfo["n_station_rows"], markers_b_outside_whisker=n_out,
                  mouths_set_a_at_or_above_15cm=sum(cnt["A"].values()), mouths_set_b_at_or_above_15cm=sum(cnt["B"].values()))
    for s in FI.SEA_ORDER:
        counts["stations_%s" % s.replace(" ", "_").lower()] = facts["stations_by_sea"][s]
        counts["set_b_mouths_%s" % s.replace(" ", "_").lower()] = facts["set_b_by_sea"][s]
    lr = counts_c["land_raster"]
    ex_chk = rec["ijc_checks"]
    extra = dict(
        widths_ijc_cm="8.3 single column and 17.0 full width (provisional, spec r9 retarget section, consequence 2); the 12.0 cm intermediate width of code/p2_figstyle_ijc.py has no source in spec r9 and is not used here",
        widths_status="provisional pending the author: 8.3 cm single column and 17.0 cm full width (design_spec_paper2_2026-09-11_r9.md, section Layout revision, consequence 2)",
        max_height_cm="22.0 is the house limit of code/p2_figstyle_ijc.py (no IJC source cited); this figure is %.2f cm high" % rec["height_cm"],
        ijc_file_checks="at export, PNG and PDF only (p2_figstyle_ijc.save_figure, run before this notes file existed): %d fail, %d warn, %d pass, %d info; the folder check of "
                        "code/88_p2_ijc_fig_checks.py adds the rows of this notes file and counts differently" % (ex_chk["fail"], ex_chk["warn"], ex_chk["pass"], ex_chk["info"]),
        panel_a_layout=json.dumps(lay_a), panel_b_layout=json.dumps(lay_b), chart_text_overlaps=json.dumps(overlap), frame_clearance=json.dumps(frame),
        letter_boxes_mm=json.dumps(margins), b_geometry=json.dumps(geo_b), a_median_visibility=json.dumps(vis_a), a_median_proximity=json.dumps(prox_a),
        sea_label_spine_gaps=json.dumps(spine_gaps, ensure_ascii=False), marmara_leader=json.dumps(leader),
        compared_with_v4="%s: %s rows, keys and values identical (largest value difference %.1e at 6 written decimals); panel column remapped in %s rows: %s" % (
            V4_VALUES, fmt(cmp_v4["rows"]), cmp_v4["max_abs_value_difference"], fmt(cmp_v4["panel_remapped_rows"]), "; ".join("%s %s" % kv for kv in cmp_v4["panel_map"].items())),
        compared_with_figure_v3="%s: %s rows, keys and values identical (largest value difference %.1e at 6 written decimals); panel column remapped in %s rows: %s" % (
            IJC_V3_VALUES, fmt(cmp_v3["rows"]), cmp_v3["max_abs_value_difference"], fmt(cmp_v3["panel_remapped_rows"]), "; ".join("%s %s" % kv for kv in cmp_v3["panel_map"].items())),
        compared_with_figure_v5="%s: %s rows, keys and values identical (largest value difference %.1e at 6 written decimals); panel column remapped in %s rows: %s" % (
            IJC_V5_VALUES, fmt(cmp_v5["rows"]), cmp_v5["max_abs_value_difference"], fmt(cmp_v5["panel_remapped_rows"]), "; ".join("%s %s" % kv for kv in cmp_v5["panel_map"].items())),
        compared_with_figure_v7="%s: the first %s of its %s rows, keys and values identical (largest value difference %.1e at 6 written decimals); panel column remapped in %s rows: %s" % (
            IJC_V7_VALUES, fmt(cmp_v7["rows"]), fmt(cmp_v7["rows_in_table"]), cmp_v7["max_abs_value_difference"], fmt(cmp_v7["panel_remapped_rows"]),
            "; ".join("%s %s" % kv for kv in cmp_v7["panel_map"].items()) or "none"),
        compared_sen_with_figure_v7=("%s: the 12 *_sea_median_sen_decade rows (the markers of (b)) identical in value, n and panel" % IJC_V7_VALUES) if cmp_sen7 else
                                    "the *_sea_median_sen_decade rows are figure v6 rows here (the bootstrap flag of the script), compared with figure v6 and v7 row by row",
        trend_method_b="figure v8 to v10, purely descriptive: marker the Theil-Sen slope of the sea median annual series (mm per decade); whisker the %s (numpy "
                       "quantile, linear) of the Theil-Sen slopes of the station series of that sea (the full range below %d stations; none here); no significance test, p value, "
                       "interval or marker fill is drawn (the OLS and Mann-Kendall rows of figure v4 and v5, with their p values, are computed and kept, panel not_drawn); "
                       "the station slopes are rows *_station_sen_decade (panel b_input); values meta key trend_test; the bootstrap rows of figure v6 "
                       "and v7 %s" % (PCT_TXT, STATION_MIN_N,
                                      "recomputed with the bootstrap flag of the script (%s rows, not drawn)" % fmt(n_boot_rows) if args.bootstrap else
                                      "not computed (the bootstrap flag of the script off; they stay in the values tables of figure v6 and v7)"),
        b_group_labels=json.dumps(rec_b["group_labels"]), b_key=json.dumps(dict(entries=rec_b["key"], glyphs=rec_b["key_glyphs"], frame_mm_per_decade=[rec_b["key_span"]["y_low"], rec_b["key_span"]["y_high"]], frame_x=[rec_b["key_span"]["x_left"], rec_b["key_span"]["x_right"]])),
        b_stations_outside_whisker=json.dumps(st_out), b_empty_band_mm_per_decade=json.dumps([round(band_lo, 3), round(band_hi, 3)]), b_ylabel=json.dumps(ylab_b),
        key_spine_gaps_c_mm=json.dumps(counts_c["key_spine_gaps_mm"]),
        set_a_set_b_c=json.dumps(dict(set_b=cnt["B"], set_a=cnt["A"], table02_v4=t2v, set_b_not_a=[int(h_) for h_ in b_not_a.hyriv], set_a_not_b=[int(h_) for h_ in a_not_b.hyriv])),
        threshold_m=THRESHOLD_M, threshold_cm=THRESHOLD_CM,
        colour_range_cm="%d to %d in %d classes of 5 cm (drawn in cm, values table in m; figure v5: 0.00 to 0.30 m)" % (VMIN_CM, VMAX_CM, len(TIDE_EDGES) - 1),
        layout_cm="panel (a) %.2f x %.2f cm at (%.2f, %.2f); panel (b) %.2f x %.2f cm at (%.2f, %.2f); map (c) %.2f x %.2f cm at (%.2f, %.2f); figure %.2f x %.2f cm; "
                  "every text clear of the outer frame stroke" % (RECT_A[2], RECT_A[3], RECT_A[0], RECT_A[1], RECT_B[2], RECT_B[3], RECT_B[0], RECT_B[1],
                                                                 MAP_W, MAP_H, MAP_X0, MAP_Y0, WIDTH, HEIGHT),
        rasterised_in_pdf="land mask raster of (c): %s" % raster,
        source_figure="fig02_water_level_components_v4 (earlier layout, 12.0 cm, code/85_p2_fig02_water_level_components.py) and fig02_water_level_components_ijc_v7; changes in v8: "
                      "(b) purely descriptive: the same markers (Theil-Sen slope of the sea median series) drawn as one ring style for all 12 (v7: filled where the "
                      "bootstrap interval excluded 0, open otherwise), whiskers the 10th to 90th percentile of the station Theil-Sen slopes for all 12 (v7: calibrated AR(1) "
                      "bootstrap interval for the surge and the tide, none for the mean-level component), drawn over the ring without caps (v7: under the marker, with caps), "
                      "key Sea median, Theil-Sen slope and Stations, 10th to 90th percentile (v7: title Sen slope, 95 % bootstrap interval and two fill entries), text "
                      "Interval not drawn removed, y label Theil-Sen slope (mm per decade), y axis -5 to 30 as v7; (a) and (c) as v7; changes in v9: round whisker "
                      "ends (v8: butt ends, a dash inside four rings that read as a minus sign); changes in v10: the key glyph of the whisker is the ring with the bar "
                      "over it (v9: the bar alone); drawing otherwise as v9; notes corrected and extended (OLS rows named, p values not drawn rather than not "
                      "computed, stations outside each whisker, print-size reading, key position, the bootstrap flag in words)",
        thin_line_ciede2000_against_white=json.dumps(line_cvd),
        land_raster_c="%s x %s px, straits: %s; sea links: %s" % (fmt(counts_c["land_raster_px"][0]), fmt(counts_c["land_raster_px"][1]),
                                                                  "; ".join("%s rows %d to %d, columns %d to %d, %d opened by the minimum filter, %d in total" % (
                                                                      k_, v["rows"][0], v["rows"][1], v["cols"][0], v["cols"][1], v["opened_by_min_filter"], v["opened_total"]) for k_, v in lr["straits"].items()),
                                                                  ", ".join("%s %s" % kv for kv in lr["connectivity"]["open"].items())),
        pdf_raster_straits="; ".join("axes %d: image %s x %s px, %d components, open %s, ok %s" % (r_["axes"], fmt(r_["image_px"][0]), fmt(r_["image_px"][1]), r_["components"],
                                                                                                  ", ".join("%s %s" % kv for kv in r_["open"].items()), r_["ok"]) for r_ in rec["raster_straits"]),
        threshold_line_deg="from %.3f degrees below to %.3f degrees above the colour bar, 1.1 pt black with a 2.3 pt white edge" % (THR_BELOW_DEG, THR_ABOVE_DEG),
        corner_box=json.dumps(corner),
        revision=REVISION if k >= 8 else "development run",
        runtime_s=round(time.time() - T0, 1))
    raw_dir = C.SCRATCH + "/fig02_ijc_notes_raw"
    os.makedirs(raw_dir, exist_ok=True)
    raw_path = "%s/%s_v%d_notes_raw_%s.md" % (raw_dir, NAME, rec["version"], time.strftime("%Y%m%d_%H%M%S"))
    notes_raw = FI.write_notes(dict(rec, notes=raw_path), drawn, data_files=[inputs["master_v4"], inputs["series_v2"], inputs["tide_r2"], inputs["tide_p99_v1"], coast0["cache"]],
                               counts=counts, colours=dict(FI.SEA_COLOURS), colormaps=[CMAP_TIDE], layout_checks=checks, script=SCRIPT, extra=extra, values=vals_rec)
    notes, nfix = finalise_notes(notes_raw, rec["notes"], rec, log)
    log("notes %s; PNG %s (%s x %s px, %s bytes), PDF %s (%s bytes), fonts %s, text %.1f to %.1f pt; IJC checks at export %s; %.1f s" % (
        notes, rec["png"], fmt(rec["png_px"][0]), fmt(rec["png_px"][1]), fmt(rec["png_bytes"]), rec["pdf"], fmt(rec["pdf_bytes"]), rec["font_families"],
        rec["fs_min_drawn"], rec["fs_max_drawn"], {k_: ex_chk[k_] for k_ in ("fail", "warn", "pass", "info")}, time.time() - T0))
    for w in ex_chk["warn_rows"]:
        log("IJC warn: %s" % w)
    _, _, fin = FI.check_files([rec["png"], rec["pdf"], notes], write=False)
    log("IJC file checks of the finished files (PNG, PDF, notes; not written to review/): %s%s" % (
        {k_: fin[k_] for k_ in ("fail", "warn", "pass", "info")}, ("; fail rows %s" % fin["fail_rows"]) if fin["fail"] else ""))
    for w in fin["warn_rows"]:
        log("IJC warn (finished files): %s" % w)
    log("=== done")
    return rec


if __name__ == "__main__":
    main()
