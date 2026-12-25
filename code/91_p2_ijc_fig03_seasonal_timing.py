"""91_p2_ijc_fig03_seasonal_timing.py  Figure 3 (provisional number) of this study for the paper (IJC,
journal layout): seasonal timing of the drivers at the river mouths of Türkiye.

Version
  v5 (26 September 2026, fix round of the Durusu outlet review; edited, not yet run). v4 kept as
  code/_prev/91_p2_ijc_fig03_seasonal_timing_pre_hyrivform_2026-09-26.py.
  Change: the notes lines of the heat-map cells above the colour limit and of the (k) and (l) rows write
  '<name> (HYRIV <id>)' (v4: '<name> (<id>)'), so HYRIV 20583903 is written 'Durusu outlet (HYRIV 20583903)', the form of
  the author decision of 26 September 2026 and of the house rule that a HydroRIVERS identifier reads 'HYRIV <id>'.
  Drawing and values unchanged; the next run writes fig03 v4.
  v4 (26 September 2026, Durusu outlet round; edited, not yet run). v3 kept as
  code/_prev/91_p2_ijc_fig03_seasonal_timing_pre_durusu_2026-09-26.py with its outputs (figures/IJC/fig03_seasonal_timing_ijc_v3.*).
  Change: NAME_UNNAMED is read from the shared naming table tables/IJC/p2_mouth_display_names_v1.csv (code/p2_mouth_names.py), so
  HYRIV 20583903 is written "Durusu outlet" (author decision of 26 September 2026) in the notes and the values table (name_tr) instead
  of "unnamed"; the Saros outlet keeps its name. The figure itself names only the ten LABEL_RIVERS at the right of (l), so the drawn
  text does not change; the next run of this script writes fig03 v4 with the new name in its notes and values.
  v3 (24 September 2026, review round 2). v2 is kept as code/_prev/91_p2_ijc_fig03_seasonal_timing_prev_review2.py with its outputs
  (figures/IJC/fig03_seasonal_timing_ijc_v2.*, tables/IJC/figvalues/p2_fig03_seasonal_timing_ijc_values_v2.*). Changes:
  1. (k) x range ends 0.3 month beyond the earliest and the latest mean date (no rounding outwards to whole months, so no empty
     April column); month letters at the middle of the visible part of every month at least 0.3 month wide. (l) x range 0.20 to
     0.85 (was 0 to 1), ticks 0.3, 0.5 and 0.7. (l) is 1.55 cm wide (was 1.30 cm): (k) and (l) start 0.12 cm further left (gap
     after (j) 0.30 cm) and the names column 0.13 cm further right. Legend entries start 0.30 cm further left, with tighter spacing.
  2. (k) and (l): open markers where R < 0.3 (weakly seasonal or two-season event sets, whose mean date lies between modes); dashed
     guide at R = 0.3 in (l); the rule is in the key and the notes.
  3. (k) and (l): the surge square (2.5 pt) is drawn on top of the larger discharge circle (3.0 pt), so a coincident pair shows both
     markers (v2: circle 3.2 pt on top of square 2.8 pt).
  4. Short tick marks on the right edge of (i) to (l) at the rows of the ten named mouths.
  5. Title of (k) 'Mean date'; Sea of Marmara row label in two lines ('Marmara', 'W to E'); every discharge legend entry gives its
     mouth count.
  6. Values meta and notes: the whole-date spike screen applies to the water-level series only (S and TWLd; discharge has no missing
     day), asserted in the run; widths recorded as spec r9 gives them (8.3 and 17.0 cm, provisional; no 12.0 cm clause); the IJC
     checker tally of the delivered PNG, PDF and notes is written into the notes (draft checked first, then the delivered files, same
     counts asserted; report review/p2_ijc_fig_checks_fig03_seasonal_timing_ijc_v3.csv), beside the at-save tally with its scope.

  v2 (24 September 2026, review round 1). v1 is kept as code/_prev/91_p2_ijc_fig03_seasonal_timing_prev_review1.py with its outputs
  (figures/IJC/fig03_seasonal_timing_ijc_v1.*, tables/IJC/figvalues/p2_fig03_seasonal_timing_ijc_values_v1.*). Changes:
  1. Blocking item: the peak-month panel (k) of v1 (month with the most events, decided by one or two events at many mouths) is
     replaced by the circular mean timing of the events of each mouth (k) and its concentration R (l) (Burn 1997; Blöschl et al.
     2017), computed from the peak day of every event. No peak month is drawn or tabulated any more.
  2. Heat maps (i) and (j): shared colour scale 0 to 30 % with an extended maximum (4 cells of (i) lie above 30 %; they are listed
     in the notes), so both maps use the full lajolla ramp.
  3. Rows of (i) to (l): a white gap between the sea blocks instead of black separators, a half-row margin at the top and bottom
     (no marker touches a frame), orientation in the sea labels (W to E, N to S) and ten mouths named at the right with leader lines.
  4. Rows 1 and 2: gap between the rows raised from 0.15 to 0.40 cm, so the 30 % tick is labelled in every panel; y labels name the
     quantity (Share of ... events (%)) as the colour bar does.
  5. Legends: two lines with self-explanatory labels (period and mouth count of every discharge member; Total water level (TWLd)).
  6. Values table: not-drawn control rows (MERRA-2 on W2, configuration S01; MERRA-2 on W1 at the 34 GloFAS-paired mouths), the
     circular timing statistics of every member and water-level variable, Turkish mouth names.
  7. Provenance: the log lines of p2lib (runner, events, inference ...) are routed to this script's item log, so this run appends
     nothing to the shared logs/p2lib_*.log files of the running P2 computation.
  8. Text: thousands separators in the log, forward slashes in the notes paths, Turkish spelling of mouth names in the notes, the
     row order stated as 'by mouth longitude' (not 'along the coast').

Purpose
  Draw figures/IJC/fig03_seasonal_timing_ijc_v<k>.png (300 dpi) and .pdf (vector; the two heat maps and the colour-bar gradient
  rasterised at 300 dpi; Arial embedded) at the full IJC width of 17.0 cm (provisional), with the factual notes file
  figures/IJC/fig03_seasonal_timing_ijc_v<k>_notes.md and the values table tables/IJC/figvalues/p2_fig03_seasonal_timing_ijc_values_v<k>.csv
  with its _meta.json. The figure is descriptive: it shows in which months of the water year (September to August) the discharge
  events and the coastal water-level events of the primary configuration S00 fall, by sea and by mouth. No joint event, dependence
  measure, null, bootstrap, copula or return period is computed or drawn (gate G2; hard rule 3); only the marginal event sets of each
  driver are built.

Event sets (exactly as the P2 runner builds them; nothing re-implemented)
  1. p2lib.runner.gate_real_data(series, paper1_submitted, out_root=tables/): the D9 gate that unlocks the real series in this process
     (D9 met on 11 September 2026, p2_config.D9); the gate writes nothing.
  2. p2lib.runner.load_series(series, cfg, phase="P2") with cfg = p2lib.runner.PRIMARY (S00: MERRA-2, window W1, water years, set A,
     P1 station, whole-date spike screen), p2lib.runner.config_by_id("S01") (MERRA-2, window W2, set A; control rows only, not drawn),
     config_by_id("S02") (ERA5, window W2, set A) and config_by_id("S03") (GloFAS v4, window W1, the set-A mouths paired with a GloFAS
     reach). The loader applies the window, the mouth set, the sea labels (r2) and the screen, and asserts that discharge has no
     missing day.
  3. p2lib.events.dependence_thresholds(Q, H, cfg.p): u_X(p) = empirical p-quantile over all valid days of the window per mouth,
     p = 0.95 (spec 4.1, D17).
  4. p2lib.events.decluster(Q[:, m], u_Q[m], "intervals"): intervals declustering of discharge (Ferro and Segers 2003; kernel
     events.intervals_peaks), and p2lib.events.decluster(H[:, m], u_H[m], "runs", r=cfg.r_H): runs declustering of the water level
     with r_H = 3 d (kernel events.runs_peaks). These are the calls that events.mouth_chain makes at the fixed threshold
     (q_threshold "fixed", q_decluster "intervals"), with the same arrays; the event of a cluster is its peak day (first day of the
     cluster maximum on ties). Water level: S (surge, the S00 dependence variable) and TWLd (the S00 return-period variable, which is
     the dependence variable of configuration S08), both at the P1 station and from the same S00 load.

Circular timing (panels k and l; Burn 1997, Blöschl et al. 2017)
  Each event (peak day with day of year D_i, 1 January = 1, in a year of m_i = 365 or 366 days) is the angle theta_i = 2 pi D_i / m_i.
  x = mean cos theta_i, y = mean sin theta_i over the events of the mouth; mean date D = atan2(y, x) x 365.25 / (2 pi) (day of year,
  wrapped to 0 to 365.25); concentration R = sqrt(x^2 + y^2) (0: events spread evenly over the year; 1: all on one date). The mean
  date is drawn on the month axis of the water year as the elapsed time D - 0.5 d (middle of the day) placed in its calendar month
  (months of a 365.25-day year, February 28.25 d), 0 = 1 September.

Panels (17.0 cm wide, 16.0 cm high; Arial, at least 7 pt; boxed panels; letters (a) to (l))
  (a) to (d)  one column per sea (Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea): share of the discharge events of a mouth
              that fall in each month, averaged over the mouths of the sea (%), months in water-year order September to August.
              Bars: MERRA-2 (S00, W1, set A); dashed line with squares: ERA5 (S02, W2, set A); dotted line with triangles: GloFAS v4
              (S03, W1, paired set-A mouths).
  (e) to (h)  the same for the water-level events at the P1 station of the mouths (S00, W1, set A): bars S (surge), line with open
              circles TWLd.
  (i)         heat map of the monthly share of the MERRA-2 discharge events of each set-A mouth (%), one row per mouth, grouped by sea
              and ordered by mouth longitude (Black Sea, Sea of Marmara and Mediterranean Sea, west to east) or mouth latitude (Aegean
              Sea, north to south), colour map lajolla reversed (light at 0 %; Scientific colour maps, Crameri et al. 2020), 0 to 30 %
              with an extended maximum.
  (j)         the same for the S events.
  (k)         circular mean date of the MERRA-2 discharge events (circle) and of the S events (square, drawn on top) of each mouth,
              joined by a line; open markers where R < 0.3.
  (l)         concentration R of the same event sets (same markers; dashed guide at R = 0.3).
  (i) to (l)  short tick marks on the right edge at the rows of the ten mouths named right of (l).

Inputs (read only; paths from p2_config)
  OUTPUTS["MOUTH_SERIES_V2"]   cache/p2_mouth_series_v2.npz (script 71; Q_merra2, Q_era5, Q_glofas, S_p1, TWLd_p1, calendar, sets)
  OUTPUTS["OUTLETS_MASTER_V4"] tables/p2_outlets_master_v4.csv (mouth order, lon_mouth, lat_mouth, lagoon marker), read by load_series
  OUTPUTS["TIDE_P99"]          tables/p2_tide_p99_v1.csv (read by load_series for the mouth table only; not used here)
Outputs (never overwritten; k is the first free version of the figure stem)
  figures/IJC/fig03_seasonal_timing_ijc_v<k>.png, .pdf, _notes.md
  tables/IJC/figvalues/p2_fig03_seasonal_timing_ijc_values_v<k>.csv and _meta.json (long table of every drawn number, with the
  per-mouth thresholds, event counts, circular statistics and control rows not drawn)
  logs/91_p2_ijc_fig03_seasonal_timing.log (item log; also receives the p2lib log lines of this run)
  With --scratch every output goes to <scratch>/ijc_fig03_dev instead (development runs).

Spec sections (design_spec_paper2_2026-09-11_r9.md)
  Layout revision; 2.3 (sets), 2.4 (P1 pairing, r2 sea labels), 2.5 (water
  years, W1 and W2); 3.1 (whole-date spike screen); 3.2 (S and TWLd); 4.1 (thresholds, declustering); 4.8 (S00, S01, S02, S03); D4
  (MERRA-2 primary on W1, ERA5 on W2, GloFAS v4 benchmark at the paired set-A mouths).

References of the method (for the author's reference list)
  Burn, D. H. (1997) Catchment similarity for regional flood frequency analysis using seasonality measures. Journal of Hydrology 202,
  212 to 230. Blöschl, G. et al. (2017) Changing climate shifts timing of European floods. Science 357, 588 to 590.

Usage
  cd Paper2_RiverMouths
  python -B code/91_p2_ijc_fig03_seasonal_timing.py [--scratch]
  Needs numpy, pandas, matplotlib, cmcrameri 1.8, numba, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle_ijc,
  p2_map_helpers, p2lib (events, runner).

Rules applied
  Hard rules of the IJC batch: no P2 or P3 result is read or shown; no file of cache/ is written (the numba cache of this script goes
  to its own folder under the tool cache root, outside the workspace, so the cache of the running computation is not touched); no
  driver 79 to 82 is run; outputs get new names; the style modules and scripts 83 to 88 are imported, not edited; the p2lib modules
  are not edited (their logger is routed in this process only). Captions are the author's text: the notes file holds facts only.
"""
import os
import sys
import json
import time
import argparse

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here)
import p2_config as C            # noqa: E402

# own numba cache folder (outside the workspace), set before p2lib imports numba; p2lib only sets a default
os.environ.setdefault("NUMBA_CACHE_DIR", C.TOOL_CACHE_ROOT + "/numba_cache_ijc_fig03")
os.makedirs(os.environ["NUMBA_CACHE_DIR"], exist_ok=True)
sys.dont_write_bytecode = True

import numpy as np               # noqa: E402
import pandas as pd              # noqa: E402

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import matplotlib                # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D          # noqa: E402
from matplotlib.patches import Patch, Rectangle   # noqa: E402
from matplotlib.colors import Normalize      # noqa: E402
from matplotlib.cm import ScalarMappable     # noqa: E402

import p2_figstyle_ijc as FI     # noqa: E402
import p2_map_helpers as MH      # noqa: E402
import p2_mouth_names as MN      # noqa: E402  (v4: shared naming table reader)

R = None                         # p2lib.runner, imported in import_library() after the logger is routed
E = None                         # p2lib.events

NAME = "fig03_seasonal_timing_ijc"
SCRIPT = "code/91_p2_ijc_fig03_seasonal_timing.py"
VERSION_NOTE = ("v5 (26 September 2026, mouth names written '<name> (HYRIV <id>)' in the notes; v4 Durusu outlet: names of "
                "unnamed outlets from tables/IJC/p2_mouth_display_names_v1.csv; v3 of "
                "24 September 2026, review round 2: (k) and (l) ranges fitted to the data, open markers where R < 0.3, square on top "
                "of the circle, named-row ticks, record fixes)")
PAPER1_SUBMITTED = "2026-09-11"                 # D9 record of p2_config (the gate flag of the drivers)
SEAS = tuple(FI.SEA_ORDER)                      # master labels: Black Sea, Marmara, Aegean, Mediterranean
WY_MONTHS = (9, 10, 11, 12, 1, 2, 3, 4, 5, 6, 7, 8)
MONTH_LETTERS = ("S", "O", "N", "D", "J", "F", "M", "A", "M", "J", "J", "A")
MON3_CAL = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
MON3_WY = ("Sep", "Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug")
MARMARA_MID_LAT = 40.7                          # N; mouths north of it lie on the north (Thracian, İstanbul) shore of the Sea of Marmara
CONFIGS = (("S00", "merra2", "MERRA-2"), ("S01", "merra2", "MERRA-2"), ("S02", "era5", "ERA5"), ("S03", "glofas", "GloFAS v4"))
WL_VARS = ("S", "TWLd")
COAST_ORDER = {"Black Sea": ("lon", 1), "Marmara": ("lon", 1), "Aegean": ("lat", -1), "Mediterranean": ("lon", 1)}
LETTERS_TOP = ("(a)", "(b)", "(c)", "(d)")
LETTERS_MID = ("(e)", "(f)", "(g)", "(h)")
CMAP_SHARE = FI.CMAP_USES["share"] + "_r"       # lajolla reversed: light at 0 %, dark at the largest share
HEAT_VMAX = 30.0                                # shared scale of (i) and (j), extended maximum above

# Turkish spellings of the stored ASCII basin names (the map of the table of mouths by sea plus Esen)
NAME_TR = {"Kizilirmak": "Kızılırmak", "Yesilirmak": "Yeşilırmak", "Buyuk Melen": "Büyük Melen", "Buyuk Menderes": "Büyük Menderes",
           "Aksu Antalya": "Aksu (Antalya)", "Goksu": "Göksu", "Koycegiz": "Köyceğiz", "Meric": "Meriç", "Firtina": "Fırtına",
           "Iznik-Karsak": "İznik-Karsak", "Kucuk Menderes": "Küçük Menderes", "Bakircay": "Bakırçay", "Saricay": "Sarıçay",
           "Bogacay": "Boğaçay", "Koprucay": "Köprüçay", "Harsit": "Harşit", "Iyidere": "İyidere", "Degirmendere": "Değirmendere",
           "Bartin": "Bartın", "Gonen": "Gönen", "Coruh": "Çoruh", "Esen": "Eşen"}
NAME_UNNAMED = MN.labels()       # v4: shared naming table (Durusu outlet 20583903, Saros outlet 20600865, İzmit Bay head outlet)
# mouths named at the right of (l) (stored ASCII names), from west to east along the rows
LABEL_RIVERS = ("Sakarya", "Kizilirmak", "Yesilirmak", "Iyidere", "Susurluk", "Gediz", "Buyuk Menderes", "Manavgat", "Seyhan", "Ceyhan")

# colours: members (house), water level: S rose and TWLd black (Paul Tol muted; CVD distance checked with the seas and members)
COL_Q = FI.MEMBER_COLOURS
COL_S = FI.TOL_MUTED["rose"]
COL_TWLD = FI.NEUTRALS["black"]
COL_LINK = FI.NEUTRALS["reference"]

# layout in cm (figure 17.0 x HEIGHT_CM)
HEIGHT_CM = 16.0
X0_TOP, PW, GAP = 1.45, 3.64, 0.22               # rows 1 and 2: four panels
PH = 2.45
Y_ROW1 = 12.02
Y_ROW2 = Y_ROW1 - 0.40 - PH                     # 9.17: 0.40 cm between the rows, so every 30 % tick is labelled
Y_COLTITLE = Y_ROW1 + PH + 0.25
Y_LEG1, Y_LEG2 = 15.50, 15.13                   # legend lines: discharge, water level
X_LEG_HEAD, X_LEG = 2.25, 2.35                  # right edge of the legend headings, left edge of the legend entries (v2: 2.55, 2.65)
Y_XLABEL2 = 8.52
X_STRIP, W_STRIP = 2.02, 0.14                   # sea strip left of (i)
X_I, PW3, GAP3 = 2.26, 3.60, 0.22               # heat maps (i) and (j)
X_K, PWK = 9.98, 2.90                           # mean date (k) (v2: from 10.10 cm)
X_L, PWL = 13.10, 1.55                          # concentration (l) (v2: 1.30 cm wide from 13.22 cm)
X_N0, W_N = 14.69, 2.20                         # names column right of (l) (leaders and names)
Y_ROW3, PH3 = 1.90, 5.80
Y_XLABEL3 = 1.22
Y_CBAR, CBAR_H = 0.55, 0.17
PADR, GAPR = 0.5, 0.8                           # rows of margin at the top and bottom, rows of gap between the sea blocks
YLIM_TOP = (0.0, 30.0)
YTICKS_TOP = (0, 10, 20, 30)
MS_Q, MS_S = 3.0, 2.5                           # marker sizes (pt across) in (k), (l) and their key: circle Q, square S (drawn on top)
MEW, MEW_OPEN = 0.3, 0.7                        # marker edge widths (pt): filled markers (black edge), open markers (edge in the colour)
K_MARGIN = 0.3                                  # months between the extreme mean date and the edge of (k) (no rounding to whole months)
K_LABEL_MIN = 0.3                               # a month letter of (k) is drawn where at least this much of the month is visible
R_WEAK = 0.3                                    # open markers in (k) and (l) where R < R_WEAK (display rule of this figure)
L_RANGE = (0.20, 0.85)                          # x range of (l) (all R lie in 0.23 to 0.80; asserted)
L_TICKS = (0.3, 0.5, 0.7)                       # labelled ticks of (l); guides at 0.5 and 0.7, dashed guide at R_WEAK


# ------------------------------------------------------------------------------------------------ library import (logger routed)
def import_library(item_log):
    """Import p2lib with every p2lib logger (p2_config.logger of a file named p2lib_*.log) routed to the item log of this script, so
    the run appends nothing to the shared logs/p2lib_*.log of the running P2 computation. p2lib is not edited: the modules obtain
    their logger through p2_config.logger, which is wrapped here in this process only. Returns the list of routed lines."""
    global R, E
    assert "p2lib.runner" not in sys.modules and "p2lib.events" not in sys.modules, "p2lib imported before the logger was routed"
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
    from p2lib import events as _E    # noqa: E402
    R, E = _R, _E
    return routed


# ------------------------------------------------------------------------------------------------ events
def event_sets(S, cfg, var):
    """Observed event sets of one configuration: per mouth the discharge cluster peaks and the water-level cluster peaks of variable var,
    by p2lib.events.dependence_thresholds and p2lib.events.decluster, the calls events.mouth_chain makes at the fixed threshold."""
    assert cfg.q_threshold == "fixed" and cfg.q_decluster == "intervals", "only the fixed threshold and intervals declustering are drawn"
    uQ, uH = E.dependence_thresholds(S.Q, S.H[var], cfg.p)
    out = []
    for m in range(S.m):
        cq = E.decluster(S.Q[:, m], uQ[m], "intervals")
        ch = E.decluster(S.H[var][:, m], uH[m], "runs", r=cfg.r_H)
        out.append(dict(q_peaks=np.asarray(cq.peaks, np.int64), h_peaks=np.asarray(ch.peaks, np.int64), uQ=float(uQ[m]), uH=float(uH[m]),
                        nQ=int(cq.n), nH=int(ch.n)))
    return out


def wy_counts(month_of_day, peaks):
    """Event counts per month in water-year order (September first) from the calendar month (1 to 12) of each peak day."""
    mo = np.asarray(month_of_day, np.int64)[np.asarray(peaks, np.int64)]
    cal = np.bincount(mo - 1, minlength=12)
    return np.array([cal[m - 1] for m in WY_MONTHS], np.int64)


ML = np.array([31.0, 28.25, 31.0, 30.0, 31.0, 30.0, 31.0, 31.0, 30.0, 31.0, 30.0, 31.0])   # months of a 365.25-day year
ML_START = np.concatenate([[0.0], np.cumsum(ML)])


def circular_timing(dates, peaks):
    """Circular mean date and concentration R of the events (Burn 1997; Blöschl et al. 2017): theta_i = 2 pi D_i / m_i with D_i the
    day of year of the peak day (1 January = 1) and m_i the length of its year; mean date D = atan2(mean sin, mean cos) x 365.25 /
    (2 pi); R = length of the mean vector. Returns dict(mean_day, R, wy_pos, cal_pos, date_label, n)."""
    d = np.asarray(dates).astype("datetime64[D]")[np.asarray(peaks, np.int64)]
    yr = d.astype("datetime64[Y]")
    D = (d - yr).astype(np.int64) + 1
    y = yr.astype(np.int64) + 1970
    m = np.where((y % 4 == 0) & ((y % 100 != 0) | (y % 400 == 0)), 366.0, 365.0)
    th = 2.0 * np.pi * D / m
    xb, yb = float(np.cos(th).mean()), float(np.sin(th).mean())
    phi = float(np.arctan2(yb, xb)) % (2.0 * np.pi)
    mean_day = phi * 365.25 / (2.0 * np.pi)
    el = (mean_day - 0.5) % 365.25                               # elapsed days since 1 January 00:00 at the middle of the mean day
    k = int(np.searchsorted(ML_START, el, side="right") - 1)
    k = min(max(k, 0), 11)
    cal_pos = k + (el - ML_START[k]) / ML[k]                     # 0 = 1 January, month units
    wy_pos = (cal_pos - 8.0) % 12.0                              # 0 = 1 September
    day = min(int(np.floor(el - ML_START[k])) + 1, int(np.floor(ML[k])))
    return dict(mean_day=mean_day, R=float(np.hypot(xb, yb)), wy_pos=float(wy_pos), cal_pos=float(cal_pos),
                date_label="%d %s" % (day, MON3_CAL[k]), n=int(len(d)))


def wy_pos_date(pos):
    """Day and month (e.g. '16 Dec') of a position on the month axis of the water year (0 = 1 September 00:00, months of a 365.25-day
    year, February 28.25 d)."""
    cal = (float(pos) + 8.0) % 12.0
    k = min(int(np.floor(cal)), 11)
    day = min(int(np.floor((cal - k) * ML[k])) + 1, int(np.floor(ML[k])))
    return "%d %s" % (day, MON3_CAL[k])


def circ_months(a, b):
    """Circular difference a - b of two water-year positions (months), in -6 to +6."""
    return (float(a) - float(b) + 6.0) % 12.0 - 6.0


def circ_days(a, b):
    """Circular difference a - b of two mean days (days of a 365.25-day year), in -182.6 to +182.6."""
    return (float(a) - float(b) + 182.625) % 365.25 - 182.625


def name_tr(river, hyriv):
    if isinstance(river, str) and river:
        return NAME_TR.get(river, river)
    return NAME_UNNAMED.get(int(hyriv), "unnamed")


# ------------------------------------------------------------------------------------------------ values table
def build_values(log):
    series = C.OUTPUTS["MOUTH_SERIES_V2"]
    FI.assert_allowed_inputs([series, C.OUTPUTS["OUTLETS_MASTER_V4"], C.OUTPUTS["TIDE_P99"]])
    gate = R.gate_real_data(series, paper1_submitted=PAPER1_SUBMITTED, out_root=C.TABLES, script=SCRIPT, logf=log)
    rows, facts, series_by, qcounts = [], dict(configs={}), {}, {}
    for cid, member, label in CONFIGS:
        cfg = R.PRIMARY if cid == "S00" else R.config_by_id(cid)
        assert cfg.member == member and cfg.p == 0.95 and cfg.r_H == 3 and cfg.station == "p1" and cfg.screen == "whole_date", cid
        if cid == "S01":
            assert cfg.window == "W2" and cfg.mouth_set == "set_a", (cfg.window, cfg.mouth_set)
        S = R.load_series(series, cfg, phase="P2")
        assert not S.dropped, "mouths dropped by load_series in %s: %s" % (cid, S.dropped)
        series_by[cid] = S
        if cid == "S00":
            # whole-date spike screen (spec 3.1 Step 2): water-level series missing on the spike dates only, at every mouth;
            # discharge not screened (no missing day)
            dstr = np.asarray(S.dates).astype("datetime64[D]").astype(str)
            spike = np.isin(dstr, np.asarray(C.SPIKE_DATES))
            assert int(spike.sum()) == len(C.SPIKE_DATES), dstr[spike]
            assert not np.isnan(S.Q).any(), "discharge has a missing day"
            for v in WL_VARS:
                nan_rows = np.isnan(S.H[v]).any(axis=1)
                assert np.array_equal(nan_rows, spike) and np.isnan(S.H[v][spike]).all(), (v, dstr[nan_rows])
            facts["spike_screen"] = dict(dates=list(C.SPIKE_DATES), water_level_missing_cells={v: int(np.isnan(S.H[v]).sum()) for v in WL_VARS},
                                         discharge_missing_cells=int(np.isnan(S.Q).sum()), mouths=S.m)
            log("spike screen: %s missing in S and TWLd at all %d mouths (%s cells each), discharge missing cells %d" % (
                " and ".join(C.SPIKE_DATES), S.m, FI.fmt_thousands(facts["spike_screen"]["water_level_missing_cells"]["S"]),
                facts["spike_screen"]["discharge_missing_cells"]))
        ev = {v: event_sets(S, cfg, v) for v in WL_VARS} if cid == "S00" else {"S": event_sets(S, cfg, "S")}
        # discharge events do not depend on the water-level variable (same u_Q and declustering of Q)
        if cid == "S00":
            for m in range(S.m):
                assert np.array_equal(ev["S"][m]["q_peaks"], ev["TWLd"][m]["q_peaks"])
        sea = S.mouths["sea"]
        facts["configs"][cid] = dict(member=member, window=cfg.window, mouth_set=cfg.mouth_set, days=S.nd, water_years=S.ny,
                                     first_day=str(S.dates[0]), last_day=str(S.dates[-1]), mouths=S.m, config_int=cfg.config_int,
                                     analysis=cfg.analysis_dict(), mouths_by_sea={s: int((sea == s).sum()) for s in SEAS},
                                     q_events=int(sum(e["nQ"] for e in ev["S"])), drawn=(cid != "S01"))
        log("%s (%s, %s, %s): %s days, %s water years, %s mouths, %s discharge events" % (
            cid, member, cfg.window, cfg.mouth_set, FI.fmt_thousands(S.nd), FI.fmt_thousands(S.ny), FI.fmt_thousands(S.m),
            FI.fmt_thousands(facts["configs"][cid]["q_events"])))
        base = dict(config_id=cid, member=member, window=cfg.window, mouth_set=cfg.mouth_set)
        qc = np.array([wy_counts(S.month, e["q_peaks"]) for e in ev["S"]])
        per_var = {"Q": qc}
        peaks_var = {"Q": [e["q_peaks"] for e in ev["S"]]}
        if cid == "S00":
            for v in WL_VARS:
                per_var[v] = np.array([wy_counts(S.month, e["h_peaks"]) for e in ev[v]])
                peaks_var[v] = [e["h_peaks"] for e in ev[v]]
                facts["configs"][cid]["%s_events" % v] = int(per_var[v].sum())
        qcounts[cid] = dict(counts=qc, hyriv=np.asarray(S.mouths["hyriv"], np.int64), sea=np.asarray(sea))
        for m in range(S.m):
            hy = int(S.mouths["hyriv"][m])
            riv = str(S.mouths["river_basin_name"][m]) if isinstance(S.mouths["river_basin_name"][m], str) else ""
            mb = dict(base, sea_r2=str(sea[m]), hyriv=hy, river=riv, name_tr=name_tr(riv, hy))
            rows.append(dict(mb, panel="not_drawn", quantity="threshold_uQ", variable="Q", value=ev["S"][m]["uQ"], unit="m3 s-1", n=S.nd))
            if cid == "S00":
                for v in WL_VARS:
                    rows.append(dict(mb, panel="not_drawn", quantity="threshold_uH", variable=v, value=ev[v][m]["uH"], unit="m", n=S.nd))
            for v, cnt in per_var.items():
                c = cnt[m]
                tot = int(c.sum())
                assert tot > 0, (cid, v, m)
                drawn_heat = cid == "S00" and v in ("Q", "S")
                rows.append(dict(mb, panel="not_drawn", quantity="event_total", variable=v, value=float(tot), unit="events", n=tot))
                for k in range(12):
                    rows.append(dict(mb, panel=(("i" if v == "Q" else "j") + "_input") if drawn_heat else "not_drawn", quantity="event_count",
                                     variable=v, month=WY_MONTHS[k], wy_pos=k + 1, value=float(c[k]), unit="events", n=tot))
                    rows.append(dict(mb, panel=("i" if v == "Q" else "j") if drawn_heat else "mean_input", quantity="event_share", variable=v,
                                     month=WY_MONTHS[k], wy_pos=k + 1, value=100.0 * c[k] / tot, unit="%", n=tot))
                ct = circular_timing(S.dates, peaks_var[v][m])
                assert ct["n"] == tot, (cid, v, m, ct["n"], tot)
                rows.append(dict(mb, panel=("k" if drawn_heat else "not_drawn"), quantity="mean_timing", variable=v, value=ct["wy_pos"],
                                 unit="months since 1 September", n=tot, date_label=ct["date_label"]))
                rows.append(dict(mb, panel="not_drawn", quantity="mean_day", variable=v, value=ct["mean_day"], unit="day of year (365.25 d)",
                                 n=tot, date_label=ct["date_label"]))
                rows.append(dict(mb, panel=("l" if drawn_heat else "not_drawn"), quantity="concentration_R", variable=v, value=ct["R"],
                                 unit="1", n=tot))
        # per sea: mean over the mouths of the per-mouth shares (drawn for S00, S02, S03; control for S01) and the pooled shares (not drawn)
        for j, s in enumerate(SEAS):
            cols = np.flatnonzero(sea == s)
            for v, cnt in per_var.items():
                c = cnt[cols].astype(float)
                sh = 100.0 * c / c.sum(axis=1, keepdims=True)
                if cid == "S01":
                    panel = "control_not_drawn"
                else:
                    panel = LETTERS_TOP[j][1] if v == "Q" else LETTERS_MID[j][1]
                for k in range(12):
                    rows.append(dict(base, panel=panel, quantity="share_mouth_mean", variable=v, sea_r2=s, month=WY_MONTHS[k], wy_pos=k + 1,
                                     value=float(sh[:, k].mean()), unit="%", n=int(cols.size)))
                    rows.append(dict(base, panel="not_drawn", quantity="share_pooled", variable=v, sea_r2=s, month=WY_MONTHS[k], wy_pos=k + 1,
                                     value=float(100.0 * c[:, k].sum() / c.sum()), unit="%", n=int(c.sum())))
                    rows.append(dict(base, panel="not_drawn", quantity="count_pooled", variable=v, sea_r2=s, month=WY_MONTHS[k], wy_pos=k + 1,
                                     value=float(c[:, k].sum()), unit="events", n=int(c.sum())))
                facts["configs"][cid]["events_by_sea_%s" % v] = {ss: int(cnt[np.flatnonzero(sea == ss)].sum()) for ss in SEAS}
    # control (not drawn): MERRA-2 on W1 (S00 events, unchanged) at the set-A mouths paired with a GloFAS reach (the S03 mouths)
    paired = set(int(h) for h in qcounts["S03"]["hyriv"])
    q0 = qcounts["S00"]
    keep = np.array([int(h) in paired for h in q0["hyriv"]])
    assert keep.sum() == len(paired) == facts["configs"]["S03"]["mouths"], (keep.sum(), len(paired))
    base = dict(config_id="S00", member="merra2", window="W1", mouth_set="glofas_paired (S00 events at the S03 mouths)")
    ctrl_by_sea = {}
    for s in SEAS:
        cols = np.flatnonzero(keep & (q0["sea"] == s))
        c = q0["counts"][cols].astype(float)
        sh = 100.0 * c / c.sum(axis=1, keepdims=True)
        ctrl_by_sea[s] = int(cols.size)
        for k in range(12):
            rows.append(dict(base, panel="control_not_drawn", quantity="share_mouth_mean", variable="Q", sea_r2=s, month=WY_MONTHS[k],
                             wy_pos=k + 1, value=float(sh[:, k].mean()), unit="%", n=int(cols.size)))
    facts["control_paired_mouths_by_sea"] = ctrl_by_sea
    df = pd.DataFrame(rows)
    for col in ("month", "wy_pos", "n", "hyriv"):
        df[col] = df[col].astype("Int64")
    cols = ["panel", "quantity", "config_id", "member", "window", "mouth_set", "variable", "sea_r2", "hyriv", "river", "name_tr", "month",
            "wy_pos", "value", "unit", "n", "date_label"]
    df = df[cols]
    # row order of the heat maps: set-A mouths of S00 grouped by sea, then by mouth longitude (latitude for the Aegean Sea)
    S0 = series_by["S00"]
    order, blocks = [], []
    for b, s in enumerate(SEAS):
        idx = np.flatnonzero(S0.mouths["sea"] == s)
        key, sign = COAST_ORDER[s]
        idx = idx[np.argsort(sign * S0.mouths[key][idx], kind="stable")]
        order += [int(i) for i in idx]
        blocks += [b] * idx.size
    heat_row = np.arange(len(order)) + 1
    y_row = PADR + np.asarray(blocks, float) * GAPR + heat_row - 0.5          # row centre in the row units of (i) to (l)
    ordr = pd.DataFrame(dict(hyriv=[int(S0.mouths["hyriv"][i]) for i in order], heat_row=heat_row, y_row=y_row,
                             lon_mouth=[float(S0.mouths["lon"][i]) for i in order], lat_mouth=[float(S0.mouths["lat"][i]) for i in order]))
    df = df.merge(ordr, on="hyriv", how="left")
    in_rows = df.panel.isin(["i", "j", "k", "l", "i_input", "j_input"])
    df.loc[~in_rows, ["heat_row", "y_row"]] = np.nan
    df["heat_row"] = df["heat_row"].astype("Int64")
    facts.update(gate=gate.to_dict(), row_order=[dict(row=int(r.heat_row), hyriv=int(r.hyriv), lon=round(float(r.lon_mouth), 3),
                                                      lat=round(float(r.lat_mouth), 3)) for r in ordr.itertuples()],
                 inputs={"series_v2": C.OUTPUTS["MOUTH_SERIES_V2"], "master_v4": C.OUTPUTS["OUTLETS_MASTER_V4"], "tide_p99_v1": C.OUTPUTS["TIDE_P99"]},
                 y_total=float(2 * PADR + len(order) + (len(SEAS) - 1) * GAPR))
    log("values: %s rows" % FI.fmt_thousands(len(df)))
    return df, facts


DEFINITIONS = {
    "event": "peak day of a cluster: discharge clusters by intervals declustering above u_Q (p2lib.events.decluster 'intervals', Ferro and "
             "Segers 2003), water-level clusters by runs declustering above u_H with r_H = 3 d (p2lib.events.decluster 'runs'); u_X = "
             "empirical 0.95 quantile over all valid days of the window per mouth (p2lib.events.dependence_thresholds); series from "
             "p2lib.runner.load_series with the configuration named in config_id (S00 primary, S01 MERRA-2 on W2 (control, not drawn), "
             "S02 ERA5 on W2, S03 GloFAS v4 on W1 at the paired set-A mouths); whole-date spike screen (spec 3.1 Step 2): the "
             "water-level series (S and TWLd) are missing at every mouth on 1997-04-22 and 2001-01-27 (W2 holds only the second date; "
             "the water-level events drawn are those of S00 on W1), these days are left out of u_H "
             "and count as non-exceedances in the runs declustering; the discharge series are not screened and have no missing day",
    "month": "calendar month of the peak day (1 = January); wy_pos: position in the water year, 1 = September to 12 = August",
    "event_count": "number of events of the mouth in the month over the whole window",
    "event_share": "event_count / event_total x 100 (%) per mouth; panel i (MERRA-2 discharge) and j (S) are drawn, mean_input rows "
                   "feed the sea means",
    "share_mouth_mean": "mean over the mouths of the sea of event_share (%); n = mouths; drawn in panels a to h; panel "
                        "control_not_drawn: S01 (MERRA-2 on W2, set A) and S00 events at the 34 mouths of S03 (mouth_set "
                        "glofas_paired), recorded for the caption, not drawn",
    "share_pooled, count_pooled": "all events of the sea's mouths together; n = events; not drawn",
    "mean_timing": "circular mean date of the events of the mouth (Burn 1997; Blöschl et al. 2017) on the month axis of the water year: "
                   "value = months since 1 September 00:00 (month units of a 365.25-day year, February 28.25 d) of the middle of the "
                   "mean day; date_label = the mean day as day and month; panel k draws Q (MERRA-2) and S of S00, with an open marker "
                   "where concentration_R < 0.3 (display rule of the figure)",
    "mean_day": "circular mean date as day of year: atan2(mean sin theta, mean cos theta) x 365.25 / (2 pi), theta_i = 2 pi D_i / m_i, "
                "D_i day of year of the peak day (1 January = 1), m_i = 365 or 366",
    "concentration_R": "length of the mean vector of the event angles theta_i (0 to 1; 1 = every event on the same date); panel l draws "
                       "Q (MERRA-2) and S of S00 (open marker where the value is below 0.3)",
    "threshold_uQ, threshold_uH": "u_Q (m3 s-1) and u_H (m) of the mouth in the configuration (not drawn)",
    "heat_row": "row of the mouth in panels i to l (1 = top): set-A mouths grouped by sea (Black Sea, Sea of Marmara, Aegean Sea, "
                "Mediterranean Sea), then ordered by mouth longitude west to east (Black Sea, Sea of Marmara, Mediterranean Sea) or "
                "mouth latitude north to south (Aegean Sea); y_row = centre of the row in the axis units of i to l (half-row margin "
                "at the top and bottom, 0.8-row gap between the sea blocks)",
    "variable": "Q discharge of the member; S surge (surge_dmax at the P1 station, screened); TWLd total water level without the annual "
                "level rise (spec 3.2), at the P1 station, screened",
    "river, name_tr": "stored ASCII basin name of the master table and its Turkish spelling (unnamed outlets: the name of the shared "
                      "naming table tables/IJC/p2_mouth_display_names_v1.csv, else 'unnamed')",
    "panel": "a to l: drawn in that panel; i_input and j_input: counts behind the drawn shares; mean_input: shares behind the sea means; "
             "control_not_drawn: control rows for the caption; not_drawn: recorded only",
}


# ------------------------------------------------------------------------------------------------ drawing helpers
def sel(vals, **kw):
    g = vals
    for k, v in kw.items():
        g = g[g[k] == v]
    return g


def series12(vals, **kw):
    g = sel(vals, **kw).sort_values("wy_pos")
    assert list(g.wy_pos) == list(range(1, 13)), kw
    return g.value.to_numpy(float)


def cm_to_fig(fig, x_cm, y_cm):
    W, H = fig.get_size_inches() * 2.54
    return x_cm / W, y_cm / H


def fig_rect_cm(fig, x0, y0, w, h, **kw):
    W, H = fig.get_size_inches() * 2.54
    r = Rectangle((x0 / W, y0 / H), w / W, h / H, transform=fig.transFigure, **kw)
    fig.add_artist(r)
    return r


def fig_marker_cm(fig, x, y, marker, size_pt, colour):
    xf, yf = cm_to_fig(fig, x, y)
    ln = Line2D([xf], [yf], transform=fig.transFigure, marker=marker, markersize=size_pt, markerfacecolor=colour, markeredgecolor="black",
                markeredgewidth=0.3, linestyle="none")
    fig.add_artist(ln)
    return ln


def style_month_axis(ax, labels=True):
    ax.set_xticks(np.arange(12))
    ax.set_xticklabels(MONTH_LETTERS if labels else [""] * 12)
    ax.tick_params(axis="x", labelbottom=labels, length=2.0, pad=1.5, labelsize=FI.FS_BASE)


def legend_line(fig, handles, labels, head, y_cm):
    xf, yf = cm_to_fig(fig, X_LEG_HEAD, y_cm)
    fig.text(xf, yf, head, ha="right", va="center", fontsize=FI.FS_LEGEND)
    xf, yf = cm_to_fig(fig, X_LEG, y_cm)
    return fig.legend(handles, labels, loc="center left", bbox_to_anchor=(xf, yf), ncol=len(handles), frameon=False, fontsize=FI.FS_LEGEND,
                      handlelength=2.0, handleheight=0.7, columnspacing=1.2, handletextpad=0.5, borderaxespad=0.0, borderpad=0.0)


def draw_rows12(fig, vals, facts, log):
    axes_top, axes_mid = [], []
    x = np.arange(12)
    for j, s in enumerate(SEAS):
        x0 = X0_TOP + j * (PW + GAP)
        a1 = FI.add_axes_cm(fig, x0, Y_ROW1, PW, PH)
        a2 = FI.add_axes_cm(fig, x0, Y_ROW2, PW, PH)
        # row 1: discharge events
        m2 = series12(vals, panel=LETTERS_TOP[j][1], config_id="S00", variable="Q", sea_r2=s)
        a1.bar(x, m2, width=0.72, color=COL_Q["MERRA-2"], edgecolor="none", zorder=2.0)
        e5 = series12(vals, panel=LETTERS_TOP[j][1], config_id="S02", variable="Q", sea_r2=s)
        a1.plot(x, e5, color=COL_Q["ERA5"], linestyle=(0, (3.2, 1.6)), linewidth=0.9, marker=FI.MEMBER_MARKERS["ERA5"], markersize=2.3,
                markerfacecolor=COL_Q["ERA5"], markeredgewidth=0.0, zorder=3.0)
        gf = series12(vals, panel=LETTERS_TOP[j][1], config_id="S03", variable="Q", sea_r2=s)
        a1.plot(x, gf, color=COL_Q["GloFAS v4"], linestyle=(0, (1.0, 1.3)), linewidth=1.0, marker=FI.MEMBER_MARKERS["GloFAS v4"], markersize=2.8,
                markerfacecolor=COL_Q["GloFAS v4"], markeredgewidth=0.0, zorder=3.1)
        # row 2: water-level events
        sv = series12(vals, panel=LETTERS_MID[j][1], config_id="S00", variable="S", sea_r2=s)
        a2.bar(x, sv, width=0.72, color=COL_S, edgecolor="none", zorder=2.0)
        tw = series12(vals, panel=LETTERS_MID[j][1], config_id="S00", variable="TWLd", sea_r2=s)
        a2.plot(x, tw, color=COL_TWLD, linestyle="-", linewidth=0.8, marker="o", markersize=2.4, markerfacecolor="white",
                markeredgecolor=COL_TWLD, markeredgewidth=0.6, zorder=3.0)
        allv = np.concatenate([m2, e5, gf, sv, tw])
        assert allv.min() >= YLIM_TOP[0] and allv.max() < YLIM_TOP[1] - 0.5, "share outside the axis range: %.2f" % allv.max()
        for ax, lab in ((a1, False), (a2, True)):
            for yv in YTICKS_TOP[1:-1]:
                gl = ax.axhline(yv, color=FI.NEUTRALS["grid"], linewidth=0.4, zorder=0.6)
                gl.set_gid(MH.GID_BASEMAP)
            ax.set_xlim(-0.6, 11.6)
            ax.set_ylim(*YLIM_TOP)
            ax.set_yticks(YTICKS_TOP)
            ax.set_yticklabels(["%d" % t_ for t_ in YTICKS_TOP])
            ax.tick_params(axis="y", length=2.0, pad=1.5, labelsize=FI.FS_BASE, labelleft=(j == 0))
            style_month_axis(ax, labels=lab)
            FI.box_panel(ax)
        FI.panel_letter(a1, LETTERS_TOP[j])
        FI.panel_letter(a2, LETTERS_MID[j])
        if j == 0:
            a1.set_ylabel("Share of discharge\nevents (%)", fontsize=FI.FS_LABEL, labelpad=2.0, linespacing=1.0)
            a2.set_ylabel("Share of water-level\nevents (%)", fontsize=FI.FS_LABEL, labelpad=2.0, linespacing=1.0)
        # column title: sea colour square and sea name
        fig_rect_cm(fig, x0 + 0.02, Y_COLTITLE - 0.1, 0.2, 0.2, facecolor=FI.sea_colour(s), edgecolor="black", linewidth=0.4)
        xf, yf = cm_to_fig(fig, x0 + 0.34, Y_COLTITLE)
        fig.text(xf, yf, FI.sea_display(s), ha="left", va="center", fontsize=FI.FS_LABEL)
        axes_top.append(a1)
        axes_mid.append(a2)
    xf, yf = cm_to_fig(fig, X0_TOP + 2 * PW + 1.5 * GAP, Y_XLABEL2)
    fig.text(xf, yf, "Month", ha="center", va="center", fontsize=FI.FS_LABEL)
    # two legend lines above the column titles (outside every panel): discharge members, water level
    cf = facts["configs"]
    w1 = "%s to %s" % (cf["S00"]["first_day"][:4], int(cf["S00"]["last_day"][:4]) - 1)        # water years 1981 to 2023
    w2 = "%s to %s" % (cf["S02"]["first_day"][:4], int(cf["S02"]["last_day"][:4]) - 1)        # water years 1997 to 2022
    assert w1 == "1981 to 2023" and w2 == "1997 to 2022", (w1, w2)
    hq = [Patch(facecolor=COL_Q["MERRA-2"], edgecolor="none"),
          Line2D([0], [0], color=COL_Q["ERA5"], linestyle=(0, (3.2, 1.6)), linewidth=0.9, marker="s", markersize=2.3, markeredgewidth=0.0),
          Line2D([0], [0], color=COL_Q["GloFAS v4"], linestyle=(0, (1.0, 1.3)), linewidth=1.0, marker="^", markersize=2.8, markeredgewidth=0.0)]
    lq = ["MERRA-2, %s, %d mouths" % (w1, cf["S00"]["mouths"]), "ERA5, %s, %d mouths" % (w2, cf["S02"]["mouths"]),
          "GloFAS v4, %s, %d mouths" % (w1, cf["S03"]["mouths"])]
    hw = [Patch(facecolor=COL_S, edgecolor="none"),
          Line2D([0], [0], color=COL_TWLD, linewidth=0.8, marker="o", markersize=2.4, markerfacecolor="white", markeredgewidth=0.6)]
    lw = ["Surge (S)", "Total water level (TWLd)"]
    leg1 = legend_line(fig, hq, lq, "Discharge:", Y_LEG1)
    leg2 = legend_line(fig, hw, lw, "Water level:", Y_LEG2)
    log("rows 1 and 2: 8 panels; legends: %s | %s" % ("; ".join(lq), "; ".join(lw)))
    return axes_top, axes_mid, (leg1, leg2), dict(discharge=lq, water_level=lw)


def spread_labels(targets, sep, lo, hi):
    """1-D label positions (row units, increasing downwards) at least sep apart, as close as possible to the targets, within lo to hi."""
    t = np.asarray(targets, float)
    o = np.argsort(t)
    p = t[o].copy()
    for i in range(1, p.size):
        p[i] = max(p[i], p[i - 1] + sep)
    p[-1] = min(p[-1], hi)
    for i in range(p.size - 2, -1, -1):
        p[i] = min(p[i], p[i + 1] - sep)
    assert p[0] >= lo - 1e-9, "labels do not fit"
    out = np.empty_like(p)
    out[o] = p
    return out


def draw_row3(fig, vals, facts, log):
    ytot = facts["y_total"]
    nrow = len(facts["row_order"])
    assert nrow == 59, nrow
    row_cm = PH3 / ytot
    ax_i = FI.add_axes_cm(fig, X_I, Y_ROW3, PW3, PH3)
    ax_j = FI.add_axes_cm(fig, X_I + PW3 + GAP3, Y_ROW3, PW3, PH3)
    ax_k = FI.add_axes_cm(fig, X_K, Y_ROW3, PWK, PH3)
    ax_l = FI.add_axes_cm(fig, X_L, Y_ROW3, PWL, PH3)
    cm_ = FI.cmap(CMAP_SHARE)
    norm = Normalize(vmin=0.0, vmax=HEAT_VMAX)
    rq = sel(vals, panel="k", variable="Q").sort_values("heat_row")
    rs = sel(vals, panel="k", variable="S").sort_values("heat_row")
    lq = sel(vals, panel="l", variable="Q").sort_values("heat_row")
    ls = sel(vals, panel="l", variable="S").sort_values("heat_row")
    assert list(rq.hyriv) == list(rs.hyriv) == list(lq.hyriv) == list(ls.hyriv) and len(rq) == nrow
    seas_rows = rq.sea_r2.tolist()
    y_c = rq.y_row.to_numpy(float)
    starts, ends = {}, {}
    for i, s in enumerate(seas_rows):
        starts.setdefault(s, i)
        ends[s] = i + 1
    assert list(starts) == list(SEAS)
    heat = {}
    for ax, panel, v in ((ax_i, "i", "Q"), (ax_j, "j", "S")):
        g = sel(vals, panel=panel, variable=v)
        M = np.full((nrow, 12), np.nan)
        for r in g.itertuples():
            M[int(r.heat_row) - 1, int(r.wy_pos) - 1] = float(r.value)
        assert np.isfinite(M).all() and np.allclose(M.sum(axis=1), 100.0, atol=1e-3)
        for b, s in enumerate(SEAS):
            y_edges = PADR + b * GAPR + np.arange(starts[s], ends[s] + 1)
            ax.pcolormesh(np.arange(13), y_edges, M[starts[s]:ends[s]], cmap=cm_, norm=norm, shading="flat", edgecolors="face",
                          linewidth=0.0, zorder=1.0)
        heat[panel] = M
    # (k) circular mean date and (l) concentration R: link line, discharge circle, surge square on top (smaller than the circle, so a
    # coincident pair shows both); open markers (white face, edge in the colour) where R < R_WEAK
    xq, xs = rq.value.to_numpy(float), rs.value.to_numpy(float)
    rq_, rs_ = lq.value.to_numpy(float), ls.value.to_numpy(float)
    assert L_RANGE[0] < min(rq_.min(), rs_.min()) - 0.02 and max(rq_.max(), rs_.max()) + 0.02 < L_RANGE[1], (rq_.min(), rs_.min(), rq_.max(), rs_.max())
    weak_q, weak_s = rq_ < R_WEAK, rs_ < R_WEAK
    allx = np.concatenate([xq, xs])
    k_lo = float(max(0.0, allx.min() - K_MARGIN))
    k_hi = float(min(12.0, allx.max() + K_MARGIN))
    for xv in np.arange(np.ceil(k_lo), k_hi):
        if xv - k_lo > 1e-6:
            gl = ax_k.axvline(xv, color=FI.NEUTRALS["grid"], linewidth=0.35, zorder=0.6)
            gl.set_gid(MH.GID_BASEMAP)
    for xv in L_TICKS:
        weak_line = abs(xv - R_WEAK) < 1e-9
        gl = ax_l.axvline(xv, color=(FI.NEUTRALS["reference"] if weak_line else FI.NEUTRALS["grid"]), linewidth=(0.5 if weak_line else 0.35),
                          linestyle=((0, (2.0, 1.5)) if weak_line else "-"), zorder=0.6)
        gl.set_gid(MH.GID_BASEMAP)
    for ax, a, b in ((ax_k, xq, xs), (ax_l, rq_, rs_)):
        for i in range(nrow):
            ax.plot([a[i], b[i]], [y_c[i], y_c[i]], color=COL_LINK, linewidth=0.5, zorder=2.0, solid_capstyle="butt")
        for vals_x, weak, mk, ms, col, z in ((a, weak_q, "o", MS_Q, COL_Q["MERRA-2"], 3.0), (b, weak_s, "s", MS_S, COL_S, 3.2)):
            ax.scatter(vals_x[~weak], y_c[~weak], s=ms ** 2, marker=mk, c=col, edgecolors="black", linewidths=MEW, zorder=z)
            ax.scatter(vals_x[weak], y_c[weak], s=ms ** 2, marker=mk, c="white", edgecolors=col, linewidths=MEW_OPEN, zorder=z + 0.05)
    named_rows = [float(r.y_row) for r in rq.itertuples() if isinstance(r.river, str) and r.river in LABEL_RIVERS]
    for ax in (ax_i, ax_j, ax_k, ax_l):
        ax.set_ylim(ytot, 0.0)
        ax.set_yticks(named_rows)
        ax.set_yticklabels([""] * len(named_rows))
        ax.tick_params(axis="y", which="major", left=False, right=True, labelleft=False, labelright=False, direction="out", length=2.2,
                       width=0.5, color="black")
        ax.tick_params(axis="x", length=2.0, pad=1.5, labelsize=FI.FS_BASE)
        FI.box_panel(ax)
    for ax in (ax_i, ax_j):
        ax.set_xlim(0, 12)
        ax.set_xticks(np.arange(12) + 0.5)
        ax.set_xticklabels(MONTH_LETTERS)
    ax_k.set_xlim(k_lo, k_hi)
    # (k): tick marks at the month boundaries inside the range (1 January ...), month letters (minor ticks without marks) at the middle
    # of the visible part of every month that shows at least K_LABEL_MIN month
    kbound = [float(v) for v in np.arange(np.ceil(k_lo), k_hi) if v - k_lo > 1e-6]
    kpos, klab = [], []
    for p in range(int(np.floor(k_lo)), int(np.ceil(k_hi))):
        a0, a1 = max(float(p), k_lo), min(float(p + 1), k_hi)
        if a1 - a0 >= K_LABEL_MIN:
            kpos.append(0.5 * (a0 + a1))
            klab.append(MONTH_LETTERS[p % 12])
    ax_k.set_xticks(kbound)
    ax_k.set_xticklabels([""] * len(kbound))
    ax_k.set_xticks(kpos, minor=True)
    ax_k.set_xticklabels(klab, minor=True)
    ax_k.tick_params(axis="x", which="minor", length=0.0, pad=1.5 + 2.0, labelsize=FI.FS_BASE)
    ax_l.set_xlim(*L_RANGE)
    ax_l.set_xticks(L_TICKS)
    ax_l.set_xticklabels(["%g" % t_ for t_ in L_TICKS])
    # sea strip and sea labels (with the row order) left of (i)
    ax_s = FI.add_axes_cm(fig, X_STRIP, Y_ROW3, W_STRIP, PH3)
    ax_s.set_xlim(0, 1)
    ax_s.set_ylim(ytot, 0.0)
    ax_s.set_axis_off()
    text_forms = {"Black Sea": "Black Sea\nW to E", "Marmara": "Marmara\nW to E", "Aegean": "Aegean Sea\nN to S",
                  "Mediterranean": "Mediterranean\nSea\nW to E"}
    for b, s in enumerate(SEAS):
        y0 = PADR + b * GAPR + starts[s]
        y1 = PADR + b * GAPR + ends[s]
        ax_s.add_patch(Rectangle((0, y0), 1.0, y1 - y0, facecolor=FI.sea_colour(s), edgecolor="black", linewidth=0.4, zorder=2.0, clip_on=False))
        yc = Y_ROW3 + PH3 * (1.0 - 0.5 * (y0 + y1) / ytot)
        xf, yf = cm_to_fig(fig, X_STRIP - 0.10, yc)
        fig.text(xf, yf, text_forms[s], ha="right", va="center", fontsize=FI.FS_BASE, linespacing=0.95)
    # mouths named at the right of (l), with leader lines
    ax_n = FI.add_axes_cm(fig, X_N0, Y_ROW3, W_N, PH3)
    ax_n.set_xlim(0.0, W_N)
    ax_n.set_ylim(ytot, 0.0)
    ax_n.set_axis_off()
    named = []
    for r in rq.itertuples():
        if isinstance(r.river, str) and r.river in LABEL_RIVERS:
            named.append((float(r.y_row), name_tr(r.river, r.hyriv), int(r.heat_row), int(r.hyriv)))
    assert len(named) == len(LABEL_RIVERS), [n[1] for n in named]
    sep = 0.30 / row_cm
    ylab = spread_labels([n[0] for n in named], sep, lo=0.15 / row_cm, hi=ytot - 0.12 / row_cm)
    for (yt, nm, hr, hy), yl in zip(named, ylab):
        ax_n.plot([0.0, 0.10, 0.24], [yt, yt, yl], color=COL_LINK, linewidth=0.4, zorder=2.0, clip_on=False, solid_capstyle="butt")
        ax_n.text(0.29, yl, nm, ha="left", va="center", fontsize=FI.FS_MIN)
    # titles with the panel letters above the panels
    titles = {ax_i: ("(i)", "Discharge, MERRA-2"), ax_j: ("(j)", "Surge (S)"), ax_k: ("(k)", "Mean date"), ax_l: ("(l)", "Concentration")}
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    for ax, (lt, tt) in titles.items():
        t = FI.panel_letter(ax, lt, x=0.0, y=1.0 + 0.14 / PH3)
        t.set_va("bottom")
        fig.canvas.draw()
        bb = t.get_bbox_patch().get_window_extent(ren)
        x1 = ax.transAxes.inverted().transform((bb.x1, bb.y1))[0]
        yb = ax.transAxes.inverted().transform((bb.x0, 0.5 * (bb.y0 + bb.y1)))[1]
        ax.text(x1 + 0.12 / (ax.get_position().width * fig.get_size_inches()[0] * 2.54), yb, tt, transform=ax.transAxes, ha="left",
                va="center", fontsize=FI.FS_LABEL)
    # x labels
    for xc, lab in ((X_I + PW3 + 0.5 * GAP3, "Month"), (X_K + 0.5 * PWK, "Month"), (X_L + 0.5 * PWL, "R")):
        xf, yf = cm_to_fig(fig, xc, Y_XLABEL3)
        fig.text(xf, yf, lab, ha="center", va="center", fontsize=FI.FS_LABEL, style=("italic" if lab == "R" else "normal"))
    # colour bar of (i) and (j) below the two heat maps (extended maximum), label on its left
    cb_x0, cb_w = X_I + 2.75, 4.40
    ax_cb = FI.add_axes_cm(fig, cb_x0, Y_CBAR, cb_w, CBAR_H)
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cm_), cax=ax_cb, orientation="horizontal", extend="max", extendfrac=0.05)
    cb.set_ticks([0, 10, 20, 30])
    cb.set_ticklabels(["0", "10", "20", "30"])
    cb.outline.set_linewidth(MH.SPINE_LW)
    ax_cb.tick_params(axis="x", length=1.8, pad=1.2, labelsize=FI.FS_LEGEND)
    xf, yf = cm_to_fig(fig, cb_x0 - 0.15, Y_CBAR + 0.5 * CBAR_H)
    fig.text(xf, yf, "Share of events (%)", ha="right", va="center", fontsize=FI.FS_LEGEND)
    # key of (k) and (l) below them: circle MERRA-2 discharge, square surge, open markers for R < R_WEAK
    ky = Y_CBAR + 0.5 * CBAR_H
    kx = X_K + 0.15

    def text_end_cm(t):
        fig.canvas.draw()
        return t.get_window_extent(fig.canvas.get_renderer()).x1 / fig.dpi * 2.54

    fig_marker_cm(fig, kx, ky, "o", MS_Q, COL_Q["MERRA-2"])
    xf, yf = cm_to_fig(fig, kx + 0.15, ky)
    t1 = fig.text(xf, yf, "Discharge (MERRA-2)", ha="left", va="center", fontsize=FI.FS_LEGEND)
    kx2 = text_end_cm(t1) + 0.35
    fig_marker_cm(fig, kx2, ky, "s", MS_S, COL_S)
    xf, yf = cm_to_fig(fig, kx2 + 0.15, ky)
    t2 = fig.text(xf, yf, "Surge (S)", ha="left", va="center", fontsize=FI.FS_LEGEND)
    kx3 = text_end_cm(t2) + 0.35
    for dx, mk, ms, col in ((0.0, "o", MS_Q, COL_Q["MERRA-2"]), (0.16, "s", MS_S, COL_S)):
        xf, yf = cm_to_fig(fig, kx3 + dx, ky)
        fig.add_artist(Line2D([xf], [yf], transform=fig.transFigure, marker=mk, markersize=ms, markerfacecolor="white", markeredgecolor=col,
                              markeredgewidth=MEW_OPEN, linestyle="none"))
    xf, yf = cm_to_fig(fig, kx3 + 0.31, ky)
    t3 = fig.text(xf, yf, r"Open: $\mathit{R}$ < %g" % R_WEAK, ha="left", va="center", fontsize=FI.FS_LEGEND)
    key_end = text_end_cm(t3)
    log("row 3: heat maps %d x 12 (colour bar 0 to %g %%, extended maximum), mean date and R of %d mouths, %d mouths named; (k) x %.3f to "
        "%.3f months (boundaries %s, letters %s); (l) x %g to %g; open markers: Q %d, S %d; key ends at %.2f cm" % (
            nrow, HEAT_VMAX, nrow, len(named), k_lo, k_hi, kbound, list(zip(klab, [round(p, 3) for p in kpos])), L_RANGE[0], L_RANGE[1],
            int(weak_q.sum()), int(weak_s.sum()), key_end))
    return (ax_i, ax_j, ax_k, ax_l, ax_s, ax_n, ax_cb), heat, dict(starts=starts, ends=ends, k_lo=k_lo, k_hi=k_hi, row_cm=row_cm,
                                                                   k_bounds=kbound, k_letters=list(zip(klab, kpos)),
                                                                   weak_q=int(weak_q.sum()), weak_s=int(weak_s.sum()),
                                                                   named=[dict(row=n[2], hyriv=n[3], name=n[1]) for n in named])


def assert_no_text_overlap(fig, log, pad_px=1.0):
    """No two drawn texts of the figure overlap (tick labels, axis labels, titles, legend texts, panel letters, names)."""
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
    log("text overlap test: %d texts, %d overlapping pairs%s" % (len(items), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("overlapping texts: %s" % bad[:8])
    return dict(n_texts=len(items), n_overlaps=0, ok=True)


def texts_clear_of_axes(fig, axes, log, pad_px=1.0):
    """Free texts of the figure (sea labels, names, titles, headings, keys) do not enter a data panel (tick labels excluded)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    boxes = [ax.get_window_extent(ren) for ax in axes]
    bad = []
    for t in list(fig.texts) + [t_ for ax in fig.axes for t_ in ax.texts if t_.get_gid() != MH.GID_LETTER]:
        if not t.get_visible() or not t.get_text().strip():
            continue
        e = t.get_window_extent(ren)
        for i, b in enumerate(boxes):
            if e.x0 < b.x1 - pad_px and b.x0 < e.x1 - pad_px and e.y0 < b.y1 - pad_px and b.y0 < e.y1 - pad_px:
                if t.axes is axes[i]:
                    continue
                bad.append((t.get_text().replace("\n", " "), i))
    log("free texts clear of the data panels: %s" % ("ok" if not bad else bad[:6]))
    if bad:
        raise AssertionError("text inside a data panel: %s" % bad[:6])
    return dict(ok=True)


def letter_checks(fig, axes, log):
    """Panel letters inside rows 1 and 2 against the data artists of their panel (p2_map_helpers.data_hits)."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    out = {}
    for ax in axes:
        for t in [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LETTER and t_.get_bbox_patch() is not None]:
            bb = t.get_bbox_patch().get_window_extent(ren)
            out[t.get_text()] = int(MH.data_hits(ax, bb, pad=1.0))
    ok = all(v == 0 for v in out.values())
    log("panel letters over data: %s -> %s" % (out, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("panel letter over data: %s" % out)
    return dict(data_hits=out, ok=ok)


def legend_clear(fig, legs, axes, log):
    """The legend lines of rows 1 and 2 lie outside every axes."""
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    hits = []
    for n, leg in enumerate(legs):
        lb = leg.get_window_extent(ren)
        hits += [(n, i) for i, ax in enumerate(axes) if lb.overlaps(ax.get_window_extent(ren))]
    log("legend lines outside the panels: %s" % ("ok" if not hits else "overlaps %s" % hits))
    if hits:
        raise AssertionError("legend over a panel")
    return dict(outside_panels=True, n_legends=len(legs))


def markers_clear_of_frames(fig, axes, log):
    """Every marker of (k) and (l) lies inside its panel with at least 0.3 pt between the marker edge and the frame line."""
    fig.canvas.draw()
    out = {}
    for ax in axes:
        bb = ax.get_window_extent()
        px_pt = fig.dpi / 72.0
        worst = np.inf
        for coll in ax.collections:
            off = coll.get_offsets()
            if len(off) == 0:
                continue
            xy = ax.transData.transform(off)
            rad = 0.5 * np.sqrt(coll.get_sizes()[0]) * px_pt + 0.15 * px_pt
            lw_half = 0.5 * MH.SPINE_LW * px_pt
            m = np.min(np.concatenate([xy[:, 0] - bb.x0, bb.x1 - xy[:, 0], xy[:, 1] - bb.y0, bb.y1 - xy[:, 1]])) - rad - lw_half
            worst = min(worst, m / px_pt)
        out[ax.texts[0].get_text() if ax.texts else str(id(ax))] = round(float(worst), 2)
    ok = all(v >= 0.3 for v in out.values())
    log("markers clear of the frames (pt): %s -> %s" % (out, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("marker on a frame: %s" % out)
    return dict(min_clearance_pt=out, ok=ok)


TALLY_MARK = "IJCTALLYPLACEHOLDER"
STYLE_WIDTHS_OLD = "(template widths 8.3 and 12 and 17 cm)"
STYLE_WIDTHS_NEW = "(IJC widths 8.3 and 17 cm, provisional, spec r9 retarget section, consequence 2; the style layer also accepts 12 cm)"


def write_notes_checked(rec, drawn, log, report, run_checker=True, **kw):
    """p2_figstyle_ijc.write_notes (the house notes file) rendered to a scratch copy outside the workspace; the text is then fixed (PNG
    pixel size with thousands separators; style line with the spec widths). With run_checker, a draft (same file name, own scratch
    folder) holds the placeholder TALLY_MARK in the ijc_file_checks line; the IJC file checks (code/88 through FI.check_files) run on
    the PNG, the PDF and the draft; the tally replaces the placeholder; the final notes are written once (mode 'x', never overwrite);
    the checks run again on the three delivered files, writing the report, and the counts must equal the tally in the notes.
    Returns (notes path, summary of the delivered-file check or None, report path or None)."""
    final = rec["notes"]
    if os.path.exists(final):
        raise FileExistsError("never overwrite: %s" % final)
    stamp = time.strftime("%Y%m%d%H%M%S")
    tmp_dir = C.TOOL_CACHE_ROOT + "/ijc_fig03_notes_render/" + stamp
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
    log("notes written once to %s (rendered at %s; PNG size '%s')" % (final, tmp, new))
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


def pdf_images(pdf):
    """Embedded images of the PDF (PyMuPDF): list of (width px, height px, width cm, height cm)."""
    try:
        import pymupdf as fitz
    except ImportError:
        import fitz
    out = []
    with fitz.open(pdf) as doc:
        for p in doc:
            for info in p.get_image_info(xrefs=True):
                x0, y0, x1, y1 = info["bbox"]
                out.append((int(info["width"]), int(info["height"]), abs(x1 - x0) / 72 * 2.54, abs(y1 - y0) / 72 * 2.54))
    return out


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study, IJC figure 3: seasonal timing of the drivers at the mouths")
    ap.add_argument("--scratch", action="store_true", help="development run: every output goes to <scratch>/ijc_fig03_dev")
    args = ap.parse_args(argv)
    figures_dir, tables_dir = FI.FIGURES_IJC, FI.FIGVALUES_IJC
    if args.scratch:
        dev = C.TOOL_CACHE_ROOT + "/ijc_fig03_dev"
        figures_dir, tables_dir = dev + "/figures", dev + "/tables"
        os.makedirs(dev, exist_ok=True)
        log = C.logger(dev + "/91_p2_ijc_fig03_seasonal_timing.log")
        log_path = dev + "/91_p2_ijc_fig03_seasonal_timing.log"
    else:
        FI.ensure_dirs()
        log = FI.logger("91_p2_ijc_fig03_seasonal_timing")
        log_path = C.LOGS + "/91_p2_ijc_fig03_seasonal_timing.log"
    for d in (figures_dir, tables_dir):
        os.makedirs(d, exist_ok=True)
    T0 = time.time()
    log("=== %s %s (%s)" % (SCRIPT, VERSION_NOTE, " ".join(sys.argv[1:])))
    routed = import_library(log)
    log("p2lib imported with its loggers routed to this log (%d lines so far); logs/p2lib_*.log are not written by this run" % len(routed))
    k = FI.next_version(NAME, figures_dir=figures_dir)
    log("figure version v%d (first free) in %s" % (k, figures_dir))

    df, facts = build_values(log)
    scope = ("monthly timing of the marginal event sets of the discharge members (S00 MERRA-2 W1, S02 ERA5 W2, S03 GloFAS v4 W1 at the "
             "paired set-A mouths; control S01 MERRA-2 W2 and S00 at the paired mouths, not drawn) and of the water level S and TWLd "
             "(S00) at the set-A mouths: per-mouth monthly counts and shares, sea means, pooled sea shares, circular mean dates and "
             "concentration R, thresholds; no joint event, dependence statistic, null, copula or return period")
    extra_meta = dict(spec="design_spec_paper2_2026-09-11_r9.md: retarget section, 2.3, 2.4, 2.5, 3.1, 3.2, 4.1, 4.8, D4",
                      d9_gate=facts["gate"], configurations={c: facts["configs"][c] for c in facts["configs"]},
                      event_functions=["p2lib.runner.gate_real_data", "p2lib.runner.load_series(phase='P2')", "p2lib.runner.PRIMARY",
                                       "p2lib.runner.config_by_id('S01')", "p2lib.runner.config_by_id('S02')",
                                       "p2lib.runner.config_by_id('S03')", "p2lib.events.dependence_thresholds (p = 0.95)",
                                       "p2lib.events.decluster('intervals') for Q", "p2lib.events.decluster('runs', r = 3) for S and TWLd"],
                      circular_statistics="Burn (1997), Blöschl et al. (2017): theta_i = 2 pi D_i / m_i; mean date atan2 x 365.25 / (2 pi); "
                                          "R = mean resultant length; computed in this script from the peak days of the event sets",
                      library_versions=dict(events=E.__version__, runner=R.__version__), row_order=facts["row_order"],
                      control_paired_mouths_by_sea=facts["control_paired_mouths_by_sea"], y_total_rows=facts["y_total"],
                      spike_screen=dict(facts["spike_screen"], rule="spec 3.1 Step 2: water-level variables only (S and TWLd set missing "
                                        "at every mouth on the two dates); discharge not screened, no missing day (asserted)"),
                      display_rules=dict(open_marker="panels k and l: open marker where concentration_R < %g" % R_WEAK,
                                         k_range="panel k: %g month beyond the earliest and the latest mean date" % K_MARGIN,
                                         l_range="panel l: %g to %g" % L_RANGE),
                      library_log="p2lib log lines routed to %s (not to logs/p2lib_*.log)" % log_path)
    vals_rec = FI.write_values(df, NAME, k, SCRIPT, scope, DEFINITIONS, facts["inputs"], tables_dir=tables_dir, extra=extra_meta)
    log("values table %s (%s rows)" % (vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"])))
    vals = pd.read_csv(vals_rec["csv"], dtype={"hyriv": "Int64", "month": "Int64", "wy_pos": "Int64", "heat_row": "Int64", "n": "Int64"},
                       keep_default_na=True)
    assert len(vals) == len(df)

    FI.apply_paper_style()
    fig = FI.new_figure("full", HEIGHT_CM)
    axes_top, axes_mid, legs, leg_labels = draw_rows12(fig, vals, facts, log)
    axes3, heat, blocks = draw_row3(fig, vals, facts, log)
    for ax in axes3[:2]:
        FI.rasterise_dense(ax)
    FI.outer_frame(fig)
    frame = MH.assert_clear_of_frame(fig, log=log)
    overlap = assert_no_text_overlap(fig, log)
    clear = texts_clear_of_axes(fig, axes_top + axes_mid + list(axes3[:4]) + [axes3[6]], log)
    letters = letter_checks(fig, axes_top + axes_mid, log)
    legc = legend_clear(fig, legs, axes_top + axes_mid + list(axes3[:4]) + [axes3[6]], log)
    mclear = markers_clear_of_frames(fig, list(axes3[2:4]), log)
    rec = FI.save_figure(fig, NAME, figures_dir=figures_dir, log=log, expect_width_cm="full", metadata=dict(Author="Anonymous"))
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)
    for key in ("png", "pdf", "notes"):
        rec[key] = str(rec[key]).replace("\\", "/")
    imgs = pdf_images(rec["pdf"])
    log("PDF embedded images: %d (%s)" % (len(imgs), "; ".join("%d x %d px over %.2f x %.2f cm" % i for i in imgs)))

    # ---------------------------------------------------------------------------------------- notes (facts only)
    def f1(v):
        return "%.1f" % v

    def share_line(panel, cid, v, s, **kw):
        return " ".join(f1(x) for x in series12(vals, panel=panel, config_id=cid, variable=v, sea_r2=s, **kw))

    cf = facts["configs"]
    drawn = []
    drawn.append("rows 1 and 2, one column per sea (Black Sea, Sea of Marmara, Aegean Sea, Mediterranean Sea; column title with the sea colour "
                 "square); x axis the 12 months of the water year September to August (letters S O N D J F M A M J J A); y axis 0 to 30 % "
                 "labelled 0, 10, 20 and 30 in the left column, grey guides at 10 and 20 %; y labels Share of discharge events (%) and "
                 "Share of water-level events (%); values are the mean over the mouths of the sea of the share of the mouth's events that "
                 "fall in the month (quantity share_mouth_mean of the values table)")
    drawn.append("legend lines above the column titles, outside every panel: heading 'Discharge:' with the entries %s (teal bars, olive "
                 "dashed line with squares, wine dotted line with triangles); heading 'Water level:' with the entries %s (rose bars, black "
                 "line with open circles)" % (
                     " and ".join("'%s'" % t_ for t_ in leg_labels["discharge"]), " and ".join("'%s'" % t_ for t_ in leg_labels["water_level"])))
    drawn.append("(a) to (d) discharge events: bars MERRA-2 (configuration S00, water years 1981 to 2023 = 1 September 1981 to 31 August "
                 "2024, set A: %s mouths); dashed line ERA5 (S02, water years 1997 to 2022 = 1 September 1997 to 31 August 2023, set A: %s "
                 "mouths); dotted line GloFAS v4 (S03, water years 1981 to 2023, set-A mouths paired with a GloFAS reach: %s mouths)" % (
                     ", ".join("%s %d" % (FI.sea_display(s), cf["S00"]["mouths_by_sea"][s]) for s in SEAS),
                     ", ".join("%s %d" % (FI.sea_display(s), cf["S02"]["mouths_by_sea"][s]) for s in SEAS),
                     ", ".join("%s %d" % (FI.sea_display(s), cf["S03"]["mouths_by_sea"][s]) for s in SEAS)))
    for j, s in enumerate(SEAS):
        drawn.append("%s %s, shares in %% September to August: MERRA-2 %s; ERA5 %s; GloFAS v4 %s" % (
            LETTERS_TOP[j], FI.sea_display(s), share_line(LETTERS_TOP[j][1], "S00", "Q", s), share_line(LETTERS_TOP[j][1], "S02", "Q", s),
            share_line(LETTERS_TOP[j][1], "S03", "Q", s)))
    ctrl = vals[vals.panel == "control_not_drawn"]
    for s in SEAS:
        a = " ".join(f1(x) for x in series12(ctrl, config_id="S01", variable="Q", sea_r2=s))
        b = " ".join(f1(x) for x in series12(ctrl[ctrl.mouth_set.str.startswith("glofas_paired")], config_id="S00", variable="Q", sea_r2=s))
        drawn.append("control rows, not drawn (panel control_not_drawn), %s, shares in %% September to August: MERRA-2 on W2 (S01, water "
                     "years 1997 to 2022, %d mouths) %s; MERRA-2 on W1 at the %d GloFAS-paired mouths of the sea (S00 events) %s" % (
                         FI.sea_display(s), cf["S01"]["mouths_by_sea"][s], a, facts["control_paired_mouths_by_sea"][s], b))
    drawn.append("(e) to (h) water-level events at the P1 station of the set-A mouths (S00, water years 1981 to 2023): bars S (surge_dmax), "
                 "line TWLd (total water level without the annual level rise)")
    for j, s in enumerate(SEAS):
        drawn.append("%s %s, shares in %% September to August: S %s; TWLd %s" % (
            LETTERS_MID[j], FI.sea_display(s), share_line(LETTERS_MID[j][1], "S00", "S", s), share_line(LETTERS_MID[j][1], "S00", "TWLd", s)))

    def top2(panel, cid, v, s):
        x = series12(vals, panel=panel, config_id=cid, variable=v, sea_r2=s)
        o = np.argsort(-x, kind="stable")[:2]
        return "%s %.1f, %s %.1f" % (MON3_WY[o[0]], x[o[0]], MON3_WY[o[1]], x[o[1]])

    drawn.append("largest and second-largest month of every drawn line or bar series (share in %): " + "; ".join(
        "%s %s %s" % (LETTERS_TOP[j] if v == "Q" else LETTERS_MID[j], lab, top2(LETTERS_TOP[j][1] if v == "Q" else LETTERS_MID[j][1], cid, v, s))
        for grp in ((("S00", "Q", "MERRA-2"), ("S02", "Q", "ERA5"), ("S03", "Q", "GloFAS v4")), (("S00", "S", "S"), ("S00", "TWLd", "TWLd")))
        for j, s in enumerate(SEAS) for cid, v, lab in grp))
    drawn.append("events: %s MERRA-2 discharge events (S00), %s MERRA-2 on W2 (S01, not drawn), %s ERA5, %s GloFAS v4; %s S events and %s "
                 "TWLd events (S00)" % (
                     FI.fmt_thousands(cf["S00"]["q_events"]), FI.fmt_thousands(cf["S01"]["q_events"]), FI.fmt_thousands(cf["S02"]["q_events"]),
                     FI.fmt_thousands(cf["S03"]["q_events"]), FI.fmt_thousands(cf["S00"]["S_events"]), FI.fmt_thousands(cf["S00"]["TWLd_events"])))
    # heat maps
    hv = sel(vals, panel="i", quantity="event_share")
    over = hv[hv.value > HEAT_VMAX].sort_values("value", ascending=False)
    drawn.append("(i) heat map of the monthly share (%%) of the MERRA-2 discharge events of each of the %d set-A mouths (S00), one row per "
                 "mouth, (j) the same for the S events; shared colour map %s from 0 to %g %% with an extended maximum (triangle at the "
                 "right end of the colour bar below (i) and (j), label Share of events (%%)); cells above %g %% take the colour of the "
                 "triangle; the two maps are rasterised at 300 dpi in the PDF" % (len(facts["row_order"]), CMAP_SHARE, HEAT_VMAX, HEAT_VMAX))
    drawn.append("(i) cells above %g %%: %d of %s: %s" % (HEAT_VMAX, len(over), FI.fmt_thousands(heat["i"].size), "; ".join(
        "row %d %s (HYRIV %d), %s %.1f %%" % (int(r.heat_row), r.name_tr, int(r.hyriv), MON3_CAL[int(r.month) - 1], r.value) for r in over.itertuples())))
    drawn.append("(i) largest cell %.1f %%, 95th percentile of the cells %.1f %%, cells above 25 %%: %d; (j) largest cell %.1f %%, 95th "
                 "percentile %.1f %%; (j) has no cell above %g %%; the shares of every row sum to 100 %%" % (
                     heat["i"].max(), np.percentile(heat["i"], 95), int((heat["i"] > 25).sum()), heat["j"].max(), np.percentile(heat["j"], 95),
                     HEAT_VMAX))
    ro = pd.DataFrame(facts["row_order"])
    mar = ro.iloc[blocks["starts"]["Marmara"]:blocks["ends"]["Marmara"]]
    drawn.append("rows of (i) to (l): set-A mouths grouped by sea (sea colour strip left of (i); white gaps of 0.8 row between the sea "
                 "blocks; half-row margin at the top and bottom), then ordered by mouth longitude west to east (Black Sea, Sea of Marmara, "
                 "Mediterranean Sea) or by mouth latitude north to south (Aegean Sea) (heat_row and y_row of the values table); sea labels "
                 "left of the strip ('Black Sea', 'Marmara' (two lines, v2 three), 'Aegean Sea', 'Mediterranean Sea') give this order as "
                 "W to E or N to S. Ordering by longitude mixes the two shores of the Sea of Marmara: "
                 "row %s on the north shore (%s), rows %s on the south shore (%s)" % (
                     ", ".join(str(int(r.row)) for r in mar.itertuples() if r.lat > MARMARA_MID_LAT),
                     "; ".join("%d, %.3f E, %.3f N" % (r.hyriv, r.lon, r.lat) for r in mar.itertuples() if r.lat > MARMARA_MID_LAT),
                     ", ".join(str(int(r.row)) for r in mar.itertuples() if r.lat <= MARMARA_MID_LAT),
                     "%.3f to %.3f N" % (mar.lat[mar.lat <= MARMARA_MID_LAT].min(), mar.lat[mar.lat <= MARMARA_MID_LAT].max())))
    drawn.append("mouths named at the right of (l) with grey leader lines to their rows (7 pt): %s" % "; ".join(
        "%s (row %d, %d)" % (n["name"], n["row"], n["hyriv"]) for n in blocks["named"]))
    # circular timing
    tq = sel(vals, panel="k", variable="Q").set_index("hyriv")
    ts = sel(vals, panel="k", variable="S").set_index("hyriv")
    Rq = sel(vals, panel="l", variable="Q").set_index("hyriv")
    Rs = sel(vals, panel="l", variable="S").set_index("hyriv")
    dq = sel(vals, quantity="mean_day", config_id="S00", variable="Q").set_index("hyriv")
    ds = sel(vals, quantity="mean_day", config_id="S00", variable="S").set_index("hyriv")
    dmon = np.array([circ_months(tq.loc[h, "value"], ts.loc[h, "value"]) for h in tq.index])
    dday = np.array([circ_days(dq.loc[h, "value"], ds.loc[h, "value"]) for h in tq.index])
    drawn.append("(k) circular mean date of the events of each mouth (Burn 1997; Blöschl et al. 2017; quantity mean_timing), title 'Mean "
                 "date': teal circle (%.1f pt) MERRA-2 discharge, rose square (%.1f pt, drawn on top of the circle) S, joined by a grey "
                 "line; filled markers with a black edge (%.1f pt) where R is %g or more, open markers (white face, edge %.1f pt in the "
                 "marker colour) where R < %g; x axis from %.3f to %.3f months after 1 September (%s to %s), i.e. %g month beyond the "
                 "earliest and the latest mean date, not rounded to whole months; tick marks and light grey guides at the month "
                 "boundaries %s; month letters at the middle of the visible part of each month showing at least %g month (%s); x label "
                 "Month" % (
                     MS_Q, MS_S, MEW, R_WEAK, MEW_OPEN, R_WEAK, blocks["k_lo"], blocks["k_hi"], wy_pos_date(blocks["k_lo"]),
                     wy_pos_date(blocks["k_hi"]), K_MARGIN, ", ".join(wy_pos_date(b) for b in blocks["k_bounds"]), K_LABEL_MIN,
                     ", ".join("%s at %.2f" % (l_, p_) for l_, p_ in blocks["k_letters"])))
    drawn.append("(k) Q minus S mean date (circular): within one month at %d of %d mouths, within half a month at %d; median %+.2f month "
                 "(%+.0f d), range %+.2f to %+.2f month; Q later than S at %d mouths" % (
                     int((np.abs(dmon) <= 1.0).sum()), dmon.size, int((np.abs(dmon) <= 0.5).sum()), np.median(dmon), np.median(dday),
                     dmon.min(), dmon.max(), int((dmon > 0).sum())))
    per_sea = []
    for s in SEAS:
        hs = [h for h in tq.index if tq.loc[h, "sea_r2"] == s]
        lo_q = min(hs, key=lambda h: tq.loc[h, "value"])
        hi_q = max(hs, key=lambda h: tq.loc[h, "value"])
        lo_s = min(hs, key=lambda h: ts.loc[h, "value"])
        hi_s = max(hs, key=lambda h: ts.loc[h, "value"])
        dm = np.array([circ_months(tq.loc[h, "value"], ts.loc[h, "value"]) for h in hs])
        per_sea.append("%s (%d mouths): Q %s to %s, S %s to %s, median Q minus S %+.2f month; R of Q %.2f to %.2f (median %.2f), R of S "
                       "%.2f to %.2f (median %.2f)" % (
                           FI.sea_display(s), len(hs), tq.loc[lo_q, "date_label"], tq.loc[hi_q, "date_label"], ts.loc[lo_s, "date_label"],
                           ts.loc[hi_s, "date_label"], np.median(dm), Rq.loc[hs, "value"].min(), Rq.loc[hs, "value"].max(),
                           Rq.loc[hs, "value"].median(), Rs.loc[hs, "value"].min(), Rs.loc[hs, "value"].max(), Rs.loc[hs, "value"].median()))
    drawn.append("(k) and (l) by sea, mean dates as day and month: " + "; ".join(per_sea))
    drawn.append("(l) concentration R of the same event sets (quantity concentration_R, 0 to 1; 1 = all events on one date), title "
                 "'Concentration': same markers (open where R < %g) and grey link line; x axis %.2f to %.2f with ticks %s; dashed grey "
                 "guide at R = %g (the open-marker limit), light grey guides at %s; x label R (italic). All mouths: R of Q %.2f to %.2f "
                 "(median %.2f), R of S %.2f to %.2f (median %.2f)" % (
                     R_WEAK, L_RANGE[0], L_RANGE[1], ", ".join("%g" % t_ for t_ in L_TICKS), R_WEAK,
                     " and ".join("%g" % t_ for t_ in L_TICKS if abs(t_ - R_WEAK) > 1e-9), Rq.value.min(), Rq.value.max(),
                     Rq.value.median(), Rs.value.min(), Rs.value.max(), Rs.value.median()))
    weak_rows = []
    for lab, tab in (("Q", Rq), ("S", Rs)):
        w = tab[tab.value < R_WEAK]
        weak_rows.append("%s at %d of %d mouths (%s)" % (lab, len(w), len(tab), ", ".join(
            "row %d %s R %.2f" % (int(r.heat_row), r.name_tr, r.value) for r in w.sort_values("heat_row").itertuples())))
    assert (len(Rq[Rq.value < R_WEAK]), len(Rs[Rs.value < R_WEAK])) == (blocks["weak_q"], blocks["weak_s"])
    drawn.append("open markers in (k) and (l) (R < %g): %s" % (R_WEAK, "; ".join(weak_rows)))
    drawn.append("key below (k) and (l): filled teal circle Discharge (MERRA-2), filled rose square Surge (S), then an open circle and an "
                 "open square with 'Open: R < %g' (R italic), at the marker sizes of (k) and (l)" % R_WEAK)
    drawn.append("short black tick marks (2.2 pt, outward) on the right edge of (i), (j), (k) and (l) at the rows of the %d mouths named "
                 "right of (l); no other y ticks in (i) to (l)" % len(blocks["named"]))
    row_lines = []
    for r in sel(vals, panel="k", variable="Q").sort_values("heat_row").itertuples():
        h = r.hyriv
        row_lines.append("%d %s (HYRIV %d): Q %s, R %.2f; S %s, R %.2f" % (int(r.heat_row), r.name_tr, int(h), tq.loc[h, "date_label"],
                                                                     Rq.loc[h, "value"], ts.loc[h, "date_label"], Rs.loc[h, "value"]))
    drawn.append("(k) and (l) rows (heat_row name (HYRIV id): mean date and R of Q and S): " + "; ".join(row_lines))
    sp = facts["spike_screen"]
    drawn.append("whole-date spike screen (spec 3.1 Step 2) as applied by p2lib.runner.load_series: S and TWLd are missing at all %d set-A "
                 "mouths on %s (%s missing cells each in W1); these days are left out of u_H and count as non-exceedances in the runs "
                 "declustering; discharge is not screened and has %d missing cells (asserted in the run)" % (
                     sp["mouths"], " and ".join(sp["dates"]), FI.fmt_thousands(sp["water_level_missing_cells"]["S"]), sp["discharge_missing_cells"]))
    drawn.append("event definitions (identical in every panel): per mouth u_X = empirical 0.95 quantile of the series over all valid days "
                 "of the configuration's window (p2lib.events.dependence_thresholds); discharge clusters by intervals declustering "
                 "(p2lib.events.decluster method 'intervals', kernel events.intervals_peaks, Ferro and Segers 2003); water-level clusters "
                 "by runs declustering with r_H = 3 d (p2lib.events.decluster method 'runs', kernel events.runs_peaks); the event is the "
                 "cluster peak day and its month is the calendar month of that day; these are the calls of events.mouth_chain at the fixed "
                 "threshold with intervals declustering; no joint event and no dependence statistic was computed")
    drawn.append("circular statistics (computed in this script from the peak days): theta_i = 2 pi D_i / m_i with D_i the day of year of "
                 "the peak day (1 January = 1) and m_i = 365 or 366; mean date = atan2(mean sin, mean cos) x 365.25 / (2 pi); R = length "
                 "of the mean vector; the mean date is drawn at the middle of its day on a month axis of a 365.25-day year (February "
                 "28.25 d), 0 = 1 September")
    drawn.append("series and configurations: p2lib.runner.gate_real_data (D9 flag %s) then p2lib.runner.load_series(series v2, cfg, "
                 "phase 'P2') with cfg p2lib.runner.PRIMARY (S00, config_int %d: member merra2, window W1, water years, P1 station, "
                 "level_dep S, level_rp TWLd, p 0.95, fixed threshold, r_H 3, intervals, whole-date screen, set A, r2 sea labels), "
                 "p2lib.runner.config_by_id('S01') (config_int %d: MERRA-2, W2; control rows only), config_by_id('S02') (config_int %d: "
                 "ERA5, W2) and config_by_id('S03') (config_int %d: GloFAS v4, W1, mouth set glofas_paired); TWLd events use the TWLd_p1 "
                 "array of the same S00 load (the dependence variable of configuration S08); the discharge events of S00 are identical "
                 "with S and with TWLd (asserted)" % (
                     PAPER1_SUBMITTED, cf["S00"]["config_int"], cf["S01"]["config_int"], cf["S02"]["config_int"], cf["S03"]["config_int"]))
    drawn.append("values table of every drawn number: %s (%s rows, SHA-256 %s) with meta %s" % (
        vals_rec["csv"], FI.fmt_thousands(vals_rec["n_rows"]), vals_rec["sha256"][:16], vals_rec["meta"]))
    counts = dict(set_a_mouths=cf["S00"]["mouths"], era5_mouths=cf["S02"]["mouths"], glofas_paired_mouths=cf["S03"]["mouths"],
                  days_w1=cf["S00"]["days"], days_w2=cf["S02"]["days"], water_years_w1=cf["S00"]["water_years"], water_years_w2=cf["S02"]["water_years"],
                  events_q_merra2=cf["S00"]["q_events"], events_q_merra2_w2_control=cf["S01"]["q_events"], events_q_era5=cf["S02"]["q_events"],
                  events_q_glofas=cf["S03"]["q_events"], events_s=cf["S00"]["S_events"], events_twld=cf["S00"]["TWLd_events"],
                  heat_rows=len(facts["row_order"]), heat_cells_above_30pct=len(over), mean_date_q_s_within_one_month=int((np.abs(dmon) <= 1.0).sum()),
                  mouths_named=len(blocks["named"]), panels=12, pdf_embedded_images=len(imgs),
                  open_markers_q_r_below_0_3=blocks["weak_q"], open_markers_s_r_below_0_3=blocks["weak_s"])
    for s in SEAS:
        counts["set_a_mouths_%s" % s.replace(" ", "_").lower()] = cf["S00"]["mouths_by_sea"][s]
        counts["glofas_paired_mouths_%s" % s.replace(" ", "_").lower()] = cf["S03"]["mouths_by_sea"][s]
    counts = {k_: FI.fmt_thousands(v_) for k_, v_ in counts.items()}          # thousands separators (15,706) in the notes
    colours = {"MERRA-2": COL_Q["MERRA-2"], "ERA5": COL_Q["ERA5"], "GloFAS v4": COL_Q["GloFAS v4"], "Surge (S)": COL_S, "TWLd": COL_TWLD}
    colours.update({FI.sea_display(s): FI.sea_colour(s) for s in SEAS})
    n_routed = len(routed)
    if args.scratch:
        report = C.fresh(C.TOOL_CACHE_ROOT + "/ijc_fig03_dev/p2_ijc_fig_checks_%s_v%d.csv" % (NAME, rec["version"]))
    else:
        report = C.fresh(os.path.join(C.REVIEW, "p2_ijc_fig_checks_%s_v%d.csv" % (NAME, rec["version"]))).replace("\\", "/")
    at_save = rec["ijc_checks"]
    extra = dict(widths_ijc_cm="8.3 single column and 17.0 full width, provisional (spec r9, retarget section, consequence 2); spec r9 "
                               "names no intermediate width (the style layer and the checker also accept 12.0 cm; not used here)",
                 widths_status="provisional pending the author: 8.3 cm single column and 17.0 cm full width "
                               "(design_spec_paper2_2026-09-11_r9.md, section Layout revision, "
                               "consequence 2)",
                 ijc_file_checks="PNG, PDF and this notes file: %s (code/88_p2_ijc_fig_checks.py through FI.check_files; report %s; run by "
                                 "the script on a draft of this file that differs only in this count, then repeated on the delivered "
                                 "files with the same counts); PNG and PDF only, at export by FI.save_figure before the notes existed: "
                                 "%d fail, %d warn, %d pass, %d info" % (
                                     TALLY_MARK, report, at_save["fail"], at_save["warn"], at_save["pass"], at_save["info"]),
                 version_note=VERSION_NOTE,
                 changes_from_v2="(k) x range %g month beyond the extreme mean dates, not rounded to whole months (v2: 3 to 8, 1 Dec to 1 "
                                 "May), month letters at the middle of the visible part of each month and tick marks at the month "
                                 "boundaries; (l) x range %g to %g (v2: 0 to 1), ticks 0.3, 0.5 and 0.7, dashed guide at R = %g; open "
                                 "markers where R < %g; square (2.5 pt) on top of the circle (3.0 pt) (v2: circle 3.2 pt on top of square "
                                 "2.8 pt); tick marks at the rows of the named mouths on the right edge of (i) to (l); (k) title 'Mean "
                                 "date' (v2 'Mean timing'); Sea of Marmara row label in two lines; mouth count in every discharge legend "
                                 "entry; (k) moved 0.12 cm left, (l) 1.55 cm wide (v2 1.30 cm), names column from 14.69 cm (v2 14.56 cm); "
                                 "spike-screen scope stated (water level only) in the values meta and the notes; spec widths only; "
                                 "checker tally of the delivered files in the notes; panels (a) to (j) and all plotted values unchanged" % (
                                     K_MARGIN, L_RANGE[0], L_RANGE[1], R_WEAK, R_WEAK),
                 changes_from_v1="peak month panel replaced by circular mean timing (k) and concentration R (l); heat-map scale 0 to 30 % "
                                 "with an extended maximum (v1: 0 to 50 %); white gaps between the sea blocks and half-row margins; W to E "
                                 "and N to S in the sea labels; ten mouths named; 0.40 cm between rows 1 and 2 with the 30 % tick "
                                 "labelled; two legend lines with periods and mouth counts; control rows S01 and S00 at the paired "
                                 "mouths in the values table; p2lib log lines routed to the item log",
                 layout_cm=("rows 1 and 2: 4 panels %.2f x %.2f cm from x %.2f cm, bottoms at %.2f and %.2f cm; row 3: heat maps %.2f x %.2f "
                            "cm from x %.2f cm, (k) %.2f cm wide from x %.2f cm, (l) %.2f cm wide from x %.2f cm, bottom at %.2f cm; row "
                            "pitch %.3f cm (%.2f pt); figure 17.00 x %.2f cm" % (
                                PW, PH, X0_TOP, Y_ROW1, Y_ROW2, PW3, PH3, X_I, PWK, X_K, PWL, X_L, Y_ROW3, blocks["row_cm"],
                                blocks["row_cm"] / 2.54 * 72.0, HEIGHT_CM)),
                 frame_clearance=json.dumps(frame), text_overlaps=json.dumps(overlap), free_texts_clear_of_panels=json.dumps(clear),
                 letters_over_data=json.dumps(letters), legend_outside_panels=json.dumps(legc), markers_clear_of_frames=json.dumps(mclear),
                 rasterised_in_pdf="heat maps (i) and (j) and the colour-bar gradient: %d embedded images (%s); the DPI row of the file "
                                   "check counts only images of at least 0.5 cm in both directions, so it omits the colour-bar gradient "
                                   "(%.2f cm high)" % (len(imgs), "; ".join("%s x %s px over %.2f x %.2f cm" % (
                                       FI.fmt_thousands(i[0]), FI.fmt_thousands(i[1]), i[2], i[3]) for i in imgs), CBAR_H),
                 month_order="water year: September to August (spec 2.5)", gate_g2="descriptive statistics of the inputs only; no P2 or P3 result",
                 d9_gate="p2lib.runner.gate_real_data with paper1_submitted %s; outputs to tables/IJC/figvalues and figures/IJC" % PAPER1_SUBMITTED,
                 library_log="%d p2lib log lines of this run went to %s (tagged 'routed'); this run wrote nothing to logs/p2lib_runner.log "
                             "or logs/p2lib_events.log" % (n_routed, log_path),
                 terms_for_the_caption="W1 (water years 1981 to 2023) and W2 (1997 to 2022), with water years starting on 1 September; the "
                                       "legend periods are water years: 1981 to 2023 = 1 September 1981 to 31 August 2024, 1997 to 2022 = "
                                       "1 September 1997 to 31 August 2023; set A (59 mouths) and the 34 GloFAS-paired mouths; P1 station; "
                                       "S (daily maximum surge) and TWLd (total water level without the annual level rise); event (0.95 "
                                       "quantile, declustering; spike dates missing in the water level only); circular mean date and R "
                                       "(Burn 1997; Blöschl et al. 2017); open markers in (k) and (l): R < %g; tick marks at the rows of the "
                                       "named mouths" % R_WEAK,
                 references_method="Burn D H (1997) Journal of Hydrology 202, 212 to 230; Blöschl G et al. (2017) Science 357, 588 to 590; "
                                   "Ferro C A T and Segers J (2003) Journal of the Royal Statistical Society B 65, 545 to 556",
                 runtime_s=round(time.time() - T0, 1))
    log("numba cache of this run: %s" % os.environ.get("NUMBA_CACHE_DIR", ""))
    notes, s_files, rep_path = write_notes_checked(
        rec, drawn, log, report, data_files=[C.OUTPUTS["MOUTH_SERIES_V2"], C.OUTPUTS["OUTLETS_MASTER_V4"], C.OUTPUTS["TIDE_P99"]],
        counts=counts, colours=colours, colormaps=[CMAP_SHARE], layout_checks=None, script=SCRIPT, extra=extra, values=vals_rec)
    rec["ijc_checks_delivered"] = s_files
    rec["ijc_report"] = rep_path
    log("notes %s; PNG %s (%s x %s px), PDF %s (%s bytes), text %.1f to %.1f pt; %.1f s" % (
        notes, rec["png"], FI.fmt_thousands(rec["png_px"][0]), FI.fmt_thousands(rec["png_px"][1]), rec["pdf"], FI.fmt_thousands(rec["pdf_bytes"]),
        rec["fs_min_drawn"], rec["fs_max_drawn"], time.time() - T0))
    log("p2lib log lines routed to this log: %d" % len(routed))
    log("=== done")
    return rec


MONTH_NAMES_FULL = ("September", "October", "November", "December", "January", "February", "March", "April", "May", "June", "July", "August")

if __name__ == "__main__":
    main()
