"""85_p2_fig02_water_level_components.py  Figure 2 of this study (compound flood drivers at the river mouths of Türkiye):
water-level components at the P1 stations of the set B mouths.

Purpose
  Draw figures/fig02_water_level_components_v<k>.png (300 dpi) and .pdf (vector, raster layers at 300 dpi, Arial embedded) at the
  two-column width of 12 cm (spec r7, section 6, figure 2; widths provisional per spec r7 "companion reconstruction submission and D9"), and write the
  factual notes file figures/fig02_water_level_components_v<k>_notes.md. Every drawn value is first written to the values table
  tables/p2_fig02_water_level_components_values_v<k>.csv (with a meta json) and the panels are drawn from that table after it is read
  back, so that every number in the figure is a number in a this study result file. No dependence statistic between discharge and water
  level is computed or drawn (D9 batch rule); the trends of panel (b) are ordinary least squares lines of single water-level series.

Panels (12 cm wide; fonts Arial, at least 6.5 pt; boxed panels; letters (a), (b), (c))
  (a) Level term L_y (m) per water year 1980 to 2023 (1 September y to 31 August y + 1; the water year is labelled by its start year)
      at the P1 station of every set B mouth with a tide series (59 distinct stations of 62 mouths), one thin line per station in the
      sea colour, and the median over the stations of each sea in bold. Source: L_p1_plain_m of cache/p2_mouth_series_v2.npz (script
      71, level_year_convention water, plain tide; G1-4; the median over the screened days of the water year), one column per mouth,
      deduplicated by P1 station (columns of mouths that share a station are asserted identical). Keys: sea colours in the upper left,
      line weights (thin: station, bold: sea median, valid for (a) and (b)) in the lower right.
  (b) Trends over the same water years as a slope chart in two boxed sub-panels: the ordinary least squares trend line of the annual
      mean of the screened daily maximum surge S_p1 (series v2; left, 60 stations) and of the annual maximum of the plain tide
      (tide_dmax_utide_plain minus coef_mean of cache/gtsm_tide_dmax_1980_2024_r2.npz, station column of the P1 station; right, 59
      stations), drawn as the straight line between its fitted values at water years 1980 and 2023, in metres as in (a). Thin line: one
      per distinct P1 station in the sea colour; bold line: the trend line of the sea median annual series (median over the stations of
      the sea per water year). The station and sea slopes (mm per year) are rows of the values table and lines of the notes. The level
      term is not drawn in (b) (its slope, 2.1 to 2.4 mm per year at every station, is in (a) as the rise of the lines); its
      per-station slope is written to the values table and to the notes as a fact.
  (c) The only tide p99 map of the paper: tide_p99_m of tables/p2_tide_p99_v1.csv (script 72; the 99th percentile over 1980 to
      2024 of tide_dmax_utide_plain minus coef_mean at the P1 station) at the mouth position of every set B mouth (63; the one mouth
      whose P1 station is outside the tide cache, İzmit 20597551, is drawn in the flag grey with the key entry "No tide"), on the sequential
      Scientific colour map batlow with the 0.15 m threshold of H4a marked on the colour bar (a black line through the bar and a
      bold tick label). Basemap without any border line (earlier layout map rule), EMODnet land mask, sea names, colour bar and key on
      empty land outside Türkiye (pixel-level check, p2_map_helpers.check_layout).

Inputs (read only; paths from p2_config)
  OUTPUTS["OUTLETS_MASTER_V4"]      tables/p2_outlets_master_v4.csv (set_b, sea_r2, p1_station, lon_mouth, lat_mouth, hyriv)
  OUTPUTS["MOUTH_SERIES_V2"]        cache/p2_mouth_series_v2.npz (water_year, level_years, L_p1_plain_m, S_p1, p1_station, hyriv)
  PATHS["TIDE_R2"] (p2_config)      cache/gtsm_tide_dmax_1980_2024_r2.npz (station_index, tide_dmax_utide_plain, coef_mean, dates)
  OUTPUTS["TIDE_P99"]               tables/p2_tide_p99_v1.csv (mouth rows: hyriv, p1_station, tide_p99_m)
  OUTPUTS["COAST_CACHE_V1"]         cache/p2_coast_box_v1.npz through p2_map_helpers.load_coast (built by the style layer)
Outputs (never overwritten; k is the first free version of the figure stem)
  tables/p2_fig02_water_level_components_values_v<k>.csv and _meta.json (long table: panel, quantity, sea, station, hyriv, water
  year, value, unit, n; the sea medians, the fitted trend values and the slopes are rows of the same table)
  figures/fig02_water_level_components_v<k>.png, .pdf, _notes.md
  logs/85_p2_fig02_water_level_components.log (timestamped lines)
Usage
  cd Paper2_RiverMouths; PYTHONIOENCODING=utf-8 python code/85_p2_fig02_water_level_components.py [--paper1-submitted 2026-09-11] [--scratch]
  Needs numpy, pandas, matplotlib 3.11, cmcrameri 1.8, Pillow, PyMuPDF and the this study modules p2_config, p2_figstyle, p2_map_helpers.

Decisions applied
  D9 (spec r7): companion reconstruction submitted on 11 September 2026; the flag --paper1-submitted records the date in the meta. G1-4: water-year
  level term (series v2). Colours: p2_figstyle (Scientific colour maps batlow, Crameri et al. 2020; Paul Tol muted set for the seas;
  none of the companion reconstruction palettes). Widths 12 cm and 8.3 cm provisional (spec r7). Captions are the author's text (D14): the notes file
  holds facts only.

Revisions
  v1 and v2 (11 September 2026): panel (b) was a strip plot of the station slopes (mm per year) with surge and tide on one axis; v2
  moved the edge tick labels clear of the outer frame. Script of that state: code/_prev/85_p2_fig02_water_level_components_pre_v3_2026-09-11.py.
  v3 (11 September 2026): panel (b) redrawn as the slope chart that the figure task names (the strip plot was neither a slope chart
  nor small multiples, and the tide slopes, at most 0.023 mm per year in size, sat on the zero line of the shared axis); a line-weight
  key in (a); the legend of (a) anchored to the measured right edge of the panel letter; a text overlap test of the chart panels;
  signed zeros no longer written in the notes.

  v4 (11 September 2026, figure fix round; script of the v3 state in code/_prev/85_p2_fig02_water_level_components_pre_v4_2026-09-11.py):
  the thin station lines of (a) and (b) at 0.45 pt and 60 % opacity (v3: 0.35 pt and 45 %, faint at print size: Aegean lines CIEDE2000
  9.3 against white under protanopia, Marmara 10.0 under tritanopia), with the distance of every blended sea colour to white asserted
  at 10 or more under normal vision and the three simulated deficiencies, and the line-weight key drawn with the same weight and
  opacity; the map (c) writes the Sea of Marmara in full, in two lines on Thracian land (the short form Marmara is gone from
  p2_map_helpers), asserted; the land raster keeps the Bosphorus and Dardanelles open on the exported raster (p2_map_helpers fix round).
  Values of the table are unchanged from v3.

Created 11 September 2026 (D9 round, figure batch; script number 85, numbers 79 to 82 in use by the analysis workflow, 83 the checker).
"""
import os
import sys
import json
import time
import argparse

import numpy as np
import pandas as pd

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass
_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _here)
import p2_config as C            # noqa: E402
import p2_figstyle as FS         # noqa: E402
import p2_map_helpers as MH      # noqa: E402

import matplotlib                # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D   # noqa: E402

NAME = "fig02_water_level_components"
SCRIPT = "code/85_p2_fig02_water_level_components.py"
LOGFILE = C.LOGS + "/85_p2_fig02_water_level_components.log"
YEARS = np.arange(1980, 2024)                     # water years 1980 to 2023 (1 September 1980 to 31 August 2024); equal to level_years
THRESHOLD_M = 0.15                                # H4a tide p99 threshold (spec 3.2 (b), 3.3)
CMAP_TIDE = FS.CMAP_USES["tide_p99"]              # batlow
VMIN, VMAX = 0.0, 0.26                            # colour range of (c); the set B maximum is 0.2561 m (Ceyhan, station 2042)
CBAR_TICKS = (0.0, 0.1, 0.15, 0.2)
WIDTH_CM = FS.WIDTH_TWO_COL_CM
HEIGHT_CM = 10.9
CM = FS.CM
LW_STATION, ALPHA_STATION, LW_MEDIAN = 0.45, 0.60, 1.3                  # v4: thin lines 0.45 pt at 60 % (v3: 0.35 pt at 45 %)
LINE_CVD_MIN = 10.0                                                        # v4: CIEDE2000 of every blended thin-line colour against white
# axes rectangles (x0, y0, width, height) in cm from the lower left corner of the 12 x 10.9 cm figure
RECT_A = (1.24, 6.85, 4.15, 3.75)
RECT_BS = (6.62, 6.85, 1.95, 3.75)                # (b) left: annual mean surge
RECT_BT = (9.52, 6.85, 1.95, 3.75)                # (b) right: annual maximum tide
B_SPEC = {"surge": dict(label="Annual mean surge (m)", ylim=(0.0, 0.06), yticks=(0.0, 0.02, 0.04, 0.06), fmt="%.2f"),
          "tide": dict(label="Annual maximum tide (m)", ylim=(0.0, 0.30), yticks=(0.0, 0.1, 0.2, 0.3), fmt="%.1f")}


def cm_rect(fig, x0, y0, w, h):
    """add_axes rectangle from a box in cm measured from the lower left corner of the figure."""
    W, H = fig.get_size_inches()[0] * 2.54, fig.get_size_inches()[1] * 2.54
    return [x0 / W, y0 / H, w / W, h / H]


def thin_line_cvd(log):
    """CIEDE2000 between white and each sea colour blended over white at ALPHA_STATION, under normal vision and the three simulated
    deficiencies (p2_cvd); asserts LINE_CVD_MIN and returns {sea: {kind: value}}."""
    import p2_cvd
    from matplotlib.colors import to_rgb
    white = np.ones(3)
    out = {}
    for sea in FS.SEA_ORDER:
        mix = ALPHA_STATION * np.array(to_rgb(FS.sea_colour(sea))) + (1.0 - ALPHA_STATION) * white
        out[FS.sea_display(sea)] = {k: round(float(p2_cvd.delta_e_2000(p2_cvd.rgb_to_lab(p2_cvd.simulate(mix, k)), p2_cvd.rgb_to_lab(p2_cvd.simulate(white, k)))), 2)
                                    for k in p2_cvd.KINDS}
    worst = min(min(v.values()) for v in out.values())
    log("thin lines at %.2f opacity against white, CIEDE2000 worst %.2f: %s" % (ALPHA_STATION, worst, out))
    assert worst >= LINE_CVD_MIN, "a thin station line is too faint against white: %s" % out
    return out


def ols_fit(years, values):
    """Ordinary least squares line of values against the water year (numpy polyfit degree 1): (slope per year, fitted value at the
    first year, fitted value at the last year); NaN triple when fewer than 10 finite values."""
    y = np.asarray(years, float); v = np.asarray(values, float); ok = np.isfinite(v)
    if ok.sum() < 10:
        return float("nan"), float("nan"), float("nan")
    c = np.polyfit(y[ok], v[ok], 1)
    f0, f1 = float(np.polyval(c, y[0])), float(np.polyval(c, y[-1]))
    assert abs((f1 - f0) - c[0] * (y[-1] - y[0])) < 1e-9
    return float(c[0]), f0, f1


def annual(x, wy, years, how):
    out = np.full(len(years), np.nan)
    for k, y in enumerate(years):
        v = x[wy == y]
        v = v[np.isfinite(v)]
        if v.size:
            out[k] = v.mean() if how == "mean" else v.max()
    return out


def fnum(v, nd):
    """fixed decimals without a signed zero ('-0.000' is written '0.000')."""
    s = "%.*f" % (nd, float(v))
    return s[1:] if s.startswith("-") and float(s) == 0.0 else s


# ------------------------------------------------------------------------------------------------ values table
def build_values(log):
    """Compute every drawn number from the inputs and return (long DataFrame, facts dict)."""
    p_master = C.OUTPUTS["OUTLETS_MASTER_V4"]; p_series = C.OUTPUTS["MOUTH_SERIES_V2"]; p_tide = C.PATHS["TIDE_R2"][0]; p_p99 = C.OUTPUTS["TIDE_P99"]
    for p in (p_master, p_series, p_tide, p_p99):
        if not os.path.exists(p):
            raise FileNotFoundError(p)
    m = pd.read_csv(p_master)
    z = np.load(p_series, allow_pickle=False)
    t = np.load(p_tide, allow_pickle=False)
    p99 = pd.read_csv(p_p99)
    assert (z["hyriv"] == m["hyriv"].values).all(), "series v2 mouth order differs from master v4"
    assert (z["p1_station"] == m["p1_station"].values).all(), "series v2 P1 stations differ from master v4"
    assert str(z["level_year_convention"]) == "water", "series v2 level years are not water years"
    assert (z["level_years"] == YEARS).all(), "level_years differ from 1980 to 2023"
    assert z["L_p1_plain_m"].shape == (len(YEARS), len(m)), "L_p1_plain_m is not water years x mouths: %s" % (z["L_p1_plain_m"].shape,)
    assert (t["dates"] == z["dates"]).all(), "tide cache dates differ from the series dates"
    wy = z["water_year"]; L = z["L_p1_plain_m"]; S = z["S_p1"]
    tsi = t["station_index"]; tide = t["tide_dmax_utide_plain"]; cmean = t["coef_mean"]
    b = m[m["set_b"] == 1].copy()
    assert len(b) == 63, len(b)
    p99m = p99[p99["row_type"] == "mouth"].set_index("hyriv")
    rows = []
    # (c) tide p99 per set B mouth
    for _, r in b.iterrows():
        v = p99m.loc[float(r["hyriv"]), "tide_p99_m"]
        rows.append(dict(panel="c", quantity="tide_p99", sea_r2=r["sea_r2"], p1_station=int(r["p1_station"]), hyriv=int(r["hyriv"]),
                         water_year=-1, value=float(v) if pd.notna(v) else np.nan, unit="m", lon=float(r["lon_mouth"]), lat=float(r["lat_mouth"])))
    # distinct P1 stations of set B in master-table order
    stations = []
    for st in b["p1_station"].tolist():
        if st not in stations:
            stations.append(int(st))
    st_mouths = {st: b.index[b["p1_station"] == st].tolist() for st in stations}
    st_sea = {st: b.loc[st_mouths[st][0], "sea_r2"] for st in stations}
    n_L = n_S = n_T = 0
    y0, y1 = int(YEARS[0]), int(YEARS[-1])
    for st in stations:
        idx = st_mouths[st]; i0 = idx[0]; sea = st_sea[st]; hy = ",".join(str(int(b.loc[i, "hyriv"])) for i in idx)
        for i in idx[1:]:
            assert np.array_equal(L[:, i], L[:, i0], equal_nan=True) and np.array_equal(S[:, i], S[:, i0], equal_nan=True), "shared station %d differs" % st
        base = dict(sea_r2=sea, p1_station=st, hyriv=hy)
        Ls = L[:, i0].astype(float)
        Sm = annual(S[:, i0].astype(float), wy, YEARS, "mean")
        if st in tsi:
            j = int(np.flatnonzero(tsi == st)[0])
            Tm = annual(tide[:, j].astype(float) - float(cmean[j]), wy, YEARS, "max")
        else:
            Tm = np.full(len(YEARS), np.nan)
        if np.isfinite(Ls).all():
            n_L += 1
            rows += [dict(base, panel="a", quantity="level_term", water_year=int(y), value=float(v), unit="m") for y, v in zip(YEARS, Ls)]
            rows.append(dict(base, panel="not_drawn", quantity="level_term_slope", water_year=-1, value=ols_fit(YEARS, Ls)[0] * 1000.0, unit="mm per year"))
        for ok_, ser, q_in, q in ((np.isfinite(Sm).all(), Sm, "surge_annual_mean", "surge"), (np.isfinite(Tm).all(), Tm, "tide_annual_max", "tide")):
            if not ok_:
                continue
            if q == "surge":
                n_S += 1
            else:
                n_T += 1
            sl, f0, f1 = ols_fit(YEARS, ser)
            rows += [dict(base, panel="b_input", quantity=q_in, water_year=int(y), value=float(v), unit="m") for y, v in zip(YEARS, ser)]
            rows.append(dict(base, panel="b", quantity=q + "_station_slope", water_year=-1, value=sl * 1000.0, unit="mm per year"))
            rows += [dict(base, panel="b", quantity=q + "_trend_fit", water_year=yy, value=f, unit="m") for yy, f in ((y0, f0), (y1, f1))]
    df = pd.DataFrame(rows)
    # sea medians over the stations: per water year for (a) and for the annual series of (b); trend line of that median series for (b)
    med = []
    for sea in FS.SEA_ORDER:
        a = df[(df.panel == "a") & (df.sea_r2 == sea)]
        for y, g in a.groupby("water_year"):
            med.append(dict(panel="a", quantity="level_term_sea_median", sea_r2=sea, p1_station=-1, hyriv="", water_year=int(y), value=float(g["value"].median()), unit="m", n=int(len(g))))
        for q_in, q in (("surge_annual_mean", "surge"), ("tide_annual_max", "tide")):
            g_in = df[(df.quantity == q_in) & (df.sea_r2 == sea)]
            ser = g_in.groupby("water_year")["value"].median(); nst = g_in.groupby("water_year")["value"].size()
            assert list(ser.index) == [int(y) for y in YEARS] and nst.nunique() == 1, (sea, q_in)
            n_ = int(nst.iloc[0])
            med += [dict(panel="b_input", quantity=q_in + "_sea_median", sea_r2=sea, p1_station=-1, hyriv="", water_year=int(y), value=float(v), unit="m", n=n_) for y, v in ser.items()]
            sl, f0, f1 = ols_fit(YEARS, ser.values)
            med.append(dict(panel="b", quantity=q + "_sea_median_slope", sea_r2=sea, p1_station=-1, hyriv="", water_year=-1, value=sl * 1000.0, unit="mm per year", n=n_))
            med += [dict(panel="b", quantity=q + "_trend_fit_sea_median", sea_r2=sea, p1_station=-1, hyriv="", water_year=yy, value=f, unit="m", n=n_) for yy, f in ((y0, f0), (y1, f1))]
        for q in ("surge_station_slope", "tide_station_slope", "level_term_slope"):
            g = df[(df.quantity == q) & (df.sea_r2 == sea)]
            med.append(dict(panel="not_drawn", quantity=q + "_median", sea_r2=sea, p1_station=-1, hyriv="", water_year=-1, value=float(g["value"].median()), unit="mm per year", n=int(len(g))))
    df = pd.concat([df, pd.DataFrame(med)], ignore_index=True)
    df["n"] = df["n"].astype("Int64")
    facts = dict(inputs={k: FS.file_facts(p) for k, p in (("master_v4", p_master), ("series_v2", p_series), ("tide_r2", p_tide), ("tide_p99_v1", p_p99))},
                 set_b_mouths=int(len(b)), set_b_by_sea={s: int((b["sea_r2"] == s).sum()) for s in FS.SEA_ORDER},
                 distinct_p1_stations=len(stations), stations_with_level_term=n_L, stations_with_surge=n_S, stations_with_tide=n_T,
                 stations_by_sea={s: int(sum(1 for st in stations if st_sea[st] == s)) for s in FS.SEA_ORDER},
                 stations_without_tide=[int(st) for st in stations if st not in tsi],
                 mouths_without_tide_p99=[int(r["hyriv"]) for _, r in b.iterrows() if pd.isna(p99m.loc[float(r["hyriv"]), "tide_p99_m"])],
                 water_years=[y0, y1], n_years=int(len(YEARS)))
    log("values: %d rows; set B %d mouths, %d distinct P1 stations (level term %d, surge %d, tide %d); mouths without tide p99 %s" % (
        len(df), len(b), len(stations), n_L, n_S, n_T, facts["mouths_without_tide_p99"]))
    return df, facts


def write_values(df, facts, k, args, log, tables_dir=None):
    tables_dir = tables_dir or C.TABLES
    stem = tables_dir + "/p2_fig02_water_level_components_values_v%d" % k
    p_csv, p_meta = stem + ".csv", stem + "_meta.json"
    n = 2
    while os.path.exists(p_csv) or os.path.exists(p_meta):                 # a table of this version left by a run that failed before the export: _r2, _r3 ... (house rule)
        p_csv, p_meta = "%s_r%d.csv" % (stem, n), "%s_r%d_meta.json" % (stem, n); n += 1
    cols = ["panel", "quantity", "sea_r2", "p1_station", "hyriv", "water_year", "value", "unit", "n", "lon", "lat"]
    df[cols].to_csv(p_csv, index=False, float_format="%.6f", encoding="utf-8")
    meta = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, figure=NAME, version=k, g0=C.G0, g1=C.G1,
                d9=dict(paper1_submitted=args.paper1_submitted, spec="design_spec_paper2_2026-09-11_r7.md, section companion reconstruction submission and D9"),
                scope="figure values only: level term per water year, annual mean surge, annual maximum plain tide, their OLS trend lines "
                      "(slopes and fitted values at the first and last water year) and sea medians, tide p99 per set B mouth; "
                      "no threshold, dependence statistic, null, copula or return period",
                definitions={
                    "water_year": "1 September y to 31 August y + 1, labelled by the start year y; water years 1980 to 2023 (44), equal to level_years of series v2",
                    "level_term": "L_p1_plain_m of series v2: median over the screened days of the water year of twl_dmax - surge_dmax - (tide_dmax_utide_plain - coef_mean) at the P1 station (m)",
                    "surge_annual_mean": "mean over the screened days of the water year of S_p1 (surge_dmax at the P1 station, whole-date spike exclusion) (m)",
                    "tide_annual_max": "maximum over the days of the water year of tide_dmax_utide_plain - coef_mean at the P1 station (m); the tide prediction has no screened days",
                    "*_station_slope, level_term_slope": "ordinary least squares slope of the 44 annual values of the station against the water year, in mm per year (numpy polyfit degree 1)",
                    "*_trend_fit": "value of that OLS line at water year 1980 and at water year 2023 (m): the end points of the thin lines of (b)",
                    "*_annual_mean_sea_median, *_annual_max_sea_median, level_term_sea_median": "median over the distinct P1 stations of the set B mouths of that sea per water year (n recorded)",
                    "*_sea_median_slope, *_trend_fit_sea_median": "OLS slope (mm per year) and fitted values at water years 1980 and 2023 (m) of the sea median annual series: the bold lines of (b)",
                    "*_station_slope_median, level_term_slope_median": "median over the stations of the sea of the station slopes (mm per year); recorded, not drawn",
                    "tide_p99": "tide_p99_m of tables/p2_tide_p99_v1.csv (script 72) at the mouth's P1 station; NaN where the station is outside the tide cache",
                    "panel": "a, b, c: drawn in that panel (the slopes of b are the tilts of the drawn lines); b_input: annual series behind the lines of b (not drawn); not_drawn: recorded, not drawn"},
                counts={k_: v for k_, v in facts.items() if k_ != "inputs"}, inputs=facts["inputs"],
                row_counts={q: int(n) for q, n in df.groupby("quantity").size().items()},
                revision="v3 form of panel (b): slope chart of the OLS trend lines (v1 and v2 of this table hold the strip-plot rows surge_mean_slope and tide_max_slope); "
                         "v4 of the figure draws the same rows (thin-line weight and opacity, sea label and land raster changed in the figure only)")
    with open(p_meta, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=1, ensure_ascii=False)
    log("wrote %s (%d rows) and %s" % (p_csv, len(df), p_meta))
    return p_csv, p_meta


# ------------------------------------------------------------------------------------------------ panels
def letter_right_axes(fig, ax):
    """right edge of the panel letter box of ax, in axes fraction (measured on the rendered figure)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    t = [t_ for t_ in ax.texts if t_.get_gid() == MH.GID_LETTER][-1]
    bb = t.get_bbox_patch().get_window_extent(ren)
    return float(ax.transAxes.inverted().transform((bb.x1, bb.y1))[0])


def draw_a(fig, ax, vals, log):
    a = vals[(vals.panel == "a") & (vals.quantity == "level_term")]
    med = vals[(vals.panel == "a") & (vals.quantity == "level_term_sea_median")]
    n_lines = 0
    for sea in FS.SEA_ORDER:
        col = FS.sea_colour(sea)
        for st, g in a[a.sea_r2 == sea].groupby("p1_station"):
            g = g.sort_values("water_year")
            ax.plot(g.water_year.values, g.value.values, color=col, linewidth=LW_STATION, alpha=ALPHA_STATION, zorder=2.0, solid_capstyle="round")
            n_lines += 1
    for sea in FS.SEA_ORDER:
        g = med[med.sea_r2 == sea].sort_values("water_year")
        ax.plot(g.water_year.values, g.value.values, color=FS.sea_colour(sea), linewidth=LW_MEDIAN, zorder=3.0, solid_capstyle="round")
    ax.set_xlim(YEARS[0] - 0.5, YEARS[-1] + 0.5); ax.set_ylim(-0.065, 0.10)
    assert a.value.min() > -0.065 and a.value.max() < 0.10, "level term outside the axis range"
    ax.set_xticks([1980, 1990, 2000, 2010, 2020]); ax.set_yticks([-0.05, 0.0, 0.05, 0.10])
    ax.set_xlabel("Water year", fontsize=FS.FS_LABEL, labelpad=1.5); ax.set_ylabel("Level term (m)", fontsize=FS.FS_LABEL, labelpad=2)
    ax.tick_params(labelsize=FS.FS_BASE)
    MH.box_panel(ax)
    x_leg = letter_right_axes(fig, ax) + 0.015
    handles = [Line2D([0], [0], color=FS.sea_colour(s), linewidth=LW_MEDIAN) for s in FS.SEA_ORDER]
    leg1 = ax.legend(handles, [FS.sea_display(s) for s in FS.SEA_ORDER], loc="upper left", bbox_to_anchor=(x_leg, 0.995), fontsize=FS.FS_LEGEND,
                     handlelength=1.4, borderpad=0.3, labelspacing=0.25, handletextpad=0.5, borderaxespad=0.2)
    leg1.set_zorder(6)
    ax.add_artist(leg1)
    grey = FS.NEUTRALS["reference"]
    h2 = [Line2D([0], [0], color=grey, linewidth=LW_STATION, alpha=ALPHA_STATION), Line2D([0], [0], color=grey, linewidth=LW_MEDIAN)]
    leg2 = ax.legend(h2, ["Station", "Sea median"], loc="lower right", fontsize=FS.FS_LEGEND,
                     handlelength=1.4, borderpad=0.3, labelspacing=0.25, handletextpad=0.5, borderaxespad=0.3)
    leg2.set_zorder(6)
    log("panel a: %d station lines, 4 sea medians, %d water years" % (n_lines, len(YEARS)))
    return dict(station_lines=n_lines, sea_medians=4, years=len(YEARS)), [leg1, leg2]


def draw_b(fig, ax_s, ax_t, vals, log):
    """slope chart: OLS trend lines between their fitted values at the first and the last water year, per station (thin) and of the sea
    median series (bold); left annual mean surge, right annual maximum tide."""
    counts = {}
    y0, y1 = int(YEARS[0]), int(YEARS[-1])
    for ax, q in ((ax_s, "surge"), (ax_t, "tide")):
        sp = B_SPEC[q]
        fit = vals[(vals.panel == "b") & (vals.quantity == q + "_trend_fit")]
        fitm = vals[(vals.panel == "b") & (vals.quantity == q + "_trend_fit_sea_median")]
        for x in (y0, y1):                                             # guides of the two ends (reference, not data)
            gl = ax.axvline(x, color=FS.NEUTRALS["grid"], linewidth=0.5, zorder=1.0)
            gl.set_gid(MH.GID_BASEMAP)
        for sea in FS.SEA_ORDER:
            col = FS.sea_colour(sea); n = 0
            for st, g in fit[fit.sea_r2 == sea].groupby("p1_station"):
                g = g.sort_values("water_year")
                assert list(g.water_year) == [y0, y1], (q, st)
                ax.plot(g.water_year.values, g.value.values, color=col, linewidth=LW_STATION, alpha=ALPHA_STATION, zorder=2.0, solid_capstyle="round")
                n += 1
            gm = fitm[fitm.sea_r2 == sea].sort_values("water_year")
            assert list(gm.water_year) == [y0, y1], (q, sea)
            ax.plot(gm.water_year.values, gm.value.values, color=col, linewidth=LW_MEDIAN, zorder=3.0, solid_capstyle="round")
            counts["%s_%s" % (q, sea)] = n
        lo, hi = sp["ylim"]
        allv = pd.concat([fit.value, fitm.value])
        assert allv.min() > lo and allv.max() < hi, "(b) %s values %.4f to %.4f outside the axis range %s" % (q, allv.min(), allv.max(), sp["ylim"])
        ax.set_xlim(y0 - 5.0, y1 + 5.0); ax.set_xticks([y0, y1]); ax.set_xticklabels(["%d" % y0, "%d" % y1])   # 5-year margins: the 1980 label clears the lowest y tick label
        ax.set_ylim(lo, hi); ax.set_yticks(list(sp["yticks"])); ax.set_yticklabels([sp["fmt"] % v for v in sp["yticks"]])
        ax.set_ylabel(sp["label"], fontsize=FS.FS_LABEL, labelpad=2)
        ax.tick_params(labelsize=FS.FS_BASE)
        MH.box_panel(ax)
    log("panel b: slope chart, station lines per quantity and sea %s" % counts)
    return counts


def draw_c(fig, ax, vals, coast, log):
    c = vals[(vals.panel == "c") & (vals.quantity == "tide_p99")].copy()
    cm_ = FS.cmap(CMAP_TIDE)
    have = c[c.value.notna()]; miss = c[c.value.isna()]
    assert have.value.min() >= VMIN and have.value.max() <= VMAX, "tide p99 outside the colour range"
    counts = MH.draw_basemap(ax, coast, log=log)
    cols = cm_((have.value.values - VMIN) / (VMAX - VMIN))
    ax.scatter(have.lon.values, have.lat.values, s=15.0, c=cols, marker="o", edgecolors="black", linewidths=0.4, zorder=MH.Z_DATA)
    if len(miss):
        ax.scatter(miss.lon.values, miss.lat.values, s=15.0, c=FS.NEUTRALS["flagged"], marker="o", edgecolors="black", linewidths=0.4, zorder=MH.Z_DATA)
    counts.update(mouths_coloured=int(len(have)), mouths_grey=int(len(miss)))
    # colour bar in the Syrian and Iraqi strip: label above, ticks below, the 0.15 m threshold as a black line through the bar and a bold tick label
    lon0, lat0, lon1, lat1 = 38.9, 35.83, 44.6, 36.0
    bar_box = MH.deg_colorbar(ax, CMAP_TIDE, VMIN, VMAX, lon0, lat0, lon1, lat1, ticks=list(CBAR_TICKS), label="Tide p99 (m)", fmt="%g",
                              orientation="horizontal", label_side="top", tick_len_deg=0.05, pad_deg=0.035)
    x_thr = lon0 + (THRESHOLD_M - VMIN) / (VMAX - VMIN) * (lon1 - lon0)
    thr = Line2D([x_thr, x_thr], [lat0 - 0.05, lat1 + 0.07], color="black", linewidth=1.1, zorder=MH.Z_KEY + 1.3, gid=MH.GID_LEGEND, solid_capstyle="butt")
    ax.add_line(thr)
    for t in ax.texts:
        if t.get_gid() == MH.GID_LEGEND and t.get_text() == "%g" % THRESHOLD_M:
            t.set_fontweight("bold")
    boxes = {}
    x0, y0, x1, y1 = bar_box
    boxes["colour_bar"] = MH.deg_box(ax, x0 - 0.08, max(y0 - 0.05, 35.32), x1 + 0.08, y1 + 0.06)
    # key of the grey marker in the Georgian zone north of the border
    kx, ky = 42.45, 42.2
    MH.key_marker(ax, kx, ky, dict(marker="o", s=15.0, facecolor=FS.NEUTRALS["flagged"], edgecolor="black", linewidth=0.4))
    kt = MH.key_text(ax, kx + 0.22, ky, "No tide")                   # short label: the zone is 3 degrees wide at 12 cm
    tx0, ty0, tx1, ty1 = MH._text_box_deg(fig, ax, kt)
    boxes["no_tide_key"] = MH.deg_box(ax, kx - 0.2, ty0 - 0.08, tx1 + 0.1, ty1 + 0.08)
    log("panel c: %d coloured mouths, %d grey, colour bar box %s, key box %s" % (len(have), len(miss), tuple(round(v, 2) for v in boxes["colour_bar"]), tuple(round(v, 2) for v in boxes["no_tide_key"])))
    return counts, boxes


def assert_clear_of_frame(fig, log, edge_pt=0.4, gap_px=1.0):
    """Every drawn text must stay inside the outer frame stroke (p2_map_helpers.outer_frame: FRAME_LW wide, edge_pt inside the edge);
    export_figure tests only the figure edge, and a tick label that touches the frame stroke is overdrawn by it (found in v1)."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer(); Wpx, Hpx = fig.canvas.get_width_height()
    inset = (FS.FRAME_LW + edge_pt) * fig.dpi / 72.0 + gap_px
    bad = []
    for t in MH.live_texts(fig):
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue
        if e.x0 < inset or e.y0 < inset or e.x1 > Wpx - inset or e.y1 > Hpx - inset:
            bad.append((t.get_text().replace("\n", " "), round(min(e.x0, e.y0, Wpx - e.x1, Hpx - e.y1), 1)))
    log("frame clearance: inset %.1f px, %d live texts, %d inside the frame band%s" % (inset, len(MH.live_texts(fig)), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("text inside the outer frame band (move the axes inward): %s" % bad[:8])
    return inset


def assert_no_text_overlap(fig, axes, log, pad_px=1.0):
    """No two drawn texts of the chart panels (tick labels, axis labels, legend texts, panel letters) or of the figure itself overlap
    (the top row is tight at 12 cm); the texts of the map panel are tested by p2_map_helpers.check_layout."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    items = []
    for t in MH.live_texts(fig):
        if t.axes is not None and t.axes not in axes:
            continue
        e = t.get_window_extent(ren)
        if t.get_clip_on() and t.axes is not None and not e.overlaps(t.axes.get_window_extent(ren)):
            continue
        items.append((t.get_text().replace("\n", " "), e))
    bad = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            a, b = items[i][1], items[j][1]
            if a.x0 < b.x1 + pad_px and b.x0 < a.x1 + pad_px and a.y0 < b.y1 + pad_px and b.y0 < a.y1 + pad_px:
                bad.append((items[i][0], items[j][0]))
    log("text overlap test of the chart panels: %d texts, %d overlapping pairs%s" % (len(items), len(bad), (": %s" % bad[:6]) if bad else ""))
    if bad:
        raise AssertionError("overlapping texts in the chart panels: %s" % bad[:8])
    return dict(n_texts=len(items), n_overlaps=0, ok=True)


def chart_layout_check(fig, ax, legs, name, log):
    """Keys and panel letter of a chart panel against the data artists (companion reconstruction geometric test); returns a dict for the notes."""
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    out = {}
    lbs = []
    for i, leg in enumerate(legs):
        lb = leg.get_window_extent(ren); lbs.append(lb)
        out["key %d" % (i + 1)] = dict(n_data_hits=MH.data_hits(ax, lb, pad=1.0))
    for a_, b_ in [(i, j) for i in range(len(lbs)) for j in range(i + 1, len(lbs))]:
        if lbs[a_].overlaps(lbs[b_]):
            out["keys %d and %d" % (a_ + 1, b_ + 1)] = dict(n_data_hits=1)
    letters = [t for t in ax.texts if t.get_gid() == MH.GID_LETTER]
    for t in letters:
        bb = t.get_bbox_patch().get_window_extent(ren)
        out["letter " + t.get_text()] = dict(n_data_hits=MH.data_hits(ax, bb, pad=1.0), overlaps_key=bool(any(bb.overlaps(lb) for lb in lbs)))
    ok = all(v["n_data_hits"] == 0 and not v.get("overlaps_key", False) for v in out.values())
    out["ok"] = ok
    log("panel %s layout: %s -> %s" % (name, {k: v for k, v in out.items() if k != "ok"}, "ok" if ok else "NOT OK"))
    if not ok:
        raise AssertionError("panel %s key or letter over data: %s" % (name, out))
    return out


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study figure 2: water-level components")
    ap.add_argument("--paper1-submitted", default="2026-09-11", help="date of the companion reconstruction submission (D9), recorded in the meta")
    ap.add_argument("--scratch", action="store_true", help="development run: figures, tables and log go to <SCRATCH>/fig02_dev (versions there, never in the workspace)")
    args = ap.parse_args(argv)
    figures_dir, tables_dir, logfile = C.FIGURES, C.TABLES, LOGFILE
    if args.scratch:
        figures_dir, tables_dir = C.SCRATCH + "/fig02_dev/figures", C.SCRATCH + "/fig02_dev/tables"
        logfile = C.SCRATCH + "/fig02_dev/85_p2_fig02_water_level_components.log"
    for d in (os.path.dirname(logfile), figures_dir, tables_dir):
        os.makedirs(d, exist_ok=True)
    log = C.logger(logfile)
    T0 = time.time()
    log("=== %s (%s)" % (SCRIPT, " ".join(sys.argv[1:])))
    k = MH.fresh_version(os.path.join(figures_dir, NAME))
    log("figure version v%d (first free) in %s" % (k, figures_dir))
    df, facts = build_values(log)
    p_csv, p_meta = write_values(df, facts, k, args, log, tables_dir=tables_dir)
    vals = pd.read_csv(p_csv, dtype={"hyriv": str}, keep_default_na=True)      # the panels are drawn from the written table
    vals["hyriv"] = vals["hyriv"].fillna("")
    assert len(vals) == len(df)

    FS.apply_paper_style()
    fig = FS.new_figure(WIDTH_CM, HEIGHT_CM)
    map_w = 10.62; map_h = map_w * (MH.BOX_DEFAULT[3] - MH.BOX_DEFAULT[2]) * MH.ASPECT / (MH.BOX_DEFAULT[1] - MH.BOX_DEFAULT[0])
    ax_a = fig.add_axes(cm_rect(fig, *RECT_A))                              # margins hold the y labels and the edge tick labels clear of the outer frame
    ax_bs = fig.add_axes(cm_rect(fig, *RECT_BS))
    ax_bt = fig.add_axes(cm_rect(fig, *RECT_BT))
    ax_c = fig.add_axes(cm_rect(fig, 0.86, 0.48, map_w, map_h))
    MH.panel_letter(ax_a, "(a)"); MH.panel_letter(ax_bs, "(b)")
    counts_a, legs_a = draw_a(fig, ax_a, vals, log)
    counts_b = draw_b(fig, ax_bs, ax_bt, vals, log)
    fig.canvas.draw(); ren = fig.canvas.get_renderer()
    ea = ax_a.xaxis.label.get_window_extent(ren)                            # shared x label of (b) on the baseline of the x label of (a)
    x_mid = 0.5 * (ax_bs.get_position().x0 + ax_bt.get_position().x1)
    fig.text(x_mid, 0.5 * (ea.y0 + ea.y1) / fig.canvas.get_width_height()[1], "Water year", ha="center", va="center", fontsize=FS.FS_LABEL)
    coast = MH.load_coast(log=log)
    counts_c, boxes = draw_c(fig, ax_c, vals, coast, log)
    MH.panel_letter(ax_c, "(c)")
    mouths = vals[(vals.panel == "c")][["lon", "lat"]].values
    labels = MH.place_sea_labels(fig, ax_c, coast, avoid=mouths, log=log)
    assert labels["Marmara"].get("placed") and labels["Marmara"]["text"] == "Sea of Marmara", "Sea of Marmara not written in full: %r" % labels["Marmara"]   # v4
    line_cvd = thin_line_cvd(log)
    MH.rasterise_dense(ax_c)
    MH.outer_frame(fig)
    assert_clear_of_frame(fig, log)
    overlap = assert_no_text_overlap(fig, (ax_a, ax_bs, ax_bt), log)
    lay_a = chart_layout_check(fig, ax_a, legs_a, "a", log)
    lay_b = chart_layout_check(fig, ax_bs, [], "b (surge)", log)
    checks = MH.check_layout(fig, ax_c, boxes, coast, log=log)
    MH.assert_layout_ok(checks)
    checks["sea_labels"] = labels
    rec = MH.export_figure(fig, NAME, figures_dir=figures_dir, log=log, expect_width_cm=WIDTH_CM, metadata=dict(Author="Anonymous"))
    assert rec["version"] == k, (rec["version"], k)
    plt.close(fig)

    # notes: facts only (the caption is the author's text)
    med_a = vals[vals.quantity == "level_term_sea_median"]
    y0, y1 = int(YEARS[0]), int(YEARS[-1])

    def one(q, sea=None, st=None, wy=-1):
        g = vals[(vals.quantity == q) & (vals.water_year == wy)]
        g = g[g.sea_r2 == sea] if sea is not None else g
        g = g[g.p1_station == st] if st is not None else g
        assert len(g) == 1, (q, sea, st, wy, len(g))
        return g.iloc[0]

    def bold_line(q):
        return "; ".join("%s %s, %s, %s (%d)" % (FS.sea_display(s), fnum(one(q + "_trend_fit_sea_median", s, wy=y0).value, 4), fnum(one(q + "_trend_fit_sea_median", s, wy=y1).value, 4),
                                                 fnum(one(q + "_sea_median_slope", s).value, 3), int(one(q + "_sea_median_slope", s).n)) for s in FS.SEA_ORDER)

    def thin_lines(q):
        sts = vals[vals.quantity == q + "_station_slope"].p1_station.tolist()
        return "; ".join("%d: %s, %s, %s" % (st, fnum(one(q + "_trend_fit", st=st, wy=y0).value, 4), fnum(one(q + "_trend_fit", st=st, wy=y1).value, 4),
                                             fnum(one(q + "_station_slope", st=st).value, 3)) for st in sts)

    c = vals[(vals.panel == "c") & (vals.quantity == "tide_p99")]
    drawn = [
        "(a) level term L_y (m) per water year %d to %d at the P1 station of the set B mouths: %d thin lines (one per distinct station with a tide series) in the sea colour "
        "and the median over the stations of each sea in bold; values from L_p1_plain_m of series v2 (median over the screened days of the water year of twl_dmax minus "
        "surge_dmax minus the plain tide), rows panel a of the values table; y axis %s to %s m" % (y0, y1, counts_a["station_lines"], fnum(-0.065, 3), fnum(0.10, 2)),
        "(a) keys: the four sea colours in the upper left, right of the panel letter; line weights (thin grey at %.2f pt and %.0f %% opacity: Station; bold grey at %.1f pt: Sea median) "
        "in the lower right; the same colours and weights are used in (b); thin station lines are %.2f pt at %.0f %% opacity in (a) and (b)" % (LW_STATION, 100 * ALPHA_STATION, LW_MEDIAN, LW_STATION, 100 * ALPHA_STATION),
        "(a) sea medians at water year %d and %d (m): " % (y0, y1) + "; ".join("%s %s to %s (%d stations)" % (
            FS.sea_display(s), fnum(med_a[(med_a.sea_r2 == s) & (med_a.water_year == y0)].value.iloc[0], 4), fnum(med_a[(med_a.sea_r2 == s) & (med_a.water_year == y1)].value.iloc[0], 4),
            int(med_a[(med_a.sea_r2 == s) & (med_a.water_year == y0)].n.iloc[0])) for s in FS.SEA_ORDER),
        "(b) slope chart in two boxed sub-panels: the ordinary least squares trend over water years %d to %d drawn as the straight line between its fitted values at water "
        "years %d and %d (m); left the annual mean of the screened daily maximum surge S_p1 (%d station lines, y axis 0 to 0.06 m), right the annual maximum of the plain tide "
        "tide_dmax_utide_plain minus coef_mean (%d station lines, y axis 0 to 0.30 m); thin line per distinct P1 station in the sea colour; bold line per sea: the trend of the "
        "sea median annual series (median over the stations of the sea per water year); light grey vertical guides at %d and %d; one x label Water year below both sub-panels" % (
            y0, y1, y0, y1, sum(v for k_, v in counts_b.items() if k_.startswith("surge_")), sum(v for k_, v in counts_b.items() if k_.startswith("tide_")), y0, y1),
        "(b) bold lines, annual mean surge (sea: fitted %d m, fitted %d m, slope mm per year, stations): %s" % (y0, y1, bold_line("surge")),
        "(b) bold lines, annual maximum tide (sea: fitted %d m, fitted %d m, slope mm per year, stations): %s" % (y0, y1, bold_line("tide")),
        "(b) thin lines, annual mean surge (station: fitted %d m, fitted %d m, slope mm per year): %s" % (y0, y1, thin_lines("surge")),
        "(b) thin lines, annual maximum tide (station: fitted %d m, fitted %d m, slope mm per year): %s" % (y0, y1, thin_lines("tide")),
        "not drawn, recorded in the values table (panel not_drawn): medians over the stations of the station slopes (mm per year), surge " + "; ".join(
            "%s %s (%d)" % (FS.sea_display(s), fnum(one("surge_station_slope_median", s).value, 3), int(one("surge_station_slope_median", s).n)) for s in FS.SEA_ORDER)
        + "; tide " + "; ".join("%s %s (%d)" % (FS.sea_display(s), fnum(one("tide_station_slope_median", s).value, 3), int(one("tide_station_slope_median", s).n)) for s in FS.SEA_ORDER)
        + "; level term " + "; ".join("%s %s (%d)" % (FS.sea_display(s), fnum(one("level_term_slope_median", s).value, 3), int(one("level_term_slope_median", s).n)) for s in FS.SEA_ORDER),
        "(c) tide p99 (m) of tables/p2_tide_p99_v1.csv at the P1 station of every set B mouth, drawn at the mouth position as a circle filled from the colour map %s "
        "(range %.2f to %.2f m) with a black edge; %d coloured mouths, %d mouth in the flag grey (P1 station outside the tide cache); colour bar in the Syrian and Iraqi strip with "
        "the %.2f m threshold as a black line through the bar and a bold tick label; key of the grey marker in the Georgian zone north of the border" % (
            CMAP_TIDE, VMIN, VMAX, counts_c["mouths_coloured"], counts_c["mouths_grey"], THRESHOLD_M),
        "(c) values drawn (hyriv: tide p99 m): " + "; ".join("%s: %s" % (r.hyriv, fnum(r.value, 4) if pd.notna(r.value) else "none") for r in c.itertuples()),
        "(c) basemap: sea face, EMODnet land mask raster at the print resolution (rasterised in the PDF; Bosphorus and Dardanelles open on the exported raster), vector coastline, no border line, "
        "ticks in the form 30° E; sea names placed by p2_map_helpers.place_sea_labels, the Sea of Marmara in two lines on Thracian land beside the sea",
        "values table of every drawn number: %s (%s bytes, SHA-256 %s) with meta %s" % (p_csv, FS.fmt_thousands(os.path.getsize(p_csv)), FS.file_facts(p_csv)["sha256"][:16], p_meta),
    ]
    counts = dict(set_b_mouths=facts["set_b_mouths"], distinct_p1_stations=facts["distinct_p1_stations"], stations_with_level_term=facts["stations_with_level_term"],
                  stations_with_surge=facts["stations_with_surge"], stations_with_tide=facts["stations_with_tide"], water_years=facts["n_years"],
                  lines_a_station=counts_a["station_lines"], lines_b_surge_station=sum(v for k_, v in counts_b.items() if k_.startswith("surge_")),
                  lines_b_tide_station=sum(v for k_, v in counts_b.items() if k_.startswith("tide_")),
                  mouths_coloured_c=counts_c["mouths_coloured"], mouths_grey_c=counts_c["mouths_grey"], coast_segments=counts_c["coast_segments"], coast_vertices=counts_c["coast_vertices"])
    for s in FS.SEA_ORDER:
        counts["stations_%s" % s.replace(" ", "_").lower()] = facts["stations_by_sea"][s]
        counts["set_b_mouths_%s" % s.replace(" ", "_").lower()] = facts["set_b_by_sea"][s]
    extra = dict(panel_a_layout=json.dumps(lay_a), panel_b_layout=json.dumps(lay_b), chart_text_overlaps=json.dumps(overlap), values_table=p_csv, values_meta=p_meta,
                 paper1_submitted=args.paper1_submitted, threshold_m=THRESHOLD_M, colour_range_m="%.2f to %.2f" % (VMIN, VMAX),
                 layout_cm="panel (a) %.2f x %.2f cm at (%.2f, %.2f); panel (b) two sub-panels %.2f x %.2f cm at (%.2f, %.2f) and (%.2f, %.2f); map (c) %.2f x %.2f cm at (0.86, 0.48); "
                           "figure %.1f x %.1f cm; every text clear of the outer frame stroke" % (
                               RECT_A[2], RECT_A[3], RECT_A[0], RECT_A[1], RECT_BS[2], RECT_BS[3], RECT_BS[0], RECT_BS[1], RECT_BT[0], RECT_BT[1], map_w, map_h, WIDTH_CM, HEIGHT_CM),
                 rasterised_in_pdf="land mask raster of (c)",
                 revision="v4: thin station lines 0.45 pt at 60 % opacity, Sea of Marmara in full on the map, land raster with open straits; v1 to v3 kept",
                 thin_line_ciede2000_against_white=json.dumps(line_cvd), land_raster_c="%s px, straits %s, sea links %s" % (
                     counts_c["land_raster_px"], json.dumps(counts_c["land_raster"]["straits"]), counts_c["land_raster"]["connectivity"]["open"]),
                 pdf_raster_straits=json.dumps(rec["raster_straits"]),
                 runtime_s=round(time.time() - T0, 1))
    notes = FS.write_notes(rec, drawn, data_files=[C.OUTPUTS["OUTLETS_MASTER_V4"], C.OUTPUTS["MOUTH_SERIES_V2"], C.PATHS["TIDE_R2"][0], C.OUTPUTS["TIDE_P99"], coast["cache"], p_csv],
                           counts=counts, colours=FS.SEA_COLOURS, colormaps=[CMAP_TIDE], layout_checks=checks, script=SCRIPT, extra=extra)
    log("notes %s; PNG %s (%d x %d px, %s bytes), PDF %s (%s bytes), fonts %s, text %.1f to %.1f pt; %.1f s" % (
        notes, rec["png"], rec["png_px"][0], rec["png_px"][1], FS.fmt_thousands(rec["png_bytes"]), rec["pdf"], FS.fmt_thousands(rec["pdf_bytes"]), rec["font_families"],
        rec["fs_min_drawn"], rec["fs_max_drawn"], time.time() - T0))
    log("=== done")
    return rec


if __name__ == "__main__":
    main()
