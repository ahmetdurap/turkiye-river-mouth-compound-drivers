"""f_figsS5_S8.py: Supporting Information figures of the lag structure and of the surge seasonal cycle, drawn from the revision
outputs in analysis/out with the house conventions of code/p2_figstyle_ijc.py (17.0 cm width, sans-serif, at least 7 pt, boxed
panels with letters, Paul Tol muted sea colours, no dashes in text). Arial is not installed in the container, so the metric
compatible Liberation Sans is used and recorded in the notes; the author can re-render with Arial on Windows."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
import json, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams

OUT = _P2 + "/revised/analysis/out"; FIG = _P2 + "/revised/figures"
os.makedirs(FIG, exist_ok=True)
rcParams.update({"font.family": "Liberation Sans", "font.size": 7.5, "axes.labelsize": 8.5, "axes.titlesize": 8.5, "legend.fontsize": 7,
                 "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6, "lines.linewidth": 0.9, "pdf.fonttype": 42, "ps.fonttype": 42})
SEA_COL = {"Black Sea": "#332288", "Marmara": "#DDCC77", "Aegean": "#88CCEE", "Mediterranean": "#117733"}
SEA_NAME = {"Black Sea": "Black Sea", "Marmara": "Sea of Marmara", "Aegean": "Aegean Sea", "Mediterranean": "Mediterranean Sea"}
SEAS = ["Black Sea", "Marmara", "Aegean", "Mediterranean"]
CM = 1 / 2.54


def letter(ax, s):
    ax.set_title("(%s)" % s, loc="left", fontsize=9.5, fontweight="bold", pad=3)


def save(fig, name, notes):
    fig.savefig(FIG + "/" + name + ".png", dpi=300)
    fig.savefig(FIG + "/" + name + ".pdf")
    open(FIG + "/" + name + "_notes.md", "w", encoding="utf-8").write(notes)
    plt.close(fig)
    print("wrote", name)


# ------------------------------------------------------------------ Figure S5: lags
cur = pd.read_csv(OUT + "/r2_lag_curves_S00.csv"); est = pd.read_csv(OUT + "/r2_lag_estimators_S00.csv")
band = pd.read_csv(OUT + "/r6_lag_bootstrap_bands.csv"); syn = pd.read_csv(OUT + "/r2_lag_synthetic.csv")
est = est.merge(band[["hyriv", "peak_lag_median_lo", "peak_lag_median_hi"]], on="hyriv")
fig = plt.figure(figsize=(17 * CM, 15.5 * CM))
gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.05], hspace=0.62, wspace=0.38, left=0.075, right=0.985, top=0.96, bottom=0.07)
for i, sc in enumerate(SEAS):
    ax = fig.add_subplot(gs[0, i])
    d = cur[cur.sea == sc]
    ax.axvspan(-3, 10, color="#EEEEEE", zorder=0)
    for h, g in d.groupby("hyriv"):
        ax.plot(g.lag, g.tau_adj, color=SEA_COL[sc], alpha=0.35, lw=0.6)
    med = d.groupby("lag").tau_adj.median()
    ax.plot(med.index, med.values, color=SEA_COL[sc] if sc != "Marmara" else "#AA9944", lw=1.8)
    ax.axhline(0, color="k", lw=0.5, ls=":"); ax.axvline(0, color="k", lw=0.5, ls=":")
    ax.set_xlim(-10, 10); ax.set_ylim(-0.1, 0.45); ax.set_xlabel("Lag l (d), Q after S positive")
    if i == 0: ax.set_ylabel("Adjusted Kendall τ(l)")
    ax.text(0.97, 0.95, "%s (%d)" % (SEA_NAME[sc], d.hyriv.nunique()), transform=ax.transAxes, ha="right", va="top", fontsize=7.5)
    letter(ax, "abcd"[i])
# (e) pooled matched-peak lag distribution by sea
ax = fig.add_subplot(gs[1, 0:2])
import sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
lagd = pd.read_csv(OUT + "/r3_absolute_joint_frequencies.csv")
# recompute the pooled lag histogram from the chain (cheap)
from r1_load_and_check import load_s00, E
Q, H, Hall, cal, mouths, dates = load_s00()
res = E.mouth_chain(Q, H, cal, None, depth="full")
lags = np.arange(-3, 11)
w = 0.2
for i, sc in enumerate(SEAS):
    allg = np.concatenate([res.pairs[m][:, 2] for m in np.flatnonzero(mouths.sea.values == sc)])
    share = np.array([(allg == l).mean() for l in lags])
    ax.bar(lags + (i - 1.5) * w, share * 100, width=w, color=SEA_COL[sc], label=SEA_NAME[sc], edgecolor="none")
ax.set_xlabel("Matched-peak lag t_Q − t_H (d)".replace("−", "−")); ax.set_ylabel("Share of joint events (%)"); ax.set_xticks(lags)
ax.set_ylim(0, 32); ax.legend(frameon=False, ncol=2, loc="upper right", fontsize=6.5); letter(ax, "e")
# (f) per mouth estimators vs area
ax = fig.add_subplot(gs[1, 2:4])
for sc in SEAS:
    d = est[est.sea == sc]
    ax.errorbar(d.upland_km2, d.peak_lag_median, yerr=[d.peak_lag_median - d.peak_lag_median_lo, d.peak_lag_median_hi - d.peak_lag_median], fmt="o", ms=3.5,
                color=SEA_COL[sc], ecolor=SEA_COL[sc], elinewidth=0.5, capsize=0, label=SEA_NAME[sc] if sc == "Black Sea" else None, zorder=3)
    ax.plot(d.upland_km2, d.peak_lag_mean, "x", ms=3.5, color=SEA_COL[sc], mew=0.8, zorder=2)
    ax.plot(d.upland_km2, d.c_m3_p10, "s", ms=3, mfc="none", mec=SEA_COL[sc], mew=0.7, zorder=2)
ax.set_xscale("log"); ax.set_xlabel("Upland area (km²)"); ax.set_ylabel("Lag (d)")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker="o", ls="", color="k", ms=3.5, label="matched-peak median, 90 % band"), Line2D([], [], marker="x", ls="", color="k", ms=3.5, label="matched-peak mean"),
                   Line2D([], [], marker="s", ls="", mfc="none", mec="k", ms=3, label="centroid l_c, window −3 to +10 d".replace("−", "−"))], frameon=False, loc="upper left", fontsize=6.5)
ax.set_ylim(-1.5, 9.5); ax.axhline(0, color="k", lw=0.5, ls=":"); letter(ax, "f")
# (g) synthetic
ax = fig.add_subplot(gs[2, 0:2])
for tr, filled in ((2, False), (20, True)):
    d = syn[syn.recession_d == tr].sort_values("k_true")
    ax.plot(d.k_true, d.c_m3_p10, "s-", color="#882255", mfc="#882255" if filled else "white", ms=4, label="centroid, recession %d d" % tr)
    ax.plot(d.k_true, d.peak_lag_median, "o-", color="#44AA99", mfc="#44AA99" if filled else "white", ms=4, label="matched-peak median, recession %d d" % tr)
ax.plot([0, 5], [0, 5], "k:", lw=0.7); ax.set_xlabel("Injected coupling lag (d)"); ax.set_ylabel("Estimated lag (d)"); ax.legend(frameon=False, fontsize=6.5, loc="lower right")
ax.set_xticks([0, 1, 2, 3, 5]); letter(ax, "g")
# (h) centroid window dependence table as text panel
ax = fig.add_subplot(gs[2, 2:4]); ax.axis("off")
txt = ["Median over the 59 mouths (observed series):",
       "centroid, window −3 to +10 d: %.2f d" % est.c_m3_p10.median(), "centroid, window −10 to +10 d: %.2f d" % est.c_m10_p10.median(),
       "centroid, window −5 to +5 d: %.2f d" % est.c_m5_p5.median(), "centroid, window −3 to +3 d: %.2f d" % est.c_m3_p3.median(),
       "lag of maximum adjusted τ: %.0f d" % est.lstar_m10_p10.median(), "matched-peak median lag: %.0f d" % est.peak_lag_median.median(),
       "matched-peak mean lag: %.2f d" % est.peak_lag_mean.median()]
ax.text(0.02, 0.95, "\n".join(txt).replace("−", "−"), transform=ax.transAxes, va="top", fontsize=7.5, family="Liberation Sans"); letter(ax, "h")
save(fig, "figS05_lag_structure_r1_v1", "# Figure S5 notes\n\nDrawn 27 September 2026 by revised/analysis/f_figsS5_S8.py from analysis/out/r2_lag_curves_S00.csv, r2_lag_estimators_S00.csv, r2_lag_synthetic.csv and r6_lag_bootstrap_bands.csv. Width 17.0 cm, 300 dpi, Liberation Sans (Arial substitute in the container; re-render with Arial for submission). Panels (a) to (d) adjusted tau curves over lags -10 to +10 d with the published window shaded; (e) pooled distribution of the matched-peak lags by sea; (f) per-mouth estimators against upland area; (g) synthetic recovery of an injected lag; (h) medians of the estimators.\n")

# ------------------------------------------------------------------ Figure S6: surge climatology
clim = pd.read_csv(OUT + "/r7_surge_climatology.csv"); bym = pd.read_csv(OUT + "/r7_surge_events_by_month.csv")
months = list(range(9, 13)) + list(range(1, 9)); mlab = ["S", "O", "N", "D", "J", "F", "M", "A", "M", "J", "J", "A"]
fig, axs = plt.subplots(2, 2, figsize=(17 * CM, 11 * CM)); plt.subplots_adjust(left=0.07, right=0.94, top=0.95, bottom=0.09, hspace=0.45, wspace=0.3)
for sc in SEAS:
    d = clim[(clim.sea == sc) & (clim.variable == "S")].set_index("month").loc[months]
    axs[0, 0].plot(range(12), d.mean_dmax_cm, "o-", ms=3, color=SEA_COL[sc], label=SEA_NAME[sc])
    axs[0, 1].plot(range(12), d.share_days_above_p95 * 100, "o-", ms=3, color=SEA_COL[sc])
    dt = clim[(clim.sea == sc) & (clim.variable == "TWLd")].set_index("month").loc[months]
    axs[1, 0].plot(range(12), dt.share_days_above_p95 * 100, "o-", ms=3, color=SEA_COL[sc])
axs[0, 0].set_ylabel("Mean daily maximum surge (cm)"); axs[0, 0].legend(frameon=False, fontsize=6.5); axs[0, 0].axhline(0, color="k", lw=0.5, ls=":")
axs[0, 1].set_ylabel("Days above surge p95 (%)"); axs[0, 1].axhline(5, color="k", lw=0.5, ls=":")
axs[1, 0].set_ylabel("Days above TWLd p95 (%)"); axs[1, 0].axhline(5, color="k", lw=0.5, ls=":")
for ax, s in zip(axs.flat[:3], "abc"):
    ax.set_xticks(range(12)); ax.set_xticklabels(mlab); ax.set_xlabel("Month (water year, September to August)"); letter(ax, s)
ax = axs[1, 1]
d = bym[bym.sea == "Mediterranean"].set_index("month").loc[months]
ax.bar(range(12), d.n_events, color=SEA_COL["Mediterranean"], width=0.7)
ax.set_ylabel("Surge cluster peaks (count)"); ax.set_xticks(range(12)); ax.set_xticklabels(mlab); ax.set_xlabel("Month (water year, September to August)")
ax2 = ax.twinx(); ax2.plot(range(12), d.joint_share * 100, "k.-", ms=4); ax2.set_ylabel("Joint with a discharge peak (%)"); ax2.set_ylim(0, 45)
ax.set_title("Mediterranean Sea", fontsize=8); letter(ax, "d")
save(fig, "figS07_surge_seasonal_cycle_r1_v1", "# Figure S7 notes\n\nDrawn 27 September 2026 by revised/analysis/f_figsS5_S8.py from analysis/out/r7_surge_climatology.csv and r7_surge_events_by_month.csv (script r7). Width 17.0 cm, 300 dpi, Liberation Sans. (a) monthly mean of the daily maximum surge by sea; (b) share of days above the all-year p95 of surge; (c) the same for TWLd; (d) Mediterranean surge cluster peaks by month and the share that are joint events.\n")
