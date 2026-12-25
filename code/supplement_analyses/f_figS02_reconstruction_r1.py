"""f_figS02_reconstruction_r1.py: Figure S2 of revision round R1 (29 September 2026), the discharge reconstruction at the set A
river mouths, so that the paper documents its discharge input on its own (the reconstruction itself is unpublished).

Deliberately distinct from every figure of the reconstruction manuscript (national reach maps, calibration basins, the named
outlets, hydrographs of single years; inventory in revised/review/reconstruction_figure_inventory_v1.md) and from the other
this study figures (seasonal event shares, travel time, GloFAS skill). Everything is computed at the 59 set A mouths:
  (a) long-term mean discharge over W1 divided by the WaterGAP mean (HydroRIVERS DIS_AV_CMS): raw routed MERRA-2, corrected
      MERRA-2, corrected ERA5 (W2) and GloFAS v4 (W2, paired mouths), by sea;
  (b) flow-duration curves of Q / mean Q, median over the mouths: raw and corrected MERRA-2 (W1), ERA5 and GloFAS v4 (W2);
  (c) overlap of the days above the 95th percentile: share of the days on which one series exceeds its own p95 that the other
      series also exceeds its p95 within one day, for raw against corrected MERRA-2 (W1), ERA5 against MERRA-2 (W2) and GloFAS v4
      against MERRA-2 (W2, paired mouths);
  (d) Theil-Sen trends of the water-year maximum discharge over W2 (per cent of the median per decade), MERRA-2 against ERA5.
Outputs (never overwritten): revised/figures/figS02_reconstruction_r1_v1.{png,pdf}, _notes.md, and
revised/analysis/out/f_figS02_values_v2.csv (per mouth) plus f_figS02_summary_v2.json (the numbers quoted in text).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
import json
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HS = _P1
P2 = _P2
FIG = P2 + "/revised/figures"
OUT = P2 + "/revised/analysis/out"
NAME = "figS02_reconstruction_r1_v2"
for p in (FIG + "/" + NAME + ".png", OUT + "/f_figS02_values_v2.csv"):
    if os.path.exists(p):
        sys.exit("refuse to overwrite " + p)

rcParams.update({"font.family": "Arial", "font.size": 7.5, "axes.labelsize": 8, "axes.titlesize": 8.5, "legend.fontsize": 7,
                 "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6, "lines.linewidth": 0.9,
                 "pdf.fonttype": 42, "ps.fonttype": 42})
SEA_COL = {"Black Sea": "#332288", "Marmara": "#DDCC77", "Aegean": "#88CCEE", "Mediterranean": "#117733"}
SEA_NAME = {"Black Sea": "Black Sea", "Marmara": "Sea of Marmara", "Aegean": "Aegean Sea", "Mediterranean": "Mediterranean Sea"}
SEAS = ["Black Sea", "Marmara", "Aegean", "Mediterranean"]
TICK = {"Black Sea": "Black Sea", "Marmara": "Sea of\nMarmara", "Aegean": "Aegean\nSea", "Mediterranean": "Mediterranean\nSea"}
SER_COL = {"raw": "#BBBBBB", "m2": "#222222", "e5": "#CC6677", "gf": "#44AA99"}
SER_LAB = {"raw": "MERRA-2 raw routed", "m2": "MERRA-2 corrected", "e5": "ERA5 corrected", "gf": "GloFAS v4"}
CM = 1 / 2.54

# ------------------------------------------------------------------ data
z = np.load(P2 + "/cache/p2_mouth_series_v2.npz", allow_pickle=True)
dates = z["dates"]; w1 = z["w1"]; w2 = z["w2"]; wy = z["water_year"]
A = np.flatnonzero(z["set_a_pre_g1"])
hyr = z["hyriv"][A]; sea = z["sea_r2"][A]; area = z["upland_km2"][A]; gpair = z["glofas_paired"][A]
Qm = z["Q_merra2"][:, A].astype(float); Qe = z["Q_era5"][:, A].astype(float); Qg = z["Q_glofas"][:, A].astype(float)
assert len(A) == 59

# raw routed MERRA-2 (no correction), same reach store convention as the corrected v1d3 store
idx = np.load(HS + "/cache/routed/Q_merra2_v1raw_index.npz", allow_pickle=True)
raw_store = np.load(HS + "/cache/routed/Q_merra2_v1raw.npy", mmap_mode="r")
cor_idx = np.load(HS + "/cache/routed/Q_merra2_v1d3_index.npz", allow_pickle=True)
cor_store = np.load(HS + "/cache/routed/Q_merra2_v1d3.npy", mmap_mode="r")


def extract(store, index):
    pos = {int(h): i for i, h in enumerate(index["hyriv"])}
    d = np.array([str(x)[:10] for x in index["dates"]], dtype="datetime64[D]")
    rows = [pos[int(h)] for h in hyr]
    shape = store.shape
    if shape[0] == len(index["hyriv"]):
        M = np.asarray(store[rows, :], dtype=float).T
    else:
        M = np.asarray(store[:, rows], dtype=float)
    out = np.full((len(dates), len(A)), np.nan)
    j = np.searchsorted(d, dates)
    ok = (j < len(d)) & (d[np.minimum(j, len(d) - 1)] == dates)
    out[ok] = M[j[ok]]
    return out


Qr = extract(raw_store, idx)
Qc_check = extract(cor_store, cor_idx)
chk = np.nanmax(np.abs(Qc_check[w1] - Qm[w1]) / np.maximum(Qm[w1], 1e-3))
assert chk < 1e-3, "store convention check failed: %g" % chk          # the v1d3 store reproduces the this study series

master = pd.read_csv(P2 + "/tables/p2_outlets_master_v4.csv").set_index("hyriv")
wg = master.loc[hyr, "dis_av_cms"].to_numpy(float)

# ------------------------------------------------------------------ (a) mean ratios
rat = {"raw": np.nanmean(Qr[w1], 0) / wg, "m2": np.nanmean(Qm[w1], 0) / wg, "e5": np.nanmean(Qe[w2], 0) / wg,
       "gf": np.where(gpair, np.nanmean(Qg[w2], 0) / wg, np.nan)}

# ------------------------------------------------------------------ (b) flow-duration curves of Q / mean Q
PEX = np.array([0.1, 0.5, 1, 2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 98, 99, 99.5, 99.9])


def fdc(Q, mask, cols=None):
    X = Q[mask] / np.nanmean(Q[mask], 0)
    if cols is not None:
        X = X[:, cols]
    return np.nanpercentile(X, 100 - PEX, axis=0)                     # (n_pex, n_mouths)


F = {"raw": fdc(Qr, w1), "m2": fdc(Qm, w1), "e5": fdc(Qe, w2), "gf": fdc(Qg, w2, np.flatnonzero(gpair))}

# ------------------------------------------------------------------ (c) overlap of p95 days (within one day)


def exceed(Q, mask):
    X = Q.copy(); X[~mask] = np.nan
    return X > np.nanpercentile(X, 95, axis=0)


def overlap(Ex, Ey):
    Ey1 = Ey.copy(); Ey1[1:] |= Ey[:-1]; Ey1[:-1] |= Ey[1:]
    n = Ex.sum(0)
    return np.where(n > 0, (Ex & Ey1).sum(0) / np.maximum(n, 1), np.nan)


ov = {"raw_m2": overlap(exceed(Qm, w1), exceed(Qr, w1)), "e5_m2": overlap(exceed(Qm, w2), exceed(Qe, w2)),
      "gf_m2": np.where(gpair, overlap(exceed(Qm, w2), exceed(Qg, w2)), np.nan)}

# ------------------------------------------------------------------ (d) Theil-Sen trend of water-year maxima on W2
wys = np.unique(wy[w2])


def sen_pct(Q):
    am = np.array([np.nanmax(Q[(wy == y) & w2], 0) for y in wys])     # (n_years, n_mouths)
    out = np.full(am.shape[1], np.nan)
    for k in range(am.shape[1]):
        y = am[:, k]; i, j = np.triu_indices(len(wys), 1)
        s = np.median((y[j] - y[i]) / (wys[j] - wys[i]))
        out[k] = 100 * 10 * s / np.median(y)
    return out


tr = {"m2": sen_pct(Qm), "e5": sen_pct(Qe)}
agree = np.sign(tr["m2"]) == np.sign(tr["e5"])

vals = pd.DataFrame({"hyriv": hyr, "sea": sea, "upland_km2": area, "glofas_paired": gpair, "watergap_mean_m3s": wg,
                     "ratio_raw_w1": rat["raw"], "ratio_merra2_w1": rat["m2"], "ratio_era5_w2": rat["e5"], "ratio_glofas_w2": rat["gf"],
                     "q95_over_mean_raw": F["raw"][list(PEX).index(95)], "q95_over_mean_merra2": F["m2"][list(PEX).index(95)],
                     "q95_over_mean_era5": F["e5"][list(PEX).index(95)],
                     "overlap_raw_vs_merra2_w1": ov["raw_m2"], "overlap_era5_vs_merra2_w2": ov["e5_m2"], "overlap_glofas_vs_merra2_w2": ov["gf_m2"],
                     "sen_amax_merra2_pct_decade_w2": tr["m2"], "sen_amax_era5_pct_decade_w2": tr["e5"], "trend_sign_agree": agree})
vals.to_csv(OUT + "/f_figS02_values_v2.csv", index=False)
med = lambda x: float(np.nanmedian(x))
summ = {"n_mouths": int(len(A)), "n_glofas": int(gpair.sum()),
        "ratio_median": {k: med(v) for k, v in rat.items()},
        "ratio_median_by_sea": {s: {k: med(v[sea == s]) for k, v in rat.items()} for s in SEAS},
        "q95_over_mean_median": {k: float(np.nanmedian(F[k][list(PEX).index(95)])) for k in F},
        "q5_over_mean_median": {k: float(np.nanmedian(F[k][list(PEX).index(5)])) for k in F},
        "overlap_median": {k: med(v) for k, v in ov.items()},
        "trend_sign_agree_n": int(agree.sum()), "trend_sign_agree_share": float(agree.mean()),
        "trend_spearman": float(pd.Series(tr["m2"]).corr(pd.Series(tr["e5"]), method="spearman")),
        "w2_water_years": [int(wys[0]), int(wys[-1]), int(len(wys))], "store_check_max_rel_diff": float(chk)}
json.dump(summ, open(OUT + "/f_figS02_summary_v2.json", "w"), indent=1)

# ------------------------------------------------------------------ figure
fig = plt.figure(figsize=(17 * CM, 15.0 * CM))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.28, left=0.075, right=0.985, top=0.955, bottom=0.14)


def letter(ax, s):
    ax.set_title("(%s)" % s, loc="left", fontsize=9, fontweight="bold", pad=3)


# (a)
ax = fig.add_subplot(gs[0, 0])
keys = ["raw", "m2", "e5", "gf"]; w = 0.19
rng = np.random.default_rng(1)
for i, s in enumerate(SEAS):
    for k_, k in enumerate(keys):
        v = rat[k][(sea == s) & np.isfinite(rat[k])]
        x = i + (k_ - 1.5) * w
        if len(v):
            ax.plot(x + rng.uniform(-0.05, 0.05, len(v)), v, "o", ms=2.3, color=SER_COL[k], alpha=0.55, mec="none", zorder=2)
            ax.plot([x - 0.08, x + 0.08], [np.median(v)] * 2, color=SER_COL[k] if k != "raw" else "#777777", lw=2.0, zorder=3)
ax.axhline(1, color="k", lw=0.5, ls=":")
ax.set_yscale("log"); ax.set_ylim(0.03, 5)
ax.set_xticks(range(4)); ax.set_xticklabels(["%s\n(%d)" % (TICK[s], (sea == s).sum()) for s in SEAS], fontsize=6.8)
ax.set_ylabel("Mean discharge / WaterGAP mean")
letter(ax, "a")

# (b)
ax = fig.add_subplot(gs[0, 1])
for k in keys:
    m = np.nanmedian(F[k], axis=1)
    lo, hi = np.nanpercentile(F[k], 25, axis=1), np.nanpercentile(F[k], 75, axis=1)
    ax.fill_between(PEX, lo, hi, color=SER_COL[k], alpha=0.18, lw=0)
    ax.plot(PEX, m, color=SER_COL[k] if k != "raw" else "#888888", lw=1.3, ls="--" if k == "raw" else "-")
ax.set_yscale("log"); ax.set_ylim(3e-3, 40); ax.set_xlim(0, 100)
ax.set_xlabel("Exceedance probability (%)"); ax.set_ylabel("Q / mean Q")
letter(ax, "b")
hand = [Line2D([], [], color=SER_COL[k] if k != "raw" else "#888888", lw=1.3, ls="--" if k == "raw" else "-", label=SER_LAB[k]) for k in keys]
ax.legend(handles=hand, frameon=False, loc="upper right", fontsize=6.8)

# (c)
ax = fig.add_subplot(gs[1, 0])
pairs = [("raw_m2", "raw routed and\ncorrected MERRA-2\n(W1)"), ("e5_m2", "ERA5 and\nMERRA-2\n(W2)"), ("gf_m2", "GloFAS v4 and\nMERRA-2\n(W2)")]
for j, (k, lab) in enumerate(pairs):
    for i, s in enumerate(SEAS):
        v = ov[k][(sea == s) & np.isfinite(ov[k])]
        ax.plot(j + (i - 1.5) * 0.14 + rng.uniform(-0.03, 0.03, len(v)), 100 * v, "o", ms=2.6, color=SEA_COL[s], mec="none", alpha=0.85)
    ax.plot([j - 0.3, j + 0.3], [100 * np.nanmedian(ov[k])] * 2, color="k", lw=1.6)
ax.set_xticks(range(3)); ax.set_xticklabels([p[1] for p in pairs], fontsize=6.8)
ax.set_ylim(0, 105); ax.set_ylabel("Days above p95 shared within 1 d (%)")
ax.set_xlim(-0.55, 2.55)
letter(ax, "c")

# (d)
ax = fig.add_subplot(gs[1, 1])
lim = np.nanmax(np.abs(np.r_[tr["m2"], tr["e5"]])) * 1.08
ax.fill_between([0, lim], 0, lim, color="#F2F2F2", lw=0, zorder=0); ax.fill_between([-lim, 0], -lim, 0, color="#F2F2F2", lw=0, zorder=0)
for s in SEAS:
    k = sea == s
    ax.plot(tr["m2"][k], tr["e5"][k], "o", ms=3.4, color=SEA_COL[s], mec="k" if s == "Marmara" else "none", mew=0.3, label=SEA_NAME[s])
ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
ax.plot([-lim, lim], [-lim, lim], color="k", lw=0.5, ls=":")
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xlabel("MERRA-2 trend (% per decade)"); ax.set_ylabel("ERA5 trend (% per decade)")
ax.text(0.03, 0.97, "same sign: %d of %d" % (agree.sum(), len(A)), transform=ax.transAxes, ha="left", va="top", fontsize=6.8)
letter(ax, "d")
fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=4, color=SEA_COL[s], mec="k" if s == "Marmara" else "none", mew=0.3, label=SEA_NAME[s]) for s in SEAS],
           loc="lower center", ncol=4, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.005))
fig.savefig(FIG + "/" + NAME + ".png", dpi=300)
fig.savefig(FIG + "/" + NAME + ".pdf")
notes = ["# Figure notes: %s" % NAME, "", "Written by revised/analysis/f_figS02_reconstruction_r1.py on 29 September 2026. Set A mouths only (%d; GloFAS v4 at %d)." % (len(A), gpair.sum()), "",
         "Inputs: cache/p2_mouth_series_v2.npz (Q_merra2, Q_era5, Q_glofas, w1, w2, water_year, set_a_pre_g1, sea_r2, glofas_paired); "
         "HydroSHEDS/cache/routed/Q_merra2_v1raw.npy with its index (raw routed MERRA-2, no correction); the v1d3 store reproduces the "
         "this study MERRA-2 series to a relative difference of %.1e; tables/p2_outlets_master_v4.csv (dis_av_cms, WaterGAP mean of HydroRIVERS)." % chk, "",
         "Summary (medians over the set A mouths): " + json.dumps(summ), "",
         "Panels: (a) mean over W1 (MERRA-2 raw and corrected) or W2 (ERA5, GloFAS v4) divided by the WaterGAP mean, dots per mouth, bars the "
         "median per sea; (b) flow-duration curves of Q divided by its mean, median over the mouths with the interquartile band; (c) share of "
         "the MERRA-2 days above its p95 on which the other series is above its own p95 on the same day or one day before or after, per mouth "
         "(dots by sea) and median (bar); (d) Theil-Sen slope of the water-year maximum over W2 (water years %d to %d) in per cent of the "
         "median per decade, one dot per mouth, grey quadrants where the two members agree in sign, dotted identity line." % (wys[0], wys[-1]),
         "", "Distinct from the reconstruction manuscript's figures (national reach maps, calibration basins, named outlets, single-year hydrographs) "
         "and from this study Figures 4, 7 and 13 (seasonal event shares, travel time, skill against GloFAS v4)."]
open(FIG + "/" + NAME + "_notes.md", "w", encoding="utf-8").write("\n".join(notes))
print(json.dumps(summ, indent=1))
