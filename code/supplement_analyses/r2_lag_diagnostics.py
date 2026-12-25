"""r2_lag_diagnostics.py: (the 2.5-day lag and the asymmetric window of the centroid estimator).
Observed series (S00): tau_adj(l) over the symmetric window [-10, +10]; centroids over [-3, +10] (as published), [-10, +10],
[-5, +5] and [-3, +3]; the matched-peak lag t_Q - t_H of the one-to-one joint events (median and mean per mouth);
the lag of maximum adjusted tau. Synthetic series with a known coupling lag (0, 1, 2, 3, 5 d) and realistic persistence test the
estimators. Outputs: analysis/out/r2_lag_curves_S00.csv, r2_lag_estimators_S00.csv, r2_lag_synthetic.csv."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from r1_load_and_check import load_s00, E, Calendar, ChainOptions, OUT, WS

rng = np.random.default_rng(20260927)


def centroid(tau, lags):
    tp = np.clip(np.nan_to_num(tau, nan=0.0), 0, None)
    w = tp.sum(axis=1)
    return np.where(w > 0, (tp * lags).sum(axis=1) / np.where(w > 0, w, 1.0), np.nan)


def lag_stats(Q, H, cal, lo=-10, hi=10):
    """tau curves (raw and PIT adjusted) on [lo, hi], centroids on sub-windows, matched-peak lags from the primary chain."""
    aQ = E.pit_adjust(E.q_transform(Q), cal.didx, 15)
    aH = E.pit_adjust(H, cal.didx, 15)
    tau_r, b0, nbk, _ = E.lag_search(Q, H, lo, hi)
    tau_a, _, _, _ = E.lag_search(aQ, aH, lo, hi)
    lags = np.arange(lo, hi + 1)
    out = {}
    for name, (a, b) in {"c_m3_p10": (-3, 10), "c_m10_p10": (-10, 10), "c_m5_p5": (-5, 5), "c_m3_p3": (-3, 3), "c_m10_p3": (-10, 3)}.items():
        sel = (lags >= a) & (lags <= b)
        out[name] = centroid(tau_a[:, sel], lags[sel])
    out["lstar_m10_p10"] = lags[np.nanargmax(np.where(np.isfinite(tau_a), tau_a, -np.inf), axis=1)]
    out["lstar_m3_p10"] = lags[(lags >= -3)][np.nanargmax(np.where(np.isfinite(tau_a[:, lags >= -3]), tau_a[:, lags >= -3], -np.inf), axis=1)]
    res = E.mouth_chain(Q, H, cal, None, depth="full")
    med = np.array([np.median(p[:, 2]) if len(p) else np.nan for p in res.pairs])
    mean = np.array([np.mean(p[:, 2]) if len(p) else np.nan for p in res.pairs])
    share_pos = np.array([np.mean(p[:, 2] > 0) if len(p) else np.nan for p in res.pairs])
    share_0 = np.array([np.mean(p[:, 2] == 0) if len(p) else np.nan for p in res.pairs])
    share_neg = np.array([np.mean(p[:, 2] < 0) if len(p) else np.nan for p in res.pairs])
    out.update({"peak_lag_median": med, "peak_lag_mean": mean, "peak_share_pos": share_pos, "peak_share_0": share_0,
                "peak_share_neg": share_neg, "NJ": res["NJ"], "lc_published": res["lc"], "lc_unrounded": res["lc_unrounded"]})
    return tau_r, tau_a, lags, out, res


if __name__ == "__main__":
    Q, H, Hall, cal, mouths, dates = load_s00()
    tau_r, tau_a, lags, out, res = lag_stats(Q, H, cal)
    # curves
    cur = []
    for m in range(Q.shape[1]):
        for k, l in enumerate(lags):
            cur.append({"hyriv": int(mouths.hyriv[m]), "sea": mouths.sea[m], "lag": int(l), "tau_raw": tau_r[m, k], "tau_adj": tau_a[m, k]})
    pd.DataFrame(cur).to_csv(OUT + "/r2_lag_curves_S00.csv", index=False)
    est = mouths.copy()
    for k, v in out.items():
        est[k] = v
    est.to_csv(OUT + "/r2_lag_estimators_S00.csv", index=False)
    pd.set_option("display.width", 250)
    print(est[["hyriv", "name", "sea", "upland_km2", "NJ", "lc_published", "c_m3_p10", "c_m10_p10", "c_m5_p5", "c_m3_p3", "lstar_m10_p10",
               "peak_lag_median", "peak_lag_mean", "peak_share_pos", "peak_share_0", "peak_share_neg"]].round(2).to_string())
    print("\nNational medians:")
    for c in ["lc_published", "c_m3_p10", "c_m10_p10", "c_m5_p5", "c_m3_p3", "c_m10_p3", "lstar_m10_p10", "peak_lag_median", "peak_lag_mean",
              "peak_share_pos", "peak_share_0", "peak_share_neg"]:
        print("  %-18s median %6.2f  by sea %s" % (c, np.nanmedian(est[c]), est.groupby("sea")[c].median().round(2).to_dict()))
    # share of mouths with tau_adj > 0 at negative lags, and where the curve peaks
    neg = (lags < 0)
    print("mouths with any positive tau_adj at lags -10..-1:", int((tau_a[:, neg] > 0).any(axis=1).sum()),
          "; mean tau_adj at lag 0 %.3f, at -3..-1 %.3f, at +1..+3 %.3f, at +4..+10 %.3f" % (
              np.nanmean(tau_a[:, lags == 0]), np.nanmean(tau_a[:, (lags >= -3) & (lags <= -1)]), np.nanmean(tau_a[:, (lags >= 1) & (lags <= 3)]),
              np.nanmean(tau_a[:, (lags >= 4) & (lags <= 10)])))
    # rank correlation of the estimators with log area (as in the paper, mouth level here)
    from scipy import stats
    la = np.log(est.upland_km2)
    for c in ["c_m3_p10", "c_m10_p10", "peak_lag_median", "peak_lag_mean"]:
        v = np.isfinite(est[c])
        r = stats.spearmanr(la[v], est[c][v])
        print("  spearman(log area, %s) = %.3f (p %.3g)" % (c, r.statistic, r.pvalue))
    r = stats.spearmanr(est.c_m3_p10, est.peak_lag_median)
    print("  spearman(c_m3_p10, peak_lag_median) = %.3f" % r.statistic)

    # ---------------------------------------------------------------- synthetic test with a known coupling lag
    # H: AR(1) daily surge-like series with seasonal cycle; Q: response of a catchment to a forcing correlated with H's innovation,
    # with a linear-reservoir kernel of known peak lag k and recession time tr; persistence of Q rises with tr.
    nd = Q.shape[0]
    t = np.arange(nd)
    season = np.cos(2 * np.pi * (cal.didx - 15) / 365.25)
    rows = []
    for k in (0, 1, 2, 3, 5):
        for tr in (2, 5, 10, 20):
            Hs, Qs = [], []
            for j in range(20):
                eps = rng.standard_normal(nd)
                h = np.empty(nd); h[0] = 0
                for i in range(1, nd):
                    h[i] = 0.6 * h[i - 1] + eps[i]
                h = h + 0.8 * season
                forcing = 0.7 * eps + 0.7 * rng.standard_normal(nd) + 0.8 * season   # shared storm innovation at lag 0
                kern = np.exp(-np.arange(0, 60) / tr); kern[:k] = 0.0 if k else kern[:k]
                # kernel that starts at day k and recedes over tr days (peak at lag k)
                kern = np.r_[np.zeros(k), np.exp(-np.arange(0, 60) / tr)]
                q = np.convolve(np.exp(0.5 * forcing), kern)[:nd]
                Hs.append(h); Qs.append(q)
            Hs, Qs = np.column_stack(Hs), np.column_stack(Qs)
            _, ta, lg, o, _ = lag_stats(Qs, Hs, cal)
            rows.append({"k_true": k, "recession_d": tr, "c_m3_p10": np.nanmedian(o["c_m3_p10"]), "c_m10_p10": np.nanmedian(o["c_m10_p10"]),
                         "c_m5_p5": np.nanmedian(o["c_m5_p5"]), "lstar": np.nanmedian(o["lstar_m10_p10"]),
                         "peak_lag_median": np.nanmedian(o["peak_lag_median"]), "peak_lag_mean": np.nanmedian(o["peak_lag_mean"]),
                         "NJ": np.nanmedian(o["NJ"])})
            print(rows[-1])
    pd.DataFrame(rows).to_csv(OUT + "/r2_lag_synthetic.csv", index=False)
