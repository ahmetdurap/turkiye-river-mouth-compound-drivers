"""r3_pooled_subsets_rotation_subperiods.py: (central analyses without regulated and lake-affected mouths),
9 (rotation test: influential blocks), 10 (temporal change within the record) and 3 (absolute joint frequencies), all from the S00
observed chain and the stored N1 and bootstrap replicate chunks of the P2 run (cache/p2_p2_S00_{N1,BOOT}_chunk*.npz), so that the
numbers rest on the same replicates as the published ones. Outputs to analysis/out/r3_*.csv."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
import glob, os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from r1_load_and_check import load_s00, E, OUT, WS

LO, HI, NY = -3, 10, 43
COLS = E.ReplicateResult.columns(LO, HI, NY)
IX = {c: k for k, c in enumerate(COLS)}
NJ_COL = IX["NJ"]
NJY = [IX["nj_year_%03d" % k] for k in range(NY)]
LAKE_OTHER = {20591254, 20576932, 20655321}       # facts n_set_a_other_lake_crossings
DURUSU = 20583903


def load_chunks(kind):
    files = sorted(glob.glob(WS + "/cache/p2_p2_S00_%s_chunk*_v1.npz" % kind))
    arrs = []
    for f in files:
        z = np.load(f, allow_pickle=False)
        arrs.append(z["data"])
    X = np.concatenate(arrs, axis=0)
    return X


def pooled_E(T, nm, w, mask, c=0.5):
    return float(np.sum(w[mask] * T[mask]) / np.sum(w[mask] * nm[mask]))


def coast_position(sea, lon, lat):
    rank = {"Black Sea": 0, "Aegean": 1, "Mediterranean": 2, "Marmara": 3}.get(sea, 4)
    within = -lon if sea == "Black Sea" else (-lat if sea == "Aegean" else lon)
    return rank * 1000.0 + within


def between_sea(stat, labels):
    labs, inv = np.unique(labels, return_inverse=True)
    k, n = labs.size, stat.size
    means = np.bincount(inv, weights=stat, minlength=k) / np.bincount(inv, minlength=k)
    between = float(((means[inv] - stat.mean()) ** 2).sum())
    within = float(((stat - means[inv]) ** 2).sum())
    s2 = within / (n - k)
    return between / s2 if s2 > 0 else np.inf


def rotation_p(stat, sea, pos):
    order = np.argsort(pos, kind="stable")
    stat, sea = stat[order], sea[order]
    nb = stat.size
    s_obs = between_sea(stat, sea)
    null = np.array([between_sea(stat, np.roll(sea, int(s))) for s in range(1, nb)])
    return s_obs, (1.0 + (null >= s_obs).sum()) / (null.size + 1.0), nb, null


if __name__ == "__main__":
    Q, H, Hall, cal, mouths, dates = load_s00()
    master = pd.read_csv(WS + "/tables/p2_outlets_master_v4.csv").set_index("hyriv")
    mouths["lon"] = master.loc[mouths.hyriv, "lon_mouth"].values
    mouths["lat"] = master.loc[mouths.hyriv, "lat_mouth"].values
    obs = E.mouth_chain(Q, H, cal, None, depth="full")
    T = obs["NJ"]
    N1 = load_chunks("N1")
    BOOT = load_chunks("BOOT")
    print("N1 replicates", N1.shape, "BOOT replicates", BOOT.shape)
    nm = N1[:, :, NJ_COL].mean(axis=0)
    tab = pd.read_csv(WS + "/tables/p2_dependence_mouth_v1.csv")
    t0 = tab[tab.config_id == "S00"].set_index("hyriv").loc[mouths.hyriv]
    print("N1 mean check: max abs diff vs table", float(np.abs(nm - t0.N1_mean.values).max()))
    # block weights: 1 / (mouths in the block)
    blk = mouths.block.values
    cnt = pd.Series(blk).value_counts()
    w = np.array([1.0 / cnt[b] for b in blk])
    sea = mouths.sea.values
    TB = BOOT[:, :, NJ_COL]
    # bootstrap replicates hold the resampled NJ; the null mean is held fixed (published convention)

    # ------------------------------------------------------------ comment 8: subsets
    dam = mouths.dam_flag.values.astype(bool)
    lake = np.isin(mouths.hyriv.values, list(LAKE_OTHER | {DURUSU}))
    subsets = {"all set A": np.ones(len(mouths), bool), "unregulated (no dam flag)": ~dam, "no lake crossing": ~lake,
               "unregulated and no lake crossing": ~dam & ~lake, "regulated only": dam}
    rows = []
    for name, mk in subsets.items():
        for scope in ["national", "Black Sea", "Aegean", "Mediterranean", "Marmara"]:
            m = mk & ((sea == scope) if scope != "national" else np.ones(len(mouths), bool))
            if m.sum() == 0:
                continue
            e = pooled_E(T, nm, w, m)
            eb = np.array([pooled_E(TB[b], nm, w, m) for b in range(TB.shape[0])])
            lo, hi = np.percentile(eb, [5, 95])
            rows.append({"subset": name, "scope": scope, "n_mouths": int(m.sum()), "E_pooled": e, "E_lo": lo, "E_hi": hi,
                         "band_above_1": bool(lo > 1)})
    sub = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(sub.round(3).to_string())
    sub.to_csv(OUT + "/r3_pooled_E_subsets.csv", index=False)
    # published national check
    print("published national pooled E 1.40 (1.32 to 1.57):", sub[(sub.subset == "all set A") & (sub.scope == "national")].round(3).to_dict("records"))

    # ------------------------------------------------------------ comment 9: rotation test, leave one block out
    logE_i = np.log((T + 0.5) / (nm + 0.5))
    blocks = np.unique(blk)
    bstat, bsea, bpos, bid = [], [], [], []
    for b in blocks:
        mk = blk == b
        s = str(sea[mk][0])
        if s == "Marmara":
            continue
        bstat.append(float(np.nanmean(logE_i[mk]))); bsea.append(s); bid.append(int(b))
        bpos.append(coast_position(s, float(np.nanmean(mouths.lon.values[mk])), float(np.nanmean(mouths.lat.values[mk]))))
    bstat, bsea, bpos, bid = np.array(bstat), np.array(bsea), np.array(bpos), np.array(bid)
    s_obs, p, nb, null = rotation_p(bstat, bsea, bpos)
    print("rotation test: nb %d, stat_obs %.3f, p %.4f (published 0.026), rank of observed among %d arrangements: %d" % (
        nb, s_obs, p, nb, int((null >= s_obs).sum()) + 1))
    loo = []
    for j in range(nb):
        keep = np.ones(nb, bool); keep[j] = False
        so, pj, nbj, nl = rotation_p(bstat[keep], bsea[keep], bpos[keep])
        loo.append({"dropped_block": int(bid[j]), "sea": bsea[j], "logE_block": bstat[j], "p_rotation": pj, "stat": so, "n_blocks": nbj})
    loo = pd.DataFrame(loo)
    print(loo.sort_values("p_rotation", ascending=False).head(8).round(4).to_string())
    print("leave-one-block-out rotation p: min %.4f, max %.4f, at most 0.05 in %d of %d" % (loo.p_rotation.min(), loo.p_rotation.max(),
                                                                                             int((loo.p_rotation <= 0.05).sum()), nb))
    loo.to_csv(OUT + "/r3_rotation_leave_one_block_out.csv", index=False)
    # the same with the observed arrangement counted or not, and the plain (non-exact) reading
    print("p without the observed arrangement in the denominator: %.4f" % ((null >= s_obs).sum() / null.size))
    # also: pairwise (two-sea) rotation tests, Black Sea vs Aegean, Black Sea vs Mediterranean, Aegean vs Mediterranean
    for a, b_ in (("Black Sea", "Aegean"), ("Black Sea", "Mediterranean"), ("Aegean", "Mediterranean")):
        mk = np.isin(bsea, [a, b_])
        so, pp, nbp, _ = rotation_p(bstat[mk], bsea[mk], bpos[mk])
        print("  pairwise rotation %s vs %s: nb %d, p %.4f" % (a, b_, nbp, pp))

    # ------------------------------------------------------------ comment 10: subperiods (first 21 against last 22 water years)
    years = cal.years
    nj_obs_y = obs.nj_year                      # (59, 43)
    nj_null_y = N1[:, :, NJY].mean(axis=0)      # (59, 43) null mean per water year
    first = np.arange(NY) < 21
    rows = []
    for scope in ["national", "Black Sea", "Aegean", "Mediterranean", "Marmara"]:
        m = (sea == scope) if scope != "national" else np.ones(len(mouths), bool)
        for label, ym in (("1981 to 2001 (21 wy)", first), ("2002 to 2023 (22 wy)", ~first)):
            To = nj_obs_y[:, ym].sum(axis=1); Nn = nj_null_y[:, ym].sum(axis=1)
            e = pooled_E(To, Nn, w, m)
            rate = float(np.sum(w[m] * To[m]) / np.sum(w[m]) / ym.sum())
            rows.append({"scope": scope, "period": label, "n_mouths": int(m.sum()), "E_pooled": e, "NJ_per_wy_blockweighted": rate,
                         "null_NJ_per_wy": float(np.sum(w[m] * Nn[m]) / np.sum(w[m]) / ym.sum())})
    sp = pd.DataFrame(rows)
    print(sp.round(3).to_string())
    sp.to_csv(OUT + "/r3_subperiod_E.csv", index=False)
    # mouth-level: share of mouths with E higher in the second half
    To1, Nn1 = nj_obs_y[:, first].sum(axis=1), nj_null_y[:, first].sum(axis=1)
    To2, Nn2 = nj_obs_y[:, ~first].sum(axis=1), nj_null_y[:, ~first].sum(axis=1)
    E1 = (To1 + 0.5) / (Nn1 + 0.5); E2 = (To2 + 0.5) / (Nn2 + 0.5)
    print("mouths with E higher in the second half: %d of %d; median E first %.2f second %.2f" % (int((E2 > E1).sum()), len(E1), np.median(E1), np.median(E2)))
    # seasonality of joint events by half: month distribution
    trend = pd.read_csv(WS + "/tables/p2_dependence_trend_v1.csv")
    tr = trend[(trend.config_id == "S00") & (trend.row_type == "mouth")]
    print("trend table: mouths with split_p <= 0.05:", int((tr.split_p <= 0.05).sum()), "of", int(tr.split_p.notna().sum()),
          "; slope_NJ p_perm <= 0.05:", int((tr.slope_NJ_p_perm <= 0.05).sum()), "; median slope per decade", round(float(tr.slope_NJ_per_decade.median()), 3))

    # ------------------------------------------------------------ comment 3: absolute joint frequencies
    lags_all = [p[:, 2] for p in obs.pairs]
    rows = []
    for m in range(len(mouths)):
        lg = lags_all[m]
        rows.append({"hyriv": int(mouths.hyriv[m]), "sea": sea[m], "NJ": int(T[m]), "NJ_per_wy": T[m] / NY, "N1_mean_per_wy": nm[m] / NY,
                     "E": (T[m] + 0.5) / (nm[m] + 0.5), "n_same_day": int((lg == 0).sum()), "n_within_1d": int((np.abs(lg) <= 1).sum()),
                     "n_within_3d": int((np.abs(lg) <= 3).sum()), "n_Q_after_4_to_10d": int((lg >= 4).sum()), "n_Q_before": int((lg < 0).sum()),
                     "n_H_clusters": int(obs["n_H"][m]), "n_Q_clusters": int(obs["n_Q"][m])})
    af = pd.DataFrame(rows)
    af.to_csv(OUT + "/r3_absolute_joint_frequencies.csv", index=False)
    print(af.describe().round(2).to_string())
    print("national medians per water year: NJ %.2f, same day %.2f, within 1 d %.2f, within 3 d %.2f, Q 4 to 10 d after %.2f, Q before %.2f" % (
        af.NJ_per_wy.median(), (af.n_same_day / NY).median(), (af.n_within_1d / NY).median(), (af.n_within_3d / NY).median(),
        (af.n_Q_after_4_to_10d / NY).median(), (af.n_Q_before / NY).median()))
    print("share of joint events within 1 d (pooled): %.2f; within 3 d: %.2f; 4 to 10 d: %.2f; before: %.2f" % (
        af.n_within_1d.sum() / af.NJ.sum(), af.n_within_3d.sum() / af.NJ.sum(), af.n_Q_after_4_to_10d.sum() / af.NJ.sum(), af.n_Q_before.sum() / af.NJ.sum()))
    print("by sea NJ per wy:", af.groupby("sea").NJ_per_wy.median().round(2).to_dict(), "same-day per wy:", (af.assign(r=af.n_same_day / NY).groupby("sea").r.median()).round(2).to_dict())
