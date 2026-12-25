"""r7_surge_climatology.py: Monthly climatology of the daily maximum surge S and TWLd at the P1 stations
of the set A mouths by sea, the share of days above the all-year 95th percentile by month, and the Mediterranean surge cluster peaks
by month with their joint-event share. Output analysis/out/r7_surge_climatology.csv, r7_surge_events_med_by_month.csv, r7_summary.json."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from r1_load_and_check import load_s00, E, OUT

Q, H, Hall, cal, mouths, dates = load_s00()
sea = mouths.sea.values; mo = cal.month
S = Hall["S_p1"]; TW = Hall["TWLd_p1"]
rows = []
for sc in ["Black Sea", "Marmara", "Aegean", "Mediterranean"]:
    m = sea == sc
    for v, X in (("S", S), ("TWLd", TW)):
        p95 = np.nanquantile(X[:, m], 0.95, axis=0)
        for k in range(1, 13):
            d = X[mo == k][:, m]
            rows.append({"sea": sc, "variable": v, "month": k, "mean_dmax_cm": float(np.nanmean(d) * 100),
                         "share_days_above_p95": float(np.nanmean(d > p95[None, :])), "all_year_share": 0.05, "n_mouths": int(m.sum())})
clim = pd.DataFrame(rows)
clim.to_csv(OUT + "/r7_surge_climatology.csv", index=False)
# Mediterranean surge events by month and joint share
obs = E.mouth_chain(Q, S, cal, None, depth="full")
ev = []
for sc in ["Black Sea", "Marmara", "Aegean", "Mediterranean"]:
    for j in np.flatnonzero(sea == sc):
        pairs = obs.pairs[j]; th = set(pairs[:, 0].tolist())
        xh = np.ascontiguousarray(S[:, j]); uH = np.nanquantile(xh, 0.95); buf = np.empty(xh.size, np.int64)
        kh = E.runs_peaks(xh, float(uH), 3, buf); hp = buf[:kh]
        for t in hp:
            ev.append({"sea": sc, "hyriv": int(mouths.hyriv[j]), "month": int(mo[t]), "joint": int(t in th), "value_cm": float(xh[t] * 100)})
ev = pd.DataFrame(ev)
bym = ev.groupby(["sea", "month"]).agg(n_events=("joint", "size"), n_joint=("joint", "sum"), mean_value_cm=("value_cm", "mean")).reset_index()
bym["joint_share"] = bym.n_joint / bym.n_events
bym.to_csv(OUT + "/r7_surge_events_by_month.csv", index=False)
med = ev[ev.sea == "Mediterranean"]
summary = {
    "surge_clim_med_jan_cm": float(clim[(clim.sea == "Mediterranean") & (clim.variable == "S") & (clim.month == 1)].mean_dmax_cm.iloc[0]),
    "surge_clim_med_jul_cm": float(clim[(clim.sea == "Mediterranean") & (clim.variable == "S") & (clim.month == 7)].mean_dmax_cm.iloc[0]),
    "surge_clim_ae_jan_cm": float(clim[(clim.sea == "Aegean") & (clim.variable == "S") & (clim.month == 1)].mean_dmax_cm.iloc[0]),
    "surge_clim_ae_jul_cm": float(clim[(clim.sea == "Aegean") & (clim.variable == "S") & (clim.month == 7)].mean_dmax_cm.iloc[0]),
    "surge_clim_bs_jan_cm": float(clim[(clim.sea == "Black Sea") & (clim.variable == "S") & (clim.month == 1)].mean_dmax_cm.iloc[0]),
    "surge_clim_bs_jul_cm": float(clim[(clim.sea == "Black Sea") & (clim.variable == "S") & (clim.month == 7)].mean_dmax_cm.iloc[0]),
    "surge_exc_med_jul": float(clim[(clim.sea == "Mediterranean") & (clim.variable == "S") & (clim.month == 7)].share_days_above_p95.iloc[0]),
    "surge_exc_med_jan": float(clim[(clim.sea == "Mediterranean") & (clim.variable == "S") & (clim.month == 1)].share_days_above_p95.iloc[0]),
    "surge_p95_med_cm_median": float(np.median(np.nanquantile(S[:, sea == "Mediterranean"], 0.95, axis=0)) * 100),
    "twld_clim_med_jan_cm": float(clim[(clim.sea == "Mediterranean") & (clim.variable == "TWLd") & (clim.month == 1)].mean_dmax_cm.iloc[0]),
    "twld_clim_med_jul_cm": float(clim[(clim.sea == "Mediterranean") & (clim.variable == "TWLd") & (clim.month == 7)].mean_dmax_cm.iloc[0]),
    "surge_events_med_jul_n": int((med.month == 7).sum()), "surge_events_med_jul_joint": int(med[med.month == 7].joint.sum()),
    "surge_events_med_winter_n": int(med.month.isin([11, 12, 1, 2, 3]).sum()), "surge_events_med_winter_joint": int(med[med.month.isin([11, 12, 1, 2, 3])].joint.sum()),
}
summary["surge_clim_med_range_cm"] = max(clim[(clim.sea == "Mediterranean") & (clim.variable == "S")].mean_dmax_cm) - min(clim[(clim.sea == "Mediterranean") & (clim.variable == "S")].mean_dmax_cm)
summary["surge_clim_ae_range_cm"] = max(clim[(clim.sea == "Aegean") & (clim.variable == "S")].mean_dmax_cm) - min(clim[(clim.sea == "Aegean") & (clim.variable == "S")].mean_dmax_cm)
summary["surge_clim_bs_range_cm"] = max(clim[(clim.sea == "Black Sea") & (clim.variable == "S")].mean_dmax_cm) - min(clim[(clim.sea == "Black Sea") & (clim.variable == "S")].mean_dmax_cm)
json.dump(summary, open(OUT + "/r7_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
