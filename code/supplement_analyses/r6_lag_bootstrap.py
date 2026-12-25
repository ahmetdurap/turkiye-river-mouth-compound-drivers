"""r6_lag_bootstrap.py: water-year bootstrap bands (B = 199, the secondary-statistic count of plan K1) of the matched-peak lag
(median and mean per mouth) and of the centroid lag on the symmetric window [-10, +10], for the revised Figure 6 and Table S2.
Same resampling as the P2 run (whole water years drawn with replacement, thresholds, declustering and matching repeated)."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
import sys, time
import numpy as np, pandas as pd
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
from r1_load_and_check import load_s00, E, OUT, WS
from r2_lag_diagnostics import centroid
from p2lib import inference as I
from p2lib.common_events import resampled_calendar

B = 199
Q, H, Hall, cal, mouths, dates = load_s00()
z = np.load(WS + "/cache/p2_mouth_series_v2.npz", allow_pickle=False)
rows_w1 = np.flatnonzero(z["w1"])
ical = I.Calendar(z["water_year"][rows_w1], z["month"][rows_w1], z["day"][rows_w1])
rng = np.random.default_rng(20260927)
nm = Q.shape[1]
med = np.full((B, nm), np.nan); mean = np.full((B, nm), np.nan); c10 = np.full((B, nm), np.nan); c310 = np.full((B, nm), np.nan)
t0 = time.time()
for b in range(B):
    idx, ys = ical.boot_index(rng)
    bc = resampled_calendar(cal, idx, ys)
    Qb, Hb = Q[idx], H[idx]
    res = E.mouth_chain(Qb, Hb, bc, None, depth="full")
    med[b] = [np.median(p[:, 2]) if len(p) else np.nan for p in res.pairs]
    mean[b] = [np.mean(p[:, 2]) if len(p) else np.nan for p in res.pairs]
    aQ = E.pit_adjust(E.q_transform(Qb), bc.didx, 15); aH = E.pit_adjust(Hb, bc.didx, 15)
    ta, _, _, _ = E.lag_search(aQ, aH, -10, 10)
    lags = np.arange(-10, 11)
    c10[b] = centroid(ta, lags)
    sel = lags >= -3
    c310[b] = centroid(ta[:, sel], lags[sel])
    if b % 20 == 0:
        print("replicate %d (%.0f s)" % (b, time.time() - t0), flush=True)
out = mouths.copy()
for name, arr in (("peak_lag_median", med), ("peak_lag_mean", mean), ("c_m10_p10", c10), ("c_m3_p10", c310)):
    out[name + "_lo"] = np.nanpercentile(arr, 5, axis=0); out[name + "_hi"] = np.nanpercentile(arr, 95, axis=0)
    out[name + "_boot_median"] = np.nanmedian(arr, axis=0)
out.to_csv(OUT + "/r6_lag_bootstrap_bands.csv", index=False)
np.savez(OUT + "/r6_lag_bootstrap_reps.npz", med=med, mean=mean, c10=c10, c310=c310, hyriv=mouths.hyriv.values)
print("done", time.time() - t0)
