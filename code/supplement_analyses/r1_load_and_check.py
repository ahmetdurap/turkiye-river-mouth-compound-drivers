"""r1_load_and_check.py: load the S00 series (MERRA-2, W1, set A, P1 station, surge S) in the container and check that the
observed event chain of p2lib reproduces the P2 table (N_J, l_c, tau at l_c) before any new diagnostic is computed.
Reads only; writes to analysis/out."""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
import os, sys, json
import numpy as np
import pandas as pd

WS = _P2
sys.path.insert(0, WS + "/code")
os.environ.setdefault("NUMBA_CACHE_DIR", __import__("tempfile").gettempdir() + "/p2_numba_cache")
os.environ.setdefault("PYTHONPYCACHEPREFIX", __import__("tempfile").gettempdir() + "/p2_pycache")
# p2_config points at C:/ paths; only NUMBA_CACHE and PYCACHE_PREFIX are read at import, patch before importing p2lib
import p2_config as C
C.NUMBA_CACHE = __import__("tempfile").gettempdir() + "/p2_numba_cache"
C.PYCACHE_PREFIX = __import__("tempfile").gettempdir() + "/p2_pycache"
import p2lib
from p2lib import events as E
from p2lib.common_events import Calendar, ChainOptions

OUT = _P2 + "/revised/analysis/out"
os.makedirs(OUT, exist_ok=True)


def load_s00(level_var="S_p1", member="Q_merra2", window="w1", mouth_set="set_a_pre_g1"):
    z = np.load(WS + "/cache/p2_mouth_series_v2.npz", allow_pickle=False)
    rows = np.flatnonzero(z[window])
    cols = np.flatnonzero(z[mouth_set])
    Q = np.asarray(z[member], np.float64)[rows][:, cols]
    H = np.asarray(z[level_var], np.float64)[rows][:, cols]
    Hall = {v: np.asarray(z[v], np.float64)[rows][:, cols] for v in ("S_p1", "TWLd_p1", "TWL_p1")}
    cal = Calendar(np.asarray(z["water_year"], np.int64)[rows], np.asarray(z["month"], np.int64)[rows], np.asarray(z["day"], np.int64)[rows])
    mouths = pd.DataFrame({"hyriv": z["hyriv"][cols], "name": z["river_basin_name"][cols], "sea": z["sea_r2"][cols],
                           "block": z["block_set_a_pre_g1"][cols], "dam_flag": z["dam_flag"][cols], "upland_km2": z["upland_km2"][cols],
                           "glofas_paired": z["glofas_paired"][cols], "p1_station": z["p1_station"][cols]})
    dates = np.asarray(z["dates"])[rows]
    return Q, H, Hall, cal, mouths, dates


if __name__ == "__main__":
    Q, H, Hall, cal, mouths, dates = load_s00()
    print("days", Q.shape[0], "mouths", Q.shape[1], "water years", cal.ny, dates[0], dates[-1])
    res = E.mouth_chain(Q, H, cal, None, depth="full")
    tab = pd.read_csv(WS + "/tables/p2_dependence_mouth_v1.csv")
    t = tab[(tab.config_id == "S00")].set_index("hyriv")
    chk = pd.DataFrame({"hyriv": mouths.hyriv, "NJ_chain": res["NJ"], "lc_chain": res["lc"], "tau_adj_lc_chain": res["tau_adj_lc"],
                        "n_H": res["n_H"], "n_Q": res["n_Q"]}).set_index("hyriv")
    chk["NJ_table"] = t.loc[chk.index, "NJ"]
    chk["lc_table"] = t.loc[chk.index, "lc"]
    chk["tau_adj_lc_table"] = t.loc[chk.index, "tau_adj_lc"]
    chk["N1_mean_table"] = t.loc[chk.index, "N1_mean"]
    chk["E_table"] = t.loc[chk.index, "E"]
    print("NJ equal at", int((chk.NJ_chain == chk.NJ_table).sum()), "of", len(chk))
    print("lc equal at", int((chk.lc_chain == chk.lc_table).sum()), "of", len(chk))
    print("max |tau_adj_lc diff|", float((chk.tau_adj_lc_chain - chk.tau_adj_lc_table).abs().max()))
    print(chk.head(8).to_string())
    chk.to_csv(OUT + "/r1_chain_check.csv")
