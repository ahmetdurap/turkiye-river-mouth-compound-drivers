"""Write the discharge CSV files, water-level sample and level-term files and the event tables from data/series/p2_mouth_series_v2.npz.

Primary configuration S00: MERRA-2 discharge member, window W1 (water years 1981-09-01 to 2024-08-31), set A (59 river
mouths), coastal level paired station P1. Thresholds, declustering and one-to-one matching are those of the analysis
library (code/p2lib/events.py, mouth_chain). The joint-event counts are checked against the released result tables.

Usage (from the repository root):
    python tools/derive_from_series.py --out data
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.environ.setdefault("P2_ROOT", ROOT)
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(ROOT, "code"))


def write_gz(frame, path, float_format):
    frame.to_csv(path, index=False, float_format=float_format, lineterminator="\n",
                 compression={"method": "gzip", "compresslevel": 9, "mtime": 0})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="output folder (laid out like data/)")
    out = ap.parse_args().out
    import p2lib  # noqa: F401  (sets the numba cache folder before numba is imported)
    import p2_config as C
    os.makedirs(C.NUMBA_CACHE, exist_ok=True)
    os.environ.setdefault("NUMBA_CACHE_DIR", C.NUMBA_CACHE)
    from p2lib import events as E
    from p2lib.common_events import Calendar

    z = np.load(os.path.join(ROOT, "data", "series", "p2_mouth_series_v2.npz"), allow_pickle=False)
    dates = z["dates"].astype("datetime64[D]").astype(str)
    hyriv = z["hyriv"]
    for sub in ("discharge", "water_level", "events"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)

    def wide(key, rows, digits, path):
        frame = pd.DataFrame(np.asarray(z[key], np.float64)[rows], columns=[str(h) for h in hyriv])
        frame.insert(0, "date", dates[rows])
        write_gz(frame, path, "%%.%df" % digits)
        return frame

    allrows = np.arange(dates.size)
    q = wide("Q_merra2", allrows, 3, os.path.join(out, "discharge", "discharge_merra2_1980_2024.csv.gz"))
    era5_rows = np.flatnonzero(np.isfinite(z["Q_era5"]).any(axis=1))
    wide("Q_era5", era5_rows, 3, os.path.join(out, "discharge", "discharge_era5_member.csv.gz"))
    q[q.date.str.startswith("2000-01")].to_csv(os.path.join(out, "discharge", "sample_discharge_merra2_2000_01.csv"),
                                               index=False, float_format="%.3f", lineterminator="\n")
    # the full level series (S_p1, TWLd_p1) stay in the series file; a readable sample year is written here
    sel = np.flatnonzero(np.char.startswith(dates.astype(str), "2000-"))
    for key, name in (("S_p1", "sample_surge_dmax_2000.csv"), ("TWLd_p1", "sample_twld_dmax_2000.csv")):
        frame = pd.DataFrame(np.asarray(z[key], np.float64)[sel], columns=[str(h) for h in hyriv])
        frame.insert(0, "date", dates[sel])
        frame.to_csv(os.path.join(out, "water_level", name), index=False, float_format="%.4f", lineterminator="\n")
    years = z["level_years"]
    lt = pd.DataFrame({"water_year": np.repeat(years, hyriv.size), "hyriv": np.tile(hyriv, years.size),
                       "station_index": np.tile(z["p1_station"], years.size),
                       "level_term_m": np.asarray(z["L_p1_plain_m"], np.float64).ravel(),
                       "reference_level_m": np.tile(np.asarray(z["Lref_p1_plain_m"], np.float64), years.size)})
    lt.to_csv(os.path.join(out, "water_level", "level_term_by_water_year.csv"), index=False, float_format="%.5f",
              lineterminator="\n")

    # event tables, S00
    rows = np.flatnonzero(z["w1"])
    cols = np.flatnonzero(z["set_a_pre_g1"])
    Q = np.asarray(z["Q_merra2"], np.float64)[rows][:, cols]
    cal = Calendar(np.asarray(z["water_year"], np.int64)[rows], np.asarray(z["month"], np.int64)[rows],
                   np.asarray(z["day"], np.int64)[rows])
    d = dates[rows]
    peaks, joint, cond = [], [], []
    counts = {}
    for var, pair in (("S", "Q_S"), ("TWLd", "Q_TWLd")):
        H = np.asarray(z[var + "_p1"], np.float64)[rows][:, cols]
        res = E.mouth_chain(Q, H, cal, None, depth="full")
        counts[pair] = dict(zip(hyriv[cols].tolist(), res["NJ"].astype(int).tolist()))
        for j, c in enumerate(cols):
            h = int(hyriv[c])
            pr = res.pairs[j]
            for th, tq, lag in pr:
                joint.append((h, pair, d[th], d[tq], int(lag), H[th, j], Q[tq, j]))
            SH, SQ = res.SH[j], res.SQ[j]
            for sample, arr in (("S_H", SH), ("S_Q", SQ)):
                for t, own, other in arr:
                    cond.append((h, pair, sample, d[int(t)], own, other))
            for t, own, _ in SH:
                peaks.append((h, var, d[int(t)], own, res["u_H"][j]))
            if pair == "Q_S":
                for t, own, _ in SQ:
                    peaks.append((h, "Q", d[int(t)], own, res["u_Q"][j]))
    pd.DataFrame(peaks, columns=["hyriv", "variable", "peak_date", "peak_value", "threshold"]).sort_values(
        ["hyriv", "variable", "peak_date"]).to_csv(os.path.join(out, "events", "cluster_peaks_S00.csv"), index=False,
                                                    float_format="%.4f", lineterminator="\n")
    pd.DataFrame(joint, columns=["hyriv", "pair", "date_level_peak", "date_discharge_peak", "lag_days",
                                 "level_peak_m", "discharge_peak_m3s"]).sort_values(["hyriv", "pair", "date_level_peak"]).to_csv(
        os.path.join(out, "events", "joint_events_S00.csv"), index=False, float_format="%.4f", lineterminator="\n")
    pd.DataFrame(cond, columns=["hyriv", "pair", "sample", "peak_date", "own_peak_value", "other_window_max"]).sort_values(
        ["hyriv", "pair", "sample", "peak_date"]).to_csv(os.path.join(out, "events", "conditional_samples_S00.csv"),
                                                         index=False, float_format="%.4f", lineterminator="\n")

    # checks against the released result tables
    tab = pd.read_csv(os.path.join(ROOT, "data", "results", "tables", "p2_dependence_mouth_v1.csv"))
    t = tab[tab.config_id == "S00"].set_index("hyriv")
    ok = sum(int(t.loc[h, "NJ"]) == n for h, n in counts["Q_S"].items())
    print("joint events (Q, S): %d mouths, N_J equal to p2_dependence_mouth_v1 at %d; total %d" % (len(counts["Q_S"]), ok, sum(counts["Q_S"].values())))
    print("peaks %d, joint events %d, conditional pairs %d" % (len(peaks), len(joint), len(cond)))


if __name__ == "__main__":
    main()
