"""Lay the released data out in the folders the analysis scripts read (tables/, cache/, revised/).

Nothing in data/ is changed and existing files are not overwritten. HydroSHEDS attribute values are not distributed with
this repository; with --hydrorivers they are joined by HYRIV_ID from the user's own copy of HydroRIVERS (the .dbf or .shp
of the Europe and Middle East file, HydroRIVERS_v10_eu). Without it the column upland_km2 is created empty, which is enough
for the event chain and the dependence statistics; the scripts that draw or tabulate upland area need the join.

Usage (from the repository root):
    python tools/prepare_workspace.py [--hydrorivers PATH]
"""
import argparse
import os
import shutil

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
DATA = os.path.join(ROOT, "data")


def copy_tree(src, dst):
    for folder, _, files in os.walk(src):
        rel = os.path.relpath(folder, src)
        out = os.path.normpath(os.path.join(dst, rel))
        os.makedirs(out, exist_ok=True)
        for name in files:
            target = os.path.join(out, name)
            if not os.path.exists(target):
                shutil.copyfile(os.path.join(folder, name), target)


def hydrorivers(path, wanted):
    import shapefile
    base = os.path.splitext(path)[0]
    found = {}
    with shapefile.Reader(dbf=open(base + ".dbf", "rb")) as reader:
        names = [f[0] for f in reader.fields[1:]]
        i_id, i_up, i_dis, i_next = (names.index(n) for n in ("HYRIV_ID", "UPLAND_SKM", "DIS_AV_CMS", "NEXT_DOWN"))
        for rec in reader.iterRecords():
            if rec[i_id] in wanted:
                found[rec[i_id]] = (float(rec[i_up]), float(rec[i_dis]), int(rec[i_next]))
    return found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hydrorivers", default=None)
    args = ap.parse_args()
    tables = os.path.join(ROOT, "tables")
    copy_tree(os.path.join(DATA, "results", "tables"), tables)
    copy_tree(os.path.join(DATA, "results", "tables_IJC"), os.path.join(tables, "IJC"))
    copy_tree(os.path.join(DATA, "results", "supplement", "out"), os.path.join(ROOT, "revised", "analysis", "out"))
    copy_tree(os.path.join(DATA, "results", "supplement", "tables"), os.path.join(ROOT, "revised", "tables"))
    cache = os.path.join(ROOT, "cache")
    os.makedirs(cache, exist_ok=True)
    os.makedirs(os.path.join(ROOT, "logs"), exist_ok=True)

    mouths = pd.read_csv(os.path.join(DATA, "mouths", "river_mouths.csv"))
    attrs = hydrorivers(args.hydrorivers, set(int(h) for h in mouths.hyriv)) if args.hydrorivers else {}
    upland = {h: v[0] for h, v in attrs.items()}

    master = mouths.rename(columns={"set_A": "set_a_pre_g1", "set_B": "set_b", "set_C": "set_c", "sea": "sea_r2",
                                    "sea_alternative_label": "sea_dao", "alternative_label_point_km": "dao_point_km",
                                    "set_A_exclusion_reason": "set_a_exclusion"})
    master.insert(master.columns.get_loc("lat_mouth") + 1, "upland_km2", master.hyriv.map(upland))
    master["dis_av_cms"] = master.hyriv.map({h: v[1] for h, v in attrs.items()})
    master["hyriv_next_down"] = master.hyriv.map({h: v[2] for h, v in attrs.items()})
    master["annual_flow_km3"] = master.dis_av_cms * 365.25 * 86400 / 1e9
    master["dor"] = master.reservoir_capacity_up_km3 / master.annual_flow_km3
    master.to_csv(os.path.join(tables, "p2_outlets_master_v4.csv"), index=False)

    # result tables from which the column upland_km2 was removed
    for name in ("p2_dependence_mouth_v1", "p2_jrp_nonstationary_v1",
                 "p2_catchment_soil_v1", "p2_lagoon_candidates_v1"):
        path = os.path.join(tables, name + ".csv")
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
        if "upland_km2" not in frame.columns and "hyriv" in frame.columns:
            key = pd.to_numeric(frame.hyriv, errors="coerce")
            frame.insert(frame.columns.get_loc("hyriv") + 1, "upland_km2", key.map(upland))
            frame.to_csv(path, index=False)

    target = os.path.join(cache, "p2_mouth_series_v2.npz")
    if not os.path.exists(target) or attrs:
        with np.load(os.path.join(DATA, "series", "p2_mouth_series_v2.npz"), allow_pickle=False) as z:
            arrays = {k: z[k] for k in z.files}
        arrays["upland_km2"] = np.array([upland.get(int(h), np.nan) for h in arrays["hyriv"]], dtype=np.float64)
        np.savez(target, **arrays)
    print("workspace ready: tables/, cache/, revised/; HydroRIVERS attributes joined for %d of %d mouths"
          % (len(attrs), len(mouths)))


if __name__ == "__main__":
    main()
