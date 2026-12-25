"""10_run_routing.py - drive route.py for one runoff member and a set of basins.

python "<P1_ROOT>/code/10_run_routing.py" --member merra2 --basins 20681925 --tag test_seyhan
    --store-min-upland 100 --v 1.0 --kloc 0.5 [--kgw 45] [--scale-file path.npz] [--store-ids id1,id2]
    [--start 1980-01-01 --end 2026-07-31]

--scale-file: npz with the two-component bias correction (design spec section 2 revised): keys hyriv, s (multiplier)
and f (fast fraction 0..1; missing key = 1); local inflow = s [f R_fast(q, k_loc) + (1 - f) R_slow(q, k_gw)].
Reaches absent from the file get s = f = 1; without a file the run is the uncorrected single-reservoir response.
A scale file with f = 1 on every selected reach (scale_factors_v1 / v1b, no GloFAS shape calibration yet) makes the
correction purely multiplicative: the run is accepted but a WARNING is printed and logged, and the summary / index carry
scale_info.shape_corrected = false (review finding 2, 8 Sep 2026: dry days and low flows follow the raw member).
Per-reach slow residence time (9 Sep 2026, design spec 2.4): an optional key kgw (days per reach) in the scale file
overrides --kgw on the reaches where it is finite and positive; reaches without a value, files without the key and
runs without a file use the scalar --kgw.  A file whose kgw column equals --kgw everywhere is bitwise the scalar run.
Outputs cache/routed/Q_<member>_<tag>.npy (float32 memmap [n_store, n_days]) and Q_<member>_<tag>_index.npz
(with s, f, k_gw, the effective per-reach kgw, kgw_from_file, and in params_json the scale-file provenance
'scale_info' and the slow-store provenance 'k_gw_provenance'); log appended to logs/10_run_routing_<tag>.log for
member merra2 and logs/10_run_routing_<member>_<tag>.log for the other members (ERA5 runs added 8 Sep 2026).
"""
import os, sys, argparse, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import route as R

ap = argparse.ArgumentParser(description="linear-reservoir routing of a daily runoff member over HydroRIVERS")
ap.add_argument("--member", default="merra2", choices=["merra2", "era5"])
ap.add_argument("--basins", default="all", help="comma list of MAIN_RIV ids or 'all'")
ap.add_argument("--tag", default="run")
ap.add_argument("--store-min-upland", type=float, default=R.DEFAULT_PARAMS["store_min_upland"], help="km2")
ap.add_argument("--v", type=float, default=R.DEFAULT_PARAMS["v"], help="channel velocity m/s")
ap.add_argument("--v-mode", default="const", choices=["const", "slope"])
ap.add_argument("--slope-ref", type=float, default=None,
                help="reference slope for --v-mode slope (v = v*sqrt(slope/slope_ref)); default = median network slope")
ap.add_argument("--kloc", type=float, default=R.DEFAULT_PARAMS["k_loc"], help="local reservoir residence time, days")
ap.add_argument("--kgw", type=float, default=R.DEFAULT_PARAMS["k_gw"],
                help="slow (groundwater) reservoir residence time of the bias correction, days; used where f < 1")
ap.add_argument("--spinup", type=int, default=R.DEFAULT_PARAMS["spinup_days"], help="days flagged as spin-up")
ap.add_argument("--scale-file", default=None,
                help="npz with per-reach bias correction: keys hyriv, s (multiplier), f (fast fraction; missing = 1); "
                     "the old single-multiplier key 'scale' is accepted as s")
ap.add_argument("--store-ids", default=None, help="comma list of HYRIV_IDs stored in addition to the upland rule")
ap.add_argument("--start", default=None); ap.add_argument("--end", default=None)
ap.add_argument("--out-dir", default=R.OUT_DIR)
args = ap.parse_args()

basins = "all" if args.basins.strip().lower() == "all" else [int(b) for b in args.basins.split(",") if b.strip()]
store_ids = [int(s) for s in args.store_ids.split(",") if s.strip()] if args.store_ids else None
# every output version is kept: refuse to overwrite an existing tag (checked before anything is loaded or logged)
_out = str(args.out_dir).replace("\\", "/").rstrip("/") + "/Q_%s_%s" % (args.member, args.tag)
_exist = [p for p in (_out + ".npy", _out + "_index.npz") if os.path.exists(p)]
if _exist:
    print("REFUSED: tag %r of member %s already exists (%s); choose a new --tag" % (args.tag, args.member, ", ".join(_exist)), flush=True)
    sys.exit(2)
params = dict(v=args.v, v_mode=args.v_mode, slope_ref=args.slope_ref, k_loc=args.kloc, k_gw=args.kgw,
              store_min_upland=args.store_min_upland, spinup_days=args.spinup)
os.makedirs(R.BASE + "/logs", exist_ok=True)
# log name: logs/10_run_routing_<tag>.log for the MERRA-2 member (unchanged), logs/10_run_routing_<member>_<tag>.log for the
# others, so that an ERA5 run with the same tag does not append to the MERRA-2 log (the reports read the last SUMMARY line)
log = R.BASE + "/logs/10_run_routing_%s.log" % (args.tag if args.member == "merra2" else "%s_%s" % (args.member, args.tag))
with open(log, "a") as f:
    f.write("\n=== %s  %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), " ".join(sys.argv)))
t0 = time.time()
res = R.run_member(args.member, basins, args.tag, params=params, scale_file=args.scale_file, store_ids=store_ids,
                   out_dir=args.out_dir, start=args.start, end=args.end, log=log)
summary = dict(member=args.member, basins=args.basins, tag=args.tag, n_routed=int(res["n_routed"]),
               n_store=int(res["n_store"]), n_days=int(res["n_days"]), max_frontier=int(res["max_frontier"]),
               max_depth=int(res["depth"].max()), seconds_routing=round(res["seconds"], 2),
               seconds_total=round(time.time() - t0, 2), peak_rss_mb=res["peak_rss_mb"],
               out=res["out_path"], index=res["index_path"], params=params, scheme=R.SCHEME, v_info=res["v_info"],
               scale_file=args.scale_file or "", scale_info=res.get("scale_info"), k_gw_provenance=res.get("k_gw_provenance"),
               shape_corrected=bool((res.get("scale_info") or {}).get("shape_corrected", False)))
print("SUMMARY " + json.dumps(summary), flush=True)
with open(log, "a") as f:
    f.write("SUMMARY " + json.dumps(summary) + "\n")
if args.scale_file and not summary["shape_corrected"]:
    warn = ("WARNING tag %s: the scale file %s has f = 1 on every selected reach, so the slow reservoir (k_gw = %.0f d) is inactive "
            "and the correction is multiplicative only: the long-term mean is WaterGAP-anchored, but dry days and low flows follow "
            "the raw member and peaks scale with s. Report event percentiles with the low-flow floor (scale_rules.percentile_floored) "
            "until the fast fraction is calibrated against GloFAS." % (args.tag, os.path.basename(args.scale_file), args.kgw))
    print(warn, flush=True)
    with open(log, "a") as f:
        f.write(warn + "\n")
