"""113_p2_soil_tests_review_v1.py  this study (compound flood drivers at the river mouths of Türkiye), soil covariate step 2b: review
diagnostics of the pre-registered soil tests (RQ6, H6a). POST HOC: every row of this script was added after the results of script 110
were read (review of 26 September 2026). None of them changes a pre-registered decision; they qualify how the results may be worded.

Version
  v1 (26 September 2026). Answers the review of the soil covariate implementation (design note review/soil_covariate_design_2026-09-25.md;
  tables of scripts 109 and 110). The pre-registered table tables/p2_soil_analysis_v1.csv stays unchanged and is the record of the
  decision rule; this script writes a separate review table beside it. The name p2_soil_analysis_v2 stays reserved for the P3 rows of
  the design (script 112).

What it adds (row_type of the output)
  gate           the frozen covariate table (SHA-256), the v1 analysis table (SHA-256) and a recomputation of every primary rho_p,
                 p_rot and bootstrap band of v1 with the machinery of script 110 (imported read only), to 1e-9
  rotation_bh    Benjamini-Hochberg across the four Family 1 rotation p values (the spatially valid test after multiplicity)
  interval       per primary row: 90 % sampling interval of rho_p (Fisher z, n - 3 - k degrees of freedom; between-block uncertainty),
                 the pre-registered 90 % percentile band over the water-year bootstrap (estimation noise of the block responses with
                 the blocks fixed), the position of the observed rho_p among the replicates, the replicate median, and the basic
                 (reflected) and median-centred bands with the verdict each would give
  bias           per response: mean replicate block response minus the observed block response, and its partial Spearman
                 correlation with f_D given sea and rank area (why the E-type bands are not centred)
  power          minimum detectable effect before and after attenuation by the reliability ratio; 'uninformative' when the
                 attenuated MDE is 1 or more
  decomposition  per primary row and sea: share of the residual covariance sum(e_y e_s), within-sea correlation of the residuals of the
                 pooled model, and the within-sea least-squares slope through the origin (drawn in Figure S4 v2)
  within_sea     per sea, a separate model: partial Spearman of f_D and the response given rank area inside that sea, with
                 Freedman-Lane p (B = 9,999), rotation p (2 x n arrangements) and the Fisher-z interval
  subset         pooled model on subsets or with an extra control: Aegean and Mediterranean only; without the Black Sea blocks east
                 of 38 E; coastline position within each sea added as a control (one slope per sea)
  control_link   partial Spearman of theta_Q with l_c given sea and rank area (do the positive control and l_c carry one signal?)
  reading        the v1 sensitivity rows re-read: the pre-registered 'changes the reading' flag kept, and a substantive flag that
                 ignores sign flips of correlations that are negligible (|rho_p| below 0.10 in both runs)
  registration   the DSMW map moved by 1 and 2 pixels east, west, north and south (line accuracy of the 1:5,000,000 map about 2.5 km,
                 about one pixel): per shift the mouths whose f_D changes by more than 0.05 and the block tests
  speckle        the speckle threshold of D23 at 10, 50 and 100 pixels instead of 25 (declared as a post-results check)
  legend_check   miscellaneous units of the poster rendering: pixels of rock debris (106), salt flats (99) and value 64 in the set A
                 catchments, and the patch structure of the rock debris pixels in the Türkiye box (line-like patches are rendering
                 strokes)
  scale          per set A mouth: MERRA-2 cells feeding its reaches in the companion reconstruction routing (CATCH_SKM weights) and the share of the
                 dominant cell; scale_pair rows list mouths that share their dominant cell but differ in f_D by 0.25 or more
Outputs (never overwritten)
  tables/p2_soil_analysis_review_v1.csv with _meta.json (revised wording per outcome and the review status of every result)
  tables/p2_catchment_soil_v1_meta_r2.json   the covariate meta of script 109 with a review section (label, legend limitation of the
                                             miscellaneous units, commission gate as applied, registration); the covariate table
                                             itself and its SHA-256 are unchanged
  logs/113_p2_soil_tests_review_v1.log
Usage (from <P2_ROOT>, OMP, OpenBLAS and MKL threads 1)
  python -B code/113_p2_soil_tests_review_v1.py [--scratch]
  Exit codes: 0 done; 1 a gate failed; 2 refused (input hash differs or output exists).
Needs Python 3.14, numpy, pandas, scipy, rasterio; scripts 109 and 110 (imported read only for their classes and functions).
Created 26 September 2026.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys

sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json            # noqa: E402
import time            # noqa: E402
import hashlib         # noqa: E402
import argparse        # noqa: E402
import importlib.util  # noqa: E402

CODE_DIR = _P2 + "/code"
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

import numpy as np                     # noqa: E402
import pandas as pd                    # noqa: E402
from scipy import stats                # noqa: E402
from scipy import ndimage              # noqa: E402
import p2_config as C                  # noqa: E402


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


T110_PATH = CODE_DIR + "/110_p2_soil_tests.py"
S109_PATH = CODE_DIR + "/109_p2_catchment_soil_v1.py"
T110 = load_module("p2_soil_tests_110", T110_PATH)
S109 = load_module("p2_catchment_soil_109", S109_PATH)

SCRIPT = "code/113_p2_soil_tests_review_v1.py"
VERSION = "v1 (26 September 2026)"
DESIGN_NOTE = "review/soil_covariate_design_2026-09-25.md"

# ------------------------------------------------------------------------------------------------ configuration (all settings live here)
COV_TABLE = C.TABLES + "/p2_catchment_soil_v1.csv"
FROZEN_SHA256 = "a21b683dda36ece1fea8184318979628c6605062da742e0e2126212123ca90d1"
COV_META = C.TABLES + "/p2_catchment_soil_v1_meta.json"
ANALYSIS = C.TABLES + "/p2_soil_analysis_v1.csv"
ANALYSIS_SHA256 = "b031e5fce98ffa636a6fed135bb8ff3b2a11e3ae0c47fbf51abd4febb63e686b"
MASTER = C.TABLES + "/p2_outlets_master_v4.csv"
MOUTH = C.TABLES + "/p2_dependence_mouth_v1.csv"
LAG = C.TABLES + "/p2_dependence_lag_v1.csv"
MASKS = C.CACHE + "/p2_catchment_masks_v1.npz"
DSMW = C.P2 + "/data/soil/dsmw/DSMW_soil_equirect_16384x8192.tif"
LEGEND = C.P2 + "/data/soil/dsmw/dsmw_legend.json"
REACHES = C.P2 + "/data/soil/paper1/reach_table.npz"
OUT = C.TABLES + "/p2_soil_analysis_review_v1.csv"
OUT_COVMETA = C.TABLES + "/p2_catchment_soil_v1_meta_r2.json"
LOGFILE = C.LOGS + "/113_p2_soil_tests_review_v1.log"

PRIMARY_CFG = "S00"
SEAS3 = T110.SEAS3
SEED_ENTROPY = 20260926                 # new entropy for the post hoc rows (the pre-registered rows of v1 keep 20260925)
B_PERM = 9999
ALPHA = 0.10
BAND_LEVEL = 0.90
Z90 = float(stats.norm.ppf(0.95))
NEGLIGIBLE_RHO = 0.10                   # a sign flip counts as substantive only when |rho_p| >= 0.10 in both runs
EAST_BS_LON = 38.0                      # Black Sea blocks east of this longitude (block mean of the mouths)
SHIFTS = [(1, 0), (-1, 0), (0, 1), (0, -1), (2, 0), (-2, 0), (0, 2), (0, -2)]     # map moved (east, north) by whole DSMW pixels
SPECKLE_ALT = (10, 50, 100)
SPECKLE_FROZEN = 25
DFD_COUNT = 0.05                        # a mouth counts as changed when |delta f_D| > 0.05
PAIR_DFD = 0.25                         # scale pairs: same dominant MERRA-2 cell, |delta f_D| >= 0.25
SMALL_KM2 = 1000.0
ROCK_VALUE, SALT_VALUE, DUNE_ANDO_VALUE = 106, 99, 64
TR_BOX = S109.PLANNING_BOX              # (W, S, E, N) box of the design note checks
LABEL_OLD = "high-runoff soil share"
LABEL_NEW = "shallow or swelling-clay soil share (group D analogue)"
RESP_ORDER = ("logE", "logE_storm", "tau_adj_lc", "lc", "theta_Q")
RESP_CODE = {"logE": 1, "logE_storm": 2, "tau_adj_lc": 3, "lc": 4, "theta_Q": 5}
ANALYSIS_CODE = {"within_Black Sea": 11, "within_Aegean": 12, "within_Mediterranean": 13, "subset_AE_ME": 21, "subset_no_east_BS": 22,
                 "subset_coast_control": 23, "registration": 30, "speckle": 40}
RESP_TEXT = {"logE": "log E", "logE_storm": "log E_storm", "tau_adj_lc": "adjusted Kendall tau at l_c", "lc": "the centroid lag l_c",
             "theta_Q": "theta_Q"}


# ------------------------------------------------------------------------------------------------ helpers
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


json_safe = T110.json_safe


def fisher(rho, n, k, z=Z90):
    d = n - 3 - k
    if d <= 0 or not np.isfinite(rho) or abs(rho) >= 1:
        return np.nan, np.nan
    zz = np.arctanh(rho)
    return float(np.tanh(zz - z / np.sqrt(d))), float(np.tanh(zz + z / np.sqrt(d)))


def seed_rng(analysis, resp, extra=0):
    return np.random.default_rng(np.random.SeedSequence(SEED_ENTROPY, spawn_key=(ANALYSIS_CODE.get(analysis, 99), RESP_CODE.get(resp, 0), extra)))


def design_extra_raw(des, cols):
    """Copy of a 110 Design with raw (not ranked) columns appended to Z."""
    import copy
    d2 = copy.copy(des)
    d2.Z = np.column_stack([des.Z] + [np.asarray(c, float) for c in cols])
    d2.k = d2.Z.shape[1] - 1
    d2.Q, _ = np.linalg.qr(d2.Z)
    return d2


def test_row(des, y, s, analysis, resp, rot_idx=None, B=B_PERM, extra_seed=0):
    ps = T110.partial_spearman(des, y, s)
    if ps is None:
        return None, None
    p_fl, _ = T110.fl_test(des, ps, seed_rng(analysis, resp, extra_seed), B)
    p_rot, n_rot = T110.rot_test(des, ps, rot_idx)
    lo, hi = fisher(ps["rho"], des.n, des.k)
    return dict(rho_p=ps["rho"], delta_R2=ps["dr2"], p_FL=p_fl, B=B, p_rot=p_rot, n_rot=n_rot, fisher_lo=lo, fisher_hi=hi, n_blocks=des.n,
                k_controls=des.k, r_crit_a05=T110.r_crit(des.n, des.k, 0.05), mde_a05=T110.mde(des.n, des.k, 0.05)), ps


def fmt(v, nd=2):
    if v is None or not np.isfinite(v):
        return "n/a"
    s = "%.*f" % (nd, v)
    if float(s) == 0:
        s = s.lstrip("-")
    return s.replace("-", "\u2212")


def fmt_p(v):
    if v is None or not np.isfinite(v):
        return "n/a"
    return "< 0.001" if v < 0.0005 else fmt(v, 3)


# ------------------------------------------------------------------------------------------------ soil recomputation
def mask_cells(z, m):
    off = z["offsets"]
    r = z["row"][off[m]:off[m + 1]].astype(np.int64)
    c = z["col"][off[m]:off[m + 1]].astype(np.int64)
    a = z["area_km2"][off[m]:off[m + 1]]
    lat = 90.0 - (r + 0.5) / 240.0
    lon = -180.0 + (c + 0.5) / 240.0
    return lat, lon, a


def soil_shares(S, z, hyrivs, e_px=0, n_px=0, cleaned=True):
    """f_D, f_dry and f_shallow per mouth from the (cleaned or raw) DSMW window of a 109 Soil object; the map moved e_px pixels east
    and n_px pixels north (the value at a cell centre comes from the pixel e_px to the west and n_px to the south)."""
    arr = S.clean if cleaned else S.a
    pos = {int(h): m for m, h in enumerate(z["hyriv"])}
    out = {}
    for h in hyrivs:
        lat, lon, a = mask_cells(z, pos[int(h)])
        pr, pc, ok = S.pix(lat, lon)
        assert ok.all(), "mouth %s leaves the DSMW window" % h
        rr, cc = pr + n_px, pc - e_px
        assert (rr >= 0).all() and (rr < arr.shape[0]).all() and (cc >= 0).all() and (cc < arr.shape[1]).all(), "shifted cells leave the window"
        v = arr[rr, cc]
        ci = np.where(v == 0, -1, S.val_ci[v]).astype(np.int64)
        ca = np.bincount(ci[ci >= 0], weights=a[ci >= 0], minlength=len(S109.CLASSES))
        cv = S109.covariates(ca)
        out[int(h)] = dict(f_D=cv["f_D"], f_dry=cv["f_dry"], f_shallow=cv["f_shallow"])
    return pd.DataFrame.from_dict(out, orient="index")


def block_cov(d0, fvals, blocks):
    """Block means (unweighted over the set A mouths) of a per-mouth covariate given as a Series indexed by hyriv."""
    v = fvals.loc[d0.hyriv.astype(int)].to_numpy(float)
    bl = d0.block.to_numpy()
    return np.array([float(np.mean(v[bl == b])) for b in blocks])


class Refused(Exception):
    pass


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study soil covariate step 2b: post hoc review diagnostics of the soil tests")
    ap.add_argument("--scratch", action="store_true", help="write the outputs to <scratch>/soil_review_impl/ (test run)")
    args = ap.parse_args(argv)
    sha_cov = sha256_file(COV_TABLE)
    sha_an = sha256_file(ANALYSIS)
    if sha_cov != FROZEN_SHA256 or sha_an != ANALYSIS_SHA256:
        print("REFUSED: covariate table %s or analysis table %s differs from the frozen hashes" % (sha_cov[:16], sha_an[:16]), file=sys.stderr)
        return 2
    if args.scratch:
        sdir = C.SCRATCH + "/soil_review_impl"
        os.makedirs(sdir, exist_ok=True)
        out = C.fresh(sdir + "/p2_soil_analysis_review_v1.csv")
        out_cm = C.fresh(sdir + "/p2_catchment_soil_v1_meta_r2.json")
        logfile = sdir + "/113_p2_soil_tests_review_v1_scratch.log"
    else:
        out, out_cm, logfile = OUT, OUT_COVMETA, LOGFILE
        for p in (out, out.replace(".csv", "_meta.json"), out_cm):
            if os.path.exists(p):
                print("REFUSED: output exists (never overwritten): %s" % p, file=sys.stderr)
                return 2
    log = C.logger(logfile)
    t0 = time.time()
    log("=== %s %s%s; covariate table %s and analysis table v1 %s verified (POST HOC review rows)" % (
        SCRIPT, VERSION, " (scratch)" if args.scratch else "", sha_cov[:16], sha_an[:16]))

    soil = pd.read_csv(COV_TABLE)
    master = pd.read_csv(MASTER)
    M = pd.read_csv(MOUTH, low_memory=False, dtype={"dropped_reason": str, "null_primary_kind": str, "null_storm_kind": str})
    an = pd.read_csv(ANALYSIS, low_memory=False)
    ameta = json.load(open(ANALYSIS.replace(".csv", "_meta.json"), encoding="utf-8"))
    cmeta = json.load(open(COV_META, encoding="utf-8"))
    rows, checks = [], []

    def chk(name, ok, detail=""):
        checks.append(dict(check=name, ok=bool(ok), detail=str(detail)))
        log("check %-4s %s%s" % ("ok" if ok else "FAIL", name, (": " + str(detail)[:300]) if detail != "" else ""))
        rows.append(dict(row_type="gate", analysis="gate", check=name, ok=int(bool(ok)), detail=str(detail)[:500]))
        return ok

    # ---------------------------------------------------------------------------------------------- primary design (script 110 machinery)
    d0 = T110.mouth_frame(M, PRIMARY_CFG, soil, master)
    B0 = T110.block_frame(d0)
    A0 = B0[B0.sea.isin(SEAS3)].reset_index(drop=True)
    blocks0 = A0.block.to_numpy()
    des0 = T110.Design(A0.sea, A0.log_area_block, A0.coast_position, SEAS3)
    rot0 = des0.rotation_index()
    ok_n = chk("S00: 59 set A mouths, 43 blocks, 39 analysed", len(d0) == 59 and len(B0) == 43 and des0.n == 39, "%d mouths, %d blocks" % (len(d0), len(B0)))
    D, dep, ix, bfiles = T110.load_boot(log, len(d0))
    n1, n3 = d0.N1_mean.to_numpy(), d0.N3_mean.to_numpy()
    Yboot = {r: T110.boot_blocks(d0, D, ix, blocks0, r, n1, n3) for r in RESPONSES_ALL()}
    prim = an[(an.analysis == "primary") & an.row_type.isin(["test", "control"]) & (an.covariate == "f_D")].set_index("response")
    ps0 = {}
    worst = dict(rho=0.0, rot=0.0, band=0.0)
    for resp in RESP_ORDER:
        ps = T110.partial_spearman(des0, A0["y_" + resp].to_numpy(), A0["f_D"].to_numpy())
        ps0[resp] = ps
        p_rot, _ = T110.rot_test(des0, ps, rot0)
        lo, hi, nb, nd, rb = T110.band_rho(des0, Yboot[resp], ps["rs"])
        worst["rho"] = max(worst["rho"], abs(ps["rho"] - prim.loc[resp, "rho_p"]))
        worst["rot"] = max(worst["rot"], abs(p_rot - prim.loc[resp, "p_rot"]))
        worst["band"] = max(worst["band"], abs(lo - prim.loc[resp, "band_lo"]), abs(hi - prim.loc[resp, "band_hi"]))
        ps["band"] = (lo, hi, nb, nd, rb)
    ok_rep = chk("v1 primary rho_p, p_rot and bootstrap bands recomputed with the script 110 machinery (v1 csv holds 10 significant digits)",
                 worst["rho"] < 1e-9 and worst["rot"] < 1e-9 and worst["band"] < 1e-9,
                 "max differences rho %.2g, p_rot %.2g, band %.2g" % (worst["rho"], worst["rot"], worst["band"]))
    blk_v1 = an[(an.row_type == "block") & (an.analysed == 1)].set_index("block").loc[blocks0]
    dres = max(float(np.max(np.abs(blk_v1["res_" + r].to_numpy() - ps0[r]["e_y"]))) for r in RESP_ORDER)
    dres = max(dres, float(np.max(np.abs(blk_v1["res_f_D"].to_numpy() - ps0["lc"]["e_s"]))))
    ok_res = chk("block residuals of v1 reproduced (10 significant digits, residuals up to about 25)", dres < 1e-7, "max %.2g" % dres)
    if not (ok_n and ok_rep and ok_res):
        log("STOPPED: a gate failed")
        return 1
    fam1 = [r for r in ("logE", "logE_storm", "tau_adj_lc", "lc")]
    sea_arr = A0.sea.to_numpy()

    # ---------------------------------------------------------------------------------------------- rotation p after BH (Family 1)
    prot = np.array([float(prim.loc[r, "p_rot"]) for r in fam1])
    q_rot = T110.bh_q(prot)
    qrot_of = dict(zip(fam1, q_rot))
    for r, p, q in zip(fam1, prot, q_rot):
        rows.append(dict(row_type="rotation_bh", analysis="primary", config_id=PRIMARY_CFG, family=1, covariate="f_D", response=r, p_rot=p, q_rot=q,
                         q_BH=float(prim.loc[r, "q_BH"]), detected_rot_bh=int(q <= ALPHA),
                         note="BH over the four Family 1 rotation p values; the rotation test keeps the along-coast autocorrelation"))
        log("rotation BH %-11s p_rot %.4f -> q_rot %.4f (q_BH of the permutation %.4f)" % (r, p, q, prim.loc[r, "q_BH"]))

    # ---------------------------------------------------------------------------------------------- intervals, bias, power
    lam = {}
    for resp in RESP_ORDER:
        ps = ps0[resp]
        rho = ps["rho"]
        lo, hi, nb, nd, rb = ps["band"]
        med = float(np.median(rb))
        pos = float(np.mean(rb <= rho))
        flo, fhi = fisher(rho, des0.n, des0.k)
        basic = (2 * rho - hi, 2 * rho - lo)
        cent = (rho + lo - med, rho + hi - med)
        pr = prim.loc[resp]
        lam[resp] = float(pr["lambda_rel"])
        det_basic = np.nan
        if resp != "theta_Q":
            det_basic = int(pr["q_BH"] <= ALPHA and (basic[0] > 0 or basic[1] < 0) and pr["p_rot"] <= ALPHA)
        rows.append(dict(row_type="interval", analysis="primary", config_id=PRIMARY_CFG, family=(0 if resp == "theta_Q" else 1), covariate="f_D",
                         response=resp, rho_p=rho, n_blocks=des0.n, k_controls=des0.k, fisher_lo=flo, fisher_hi=fhi, fisher_excludes_0=int(flo > 0 or fhi < 0),
                         band_lo=lo, band_hi=hi, n_boot=nb, replicate_median=med, observed_percentile=pos, basic_lo=basic[0], basic_hi=basic[1],
                         centred_lo=cent[0], centred_hi=cent[1], basic_excludes_0=int(basic[0] > 0 or basic[1] < 0),
                         band_contains_estimate=int(lo <= rho <= hi), detected_v1=int(pr.get("detected", 0) == 1) if resp != "theta_Q" else int(pr["detected"]),
                         detected_with_basic_band=det_basic,
                         note="Fisher z: between-block sampling interval, n - 3 - k = %d; band: pre-registered water-year percentile band (estimation "
                              "noise, blocks fixed); basic = 2 rho - (upper, lower); centred = rho + (band - replicate median)" % (des0.n - 3 - des0.k)))
        log("interval %-11s rho %+.3f Fisher %+.3f to %+.3f; band %+.3f to %+.3f (median %+.3f, observed at percentile %.3f); basic %+.3f to %+.3f" % (
            resp, rho, flo, fhi, lo, hi, med, pos, basic[0], basic[1]))
        # bias of the replicate block responses
        Yb = Yboot[resp]
        okr = np.isfinite(Yb).all(1)
        bias = Yb[okr].mean(0) - A0["y_" + resp].to_numpy()
        pb = T110.partial_spearman(des0, bias, A0["f_D"].to_numpy())
        rows.append(dict(row_type="bias", analysis="primary", config_id=PRIMARY_CFG, covariate="f_D", response=resp, n_blocks=des0.n, n_boot=int(okr.sum()),
                         bias_mean=float(bias.mean()), bias_min=float(bias.min()), bias_max=float(bias.max()), rho_p=(pb["rho"] if pb else np.nan),
                         note="bias = mean over replicates of the block response minus the observed block response; rho_p = partial Spearman of the "
                              "bias with f_D given sea and rank area"))
        log("bias %-11s mean %+.4f, range %+.4f to %+.4f, partial Spearman with f_D %+.3f" % (resp, bias.mean(), bias.min(), bias.max(), pb["rho"] if pb else np.nan))
    for resp in RESP_ORDER:
        m0 = T110.mde(des0.n, des0.k, 0.05)
        ma = m0 / np.sqrt(lam[resp]) if lam[resp] > 0 else np.inf
        rows.append(dict(row_type="power", analysis="primary", config_id=PRIMARY_CFG, covariate="f_D", response=resp, n_blocks=des0.n, lambda_rel=lam[resp],
                         mde_a05=m0, mde_att_a05=ma, informative=int(ma < 1.0),
                         note="attenuated MDE = MDE / sqrt(lambda); a test whose attenuated MDE is 1 or more cannot detect any correlation and is "
                              "reported as uninformative"))
        log("power %-11s lambda %.3f MDE %.3f attenuated %.3f -> %s" % (resp, lam[resp], m0, ma, "informative" if ma < 1 else "UNINFORMATIVE"))

    # ---------------------------------------------------------------------------------------------- decomposition by sea
    decomp = {}
    for resp in RESP_ORDER:
        ps = ps0[resp]
        ey, es = ps["e_y"], ps["e_s"]
        tot = float(ey @ es)
        slope_all = float(tot / (es @ es))
        rc = T110.r_crit(des0.n, des0.k, 0.05)
        reportable = int(abs(ps["rho"]) >= rc)
        decomp[resp] = {}
        rows.append(dict(row_type="decomposition", analysis="primary", config_id=PRIMARY_CFG, covariate="f_D", response=resp, sea="all", n_blocks=des0.n,
                         cov_share=1.0, r_within=ps["rho"], slope=slope_all, x_min=float(es.min()), x_max=float(es.max()), cov_share_reportable=reportable))
        for s in SEAS3:
            mk = sea_arr == s
            sh = float((ey[mk] @ es[mk]) / tot)
            rw = float(np.corrcoef(ey[mk], es[mk])[0, 1])
            sl = float((ey[mk] @ es[mk]) / (es[mk] @ es[mk]))
            decomp[resp][s] = dict(share=sh, r=rw, slope=sl, n=int(mk.sum()))
            rows.append(dict(row_type="decomposition", analysis="primary", config_id=PRIMARY_CFG, covariate="f_D", response=resp, sea=s, n_blocks=int(mk.sum()),
                             cov_share=sh, r_within=rw, slope=sl, x_min=float(es[mk].min()), x_max=float(es[mk].max()), cov_share_reportable=reportable,
                             note="residuals e_y and e_s of the pooled model (sea indicators and rank area); cov_share = sum over the sea of e_y e_s / "
                                  "total; only reported in text when |rho_p| >= the critical value (the share of a near-zero total is unstable)"))
        log("decomposition %-11s %s" % (resp, "; ".join("%s share %.3f r %+.3f" % (s, decomp[resp][s]["share"], decomp[resp][s]["r"]) for s in SEAS3)))

    # ---------------------------------------------------------------------------------------------- within-sea models
    within = {}
    for s in SEAS3:
        As = A0[A0.sea == s].reset_index(drop=True)
        ds = T110.Design(As.sea, As.log_area_block, As.coast_position, (s,))
        ridx = ds.rotation_index()
        within[s] = {}
        for resp in RESP_ORDER:
            r, ps = test_row(ds, As["y_" + resp].to_numpy(), As["f_D"].to_numpy(), "within_" + s, resp, ridx)
            if r is None:
                continue
            within[s][resp] = r
            rows.append(dict(row_type="within_sea", analysis="within_" + s, config_id=PRIMARY_CFG, covariate="f_D", response=resp, sea=s,
                             n_zero_fD=int((As.f_D == 0).sum()), seed_entropy=SEED_ENTROPY, **r,
                             note="separate model inside one sea: partial Spearman given rank area (ranks over the blocks of the sea), "
                                  "Freedman-Lane permutation, rotation of the residuals along the coast of the sea (2 x n arrangements)"))
            log("within %-13s %-11s n %2d rho_p %+.3f Fisher %+.3f to %+.3f p_FL %.4f p_rot %.4f" % (s, resp, r["n_blocks"], r["rho_p"], r["fisher_lo"],
                                                                                                   r["fisher_hi"], r["p_FL"], r["p_rot"]))
    # longitude and slope inside the Black Sea (mouths and blocks)
    dbs = d0[d0.sea == "Black Sea"]
    sp_lon_m = stats.spearmanr(dbs.f_D, dbs.lon)
    sp_slope_m = stats.spearmanr(dbs.f_D, dbs.slope_mean_deg)
    Abs = A0[A0.sea == "Black Sea"]
    sp_lon_lc = stats.spearmanr(Abs.lon_block, Abs.y_lc)
    sp_lon_fd = stats.spearmanr(Abs.lon_block, Abs.f_D)
    east = Abs.lon_block > EAST_BS_LON
    bs_facts = dict(n_mouths=int(len(dbs)), spearman_fD_lon_mouths=float(sp_lon_m.statistic), p_fD_lon_mouths=float(sp_lon_m.pvalue),
                    spearman_fD_slope_mouths=float(sp_slope_m.statistic), p_fD_slope_mouths=float(sp_slope_m.pvalue),
                    n_blocks=int(len(Abs)), n_blocks_fD_zero=int((Abs.f_D == 0).sum()), spearman_lon_lc_blocks=float(sp_lon_lc.statistic),
                    p_lon_lc_blocks=float(sp_lon_lc.pvalue), spearman_lon_fD_blocks=float(sp_lon_fd.statistic),
                    east_blocks=[int(b) for b in Abs.block[east]], east_block_lon=[round(float(x), 3) for x in Abs.lon_block[east]],
                    east_block_fD=[round(float(x), 4) for x in Abs.f_D[east]], east_block_lc=[round(float(x), 3) for x in Abs.y_lc[east]],
                    east_mouths=int(Abs.n_mouths[east].sum()), west_blocks_fD_positive=int(((~east) & (Abs.f_D > 0)).sum()),
                    fD_range_west_zero_lc=[round(float(Abs.y_lc[(~east) & (Abs.f_D == 0)].min()), 3), round(float(Abs.y_lc[(~east) & (Abs.f_D == 0)].max()), 3)],
                    f_shallow_equals_f_D=bool(np.allclose(dbs.f_D, dbs.f_shallow, atol=1e-12)))
    rows.append(dict(row_type="black_sea_facts", analysis="black_sea", config_id=PRIMARY_CFG, covariate="f_D", detail=json.dumps(json_safe(bs_facts))))
    log("Black Sea facts: %s" % json.dumps(json_safe(bs_facts)))

    # ---------------------------------------------------------------------------------------------- subsets and the coastline control
    subsets = {}
    A_ae = A0[A0.sea.isin(["Aegean", "Mediterranean"])].reset_index(drop=True)
    A_ne = A0[~((A0.sea == "Black Sea") & (A0.lon_block > EAST_BS_LON))].reset_index(drop=True)
    specs = [("subset_AE_ME", "Aegean and Mediterranean blocks only (Black Sea left out)", A_ae, ("Aegean", "Mediterranean"), None),
             ("subset_no_east_BS", "without the Black Sea blocks east of %.0f° E (%d blocks, %d mouths)" % (EAST_BS_LON, int(east.sum()), bs_facts["east_mouths"]),
              A_ne, SEAS3, None),
             ("subset_coast_control", "coastline position within each sea added to the controls (one slope per sea, k = 6)", A0, SEAS3, "coast")]
    for tag, text, A_, strata, extra in specs:
        des = T110.Design(A_.sea, A_.log_area_block, A_.coast_position, strata)
        if extra == "coast":
            cols = []
            for s in SEAS3:
                mk = (A_.sea == s).to_numpy()
                w = np.zeros(len(A_))
                w[mk] = stats.rankdata(A_.coast_position.to_numpy()[mk])
                cols.append(w)
            des = design_extra_raw(des, cols)
        ridx = des.rotation_index()
        subsets[tag] = {}
        for resp in RESP_ORDER:
            r, ps = test_row(des, A_["y_" + resp].to_numpy(), A_["f_D"].to_numpy(), tag, resp, ridx)
            subsets[tag][resp] = r
            rows.append(dict(row_type="subset", analysis=tag, sensitivity=text, config_id=PRIMARY_CFG, covariate="f_D", response=resp,
                             strata="+".join(des.strata), seed_entropy=SEED_ENTROPY, **r))
            log("%-21s %-11s n %2d k %d rho_p %+.3f Fisher %+.3f to %+.3f p_FL %.4f p_rot %.4f" % (tag, resp, r["n_blocks"], r["k_controls"], r["rho_p"],
                                                                                                  r["fisher_lo"], r["fisher_hi"], r["p_FL"], r["p_rot"]))

    # ---------------------------------------------------------------------------------------------- theta_Q and l_c
    pl = T110.partial_spearman(des0, A0.y_lc.to_numpy(), A0.y_theta_Q.to_numpy())
    link_sea = {s: float(np.corrcoef(pl["e_y"][sea_arr == s], pl["e_s"][sea_arr == s])[0, 1]) for s in SEAS3}
    rows.append(dict(row_type="control_link", analysis="primary", config_id=PRIMARY_CFG, covariate="theta_Q (as covariate)", response="lc", rho_p=pl["rho"],
                     n_blocks=des0.n, detail=json.dumps({"r_within_" + k: round(v, 4) for k, v in link_sea.items()}),
                     note="partial Spearman of the block l_c with the block theta_Q given sea and rank area; descriptive"))
    log("control link: partial Spearman theta_Q with l_c %+.3f; within seas %s" % (pl["rho"], {k: round(v, 3) for k, v in link_sea.items()}))

    # ---------------------------------------------------------------------------------------------- re-reading the v1 sensitivities
    sens = an[an.row_type == "sensitivity"]
    pr_det = {r: int(prim.loc[r, "detected_q_rot"]) for r in fam1}
    n_subst = {}
    for s_ in sens.itertuples():
        p_rho = float(prim.loc[s_.response, "rho_p"])
        sign_change = int(np.sign(s_.rho_p) != np.sign(p_rho))
        negl = int(abs(s_.rho_p) < NEGLIGIBLE_RHO and abs(p_rho) < NEGLIGIBLE_RHO)
        verdict_change = int(int(s_.detected_q_rot) != pr_det[s_.response])
        subst = int(verdict_change == 1 or (sign_change == 1 and negl == 0 and min(abs(s_.rho_p), abs(p_rho)) >= NEGLIGIBLE_RHO))
        n_subst[s_.analysis + " " + s_.response] = subst
        rows.append(dict(row_type="reading", analysis=s_.analysis, config_id=s_.config_id, covariate=s_.covariate, response=s_.response, rho_p=s_.rho_p,
                         rho_primary=p_rho, q_BH=s_.q_BH, p_rot=s_.p_rot, changes_reading_v1=int(s_.changes_reading), sign_change=sign_change,
                         negligible_both=negl, verdict_change=verdict_change, substantive_change=subst,
                         note="substantive = the q and rotation verdict differs from the primary, or the sign flips while |rho_p| >= %.2f in both runs "
                              "(post hoc refinement; the pre-registered flag of v1 is kept)" % NEGLIGIBLE_RHO))
    subst_list = [k for k, v in n_subst.items() if v]
    flag_only = [k for k in n_subst if not n_subst[k] and int(sens[(sens.analysis + " " + sens.response) == k].changes_reading.iloc[0]) == 1]
    log("reading: substantive changes %s; pre-registered flag only (negligible sign flips) %s" % (subst_list, flag_only))

    # ---------------------------------------------------------------------------------------------- DSMW recomputation, registration, speckle
    z = np.load(MASKS)
    hy_all = [int(h) for h in soil.hyriv]
    hyA = [int(h) for h in soil.hyriv[soil.set_a == 1]]
    S109.SPECKLE_MIN_PX = SPECKLE_FROZEN
    S25 = S109.Soil(DSMW, LEGEND, log)
    f0 = soil_shares(S25, z, hy_all)
    fu = soil_shares(S25, z, hy_all, cleaned=False)
    so = soil.set_index("hyriv")
    dmax = max(float(np.nanmax(np.abs(f0[c].to_numpy() - so.loc[f0.index, c].to_numpy()))) for c in ("f_D", "f_dry", "f_shallow"))
    dmax_u = float(np.nanmax(np.abs(fu.f_D.to_numpy() - so.loc[fu.index, "f_D_uncleaned"].to_numpy())))
    if not chk("DSMW recomputation from the masks cache reproduces the frozen f_D, f_dry, f_shallow and f_D_uncleaned of all 77 mouths",
               dmax < 1e-9 and dmax_u < 1e-9, "max %.2g (cleaned), %.2g (uncleaned)" % (dmax, dmax_u)):
        log("STOPPED: a gate failed")
        return 1

    def block_tests(fser, analysis, label, extra_seed, extra_fields):
        sblk = block_cov(d0, fser, blocks0)
        out_rows = []
        res = {}
        for resp in RESP_ORDER:
            r, ps = test_row(des0, A0["y_" + resp].to_numpy(), sblk, analysis, resp, rot0, extra_seed=extra_seed)
            res[resp] = r
        q = T110.bh_q(np.array([res[x]["p_FL"] for x in fam1]))
        for resp in RESP_ORDER:
            r = res[resp]
            rr = dict(row_type=analysis, analysis="%s %s" % (analysis, label), config_id=PRIMARY_CFG, covariate="f_D", response=resp,
                      seed_entropy=SEED_ENTROPY, **r)
            if resp in fam1:
                qq = float(q[fam1.index(resp)])
                det = int(qq <= ALPHA and r["p_rot"] <= ALPHA)
                rr.update(q_BH=qq, detected_q_rot=det, verdict_change=int(det != pr_det[resp]))
            rr.update(extra_fields)
            out_rows.append(rr)
        return out_rows, res

    reg_res = {}
    for k_, (e_, n_) in enumerate(SHIFTS):
        fs = soil_shares(S25, z, hyA, e_px=e_, n_px=n_)
        dfd = (fs.f_D - so.loc[fs.index, "f_D"]).abs()
        lab = "map moved %d px %s" % (abs(e_) if e_ else abs(n_), ("east" if e_ > 0 else "west") if e_ else ("north" if n_ > 0 else "south"))
        rr, res = block_tests(fs.f_D, "registration", lab, 100 + k_, dict(shift_east_px=e_, shift_north_px=n_,
                                                                           n_mouths_changed=int((dfd > DFD_COUNT).sum()), max_abs_dfD=float(dfd.max()),
                                                                           median_abs_dfD=float(dfd.median())))
        rows.extend(rr)
        reg_res[lab] = dict(res=res, n_changed=int((dfd > DFD_COUNT).sum()), max_abs=float(dfd.max()))
        log("registration %-22s mouths |dfD| > %.2f: %2d, max %.3f; rho_p lc %+.3f (p_rot %.4f), theta_Q %+.3f" % (
            lab, DFD_COUNT, (dfd > DFD_COUNT).sum(), dfd.max(), res["lc"]["rho_p"], res["lc"]["p_rot"], res["theta_Q"]["rho_p"]))
    spk_res = {}
    for k_, t in enumerate(SPECKLE_ALT):
        S109.SPECKLE_MIN_PX = t
        St = S109.Soil(DSMW, LEGEND, log)
        fs = soil_shares(St, z, hyA)
        dfd = (fs.f_D - so.loc[fs.index, "f_D"]).abs()
        rr, res = block_tests(fs.f_D, "speckle", "threshold %d px" % t, 200 + k_, dict(speckle_min_px=t, reassigned_share_box=St.box_stats["reassigned_share_of_land"],
                                                                                    n_mouths_changed=int((dfd > DFD_COUNT).sum()), max_abs_dfD=float(dfd.max())))
        rows.extend(rr)
        spk_res[t] = dict(res=res, reassigned=St.box_stats["reassigned_share_of_land"], n_changed=int((dfd > DFD_COUNT).sum()), max_abs=float(dfd.max()))
        log("speckle threshold %3d px: reassigns %.2f %% of box land; mouths |dfD| > %.2f: %d, max %.3f; rho_p lc %+.3f (p_rot %.4f), theta_Q %+.3f" % (
            t, 100 * St.box_stats["reassigned_share_of_land"], DFD_COUNT, (dfd > DFD_COUNT).sum(), dfd.max(), res["lc"]["rho_p"], res["lc"]["p_rot"],
            res["theta_Q"]["rho_p"]))
        del St
    S109.SPECKLE_MIN_PX = SPECKLE_FROZEN

    # ---------------------------------------------------------------------------------------------- legend check (miscellaneous units)
    pos = {int(h): m for m, h in enumerate(z["hyriv"])}
    cnt = {ROCK_VALUE: [0, 0], SALT_VALUE: [0, 0], DUNE_ANDO_VALUE: [0, 0]}
    for h in hyA:
        lat, lon, a = mask_cells(z, pos[h])
        pr, pc, ok = S25.pix(lat, lon)
        for v in cnt:
            cnt[v][0] += int((S25.a[pr, pc] == v).sum())
            cnt[v][1] += int((S25.clean[pr, pc] == v).sum())
    a = S25.a
    tr = S25.tr
    latc = tr.f + (np.arange(a.shape[0]) + 0.5) * tr.e
    lonc = tr.c + (np.arange(a.shape[1]) + 0.5) * tr.a
    LAT, LON = np.meshgrid(latc, lonc, indexing="ij")
    bw, bs, be, bn = TR_BOX
    box = (LON >= bw) & (LON <= be) & (LAT >= bs) & (LAT <= bn)
    mk = a == ROCK_VALUE
    lab_, nlab = ndimage.label(mk, structure=np.ones((3, 3), bool))
    sizes = np.bincount(lab_.ravel())
    interior = ndimage.binary_erosion(mk, structure=np.ones((3, 3), bool), border_value=0)
    big = np.zeros(mk.shape, bool)
    ids_box = np.unique(lab_[mk & box])
    big_ids = [i for i in ids_box if i > 0 and sizes[i] >= SPECKLE_FROZEN]
    if big_ids:
        big = np.isin(lab_, big_ids)
    lc_rows = dict(rock_px_box=int((mk & box).sum()), rock_patches_box=int(len(ids_box[ids_box > 0])), rock_patches_ge25_box=len(big_ids),
                   rock_px_in_patches_ge25=int(big.sum()), rock_interior_share_patches_ge25=(float((interior & big).sum() / big.sum()) if big.sum() else np.nan),
                   rock_px_after_cleaning_box=int(((S25.clean == ROCK_VALUE) & box).sum()),
                   setA_cells_raw={str(v): cnt[v][0] for v in cnt}, setA_cells_cleaned={str(v): cnt[v][1] for v in cnt},
                   legend_colours={"RK (106)": "#4e4e4e", "ST (99)": "#ffd37f", "DS and To (64)": "#686868"})
    rows.append(dict(row_type="legend_check", analysis="dsmw", detail=json.dumps(json_safe(lc_rows))))
    log("legend check: %s" % json.dumps(json_safe(lc_rows)))

    # ---------------------------------------------------------------------------------------------- MERRA-2 cells per catchment (companion reconstruction routing)
    R = np.load(REACHES)
    rh = R["hyriv"]
    idx_down = R["idx_down"]
    catch = R["catch"]
    m2 = R["m2_i"]
    children = [[] for _ in range(len(rh))]
    for i, j in enumerate(idx_down):
        if 0 <= j < len(rh) and j != i:
            children[int(j)].append(i)
    rpos = {int(h): i for i, h in enumerate(rh)}
    sc = {}
    for h in hyA:
        i0 = rpos.get(h)
        if i0 is None:
            continue
        stack, up = [i0], []
        while stack:
            i = stack.pop()
            up.append(i)
            stack.extend(children[i])
        up = np.array(up)
        w = pd.Series(catch[up]).groupby(m2[up]).sum()
        sc[h] = dict(n_cells=int((w > 0).sum()), dom_cell=int(w.idxmax()), dom_share=float(w.max() / w.sum()), catch_km2=float(w.sum()))
    small = [h for h in hyA if h in sc and float(so.loc[h, "upland_km2"]) < SMALL_KM2]
    for h in hyA:
        if h not in sc:
            continue
        rows.append(dict(row_type="scale", analysis="merra2_cells", hyriv=h, river_basin_name=so.loc[h, "river_basin_name"], sea=so.loc[h, "sea_r2"],
                         upland_km2=float(so.loc[h, "upland_km2"]), f_D_mouth=float(so.loc[h, "f_D"]), n_m2_cells=sc[h]["n_cells"],
                         dominant_m2_cell=sc[h]["dom_cell"], dominant_share=sc[h]["dom_share"], small=int(h in small)))
    pairs = []
    for i, h1 in enumerate(hyA):
        for h2 in hyA[i + 1:]:
            if h1 in sc and h2 in sc and sc[h1]["dom_cell"] == sc[h2]["dom_cell"]:
                dd = abs(float(so.loc[h1, "f_D"]) - float(so.loc[h2, "f_D"]))
                if dd >= PAIR_DFD:
                    pairs.append((h1, h2, sc[h1]["dom_cell"], float(so.loc[h1, "f_D"]), float(so.loc[h2, "f_D"])))
                    rows.append(dict(row_type="scale_pair", analysis="merra2_cells", hyriv=h1, hyriv_2=h2, dominant_m2_cell=sc[h1]["dom_cell"],
                                     f_D_mouth=float(so.loc[h1, "f_D"]), f_D_mouth_2=float(so.loc[h2, "f_D"]), abs_dfD=dd))
    scale_facts = dict(n_small=len(small), median_cells_small=float(np.median([sc[h]["n_cells"] for h in small])),
                       median_dom_share_small=float(np.median([sc[h]["dom_share"] for h in small])), n_pairs=len(pairs),
                       routing_note="companion reconstruction routing takes the runoff of each reach from its MERRA-2 cell (m2_i of the reach table); weights CATCH_SKM")
    log("scale: %d set A mouths under %.0f km2, median %.1f MERRA-2 cells, median dominant-cell share %.2f; %d pairs share the dominant cell with "
        "|delta f_D| >= %.2f" % (len(small), SMALL_KM2, scale_facts["median_cells_small"], scale_facts["median_dom_share_small"], len(pairs), PAIR_DFD))

    # ---------------------------------------------------------------------------------------------- revised wording and review status
    ctrl = prim.loc["theta_Q"]
    lc = prim.loc["lc"]
    ne = subsets["subset_no_east_BS"]
    aeme = subsets["subset_AE_ME"]
    coast = subsets["subset_coast_control"]
    n_lost = int(sum(1 for s_ in sens.itertuples() if s_.response == "lc" and int(s_.detected_q_rot) == 0))
    n_sens_lc = int((sens.response == "lc").sum())
    reg_lc = [v["res"]["lc"]["rho_p"] for v in reg_res.values()]
    reg_th = [v["res"]["theta_Q"]["rho_p"] for v in reg_res.values()]
    spk_lc = [v["res"]["lc"]["rho_p"] for v in spk_res.values()]
    iv = {r["response"]: r for r in rows if r["row_type"] == "interval"}
    wording = {
        "Family 1 f_D logE": ("Uninformative: the block means of log E have a reliability of %s, so the minimum detectable effect after attenuation "
                              "is %s (above any possible correlation); partial Spearman rho = %s. Not 'no effect' and not 'not detectable'." % (
                                  fmt(lam["logE"]), fmt(T110.mde(39, 3, 0.05) / np.sqrt(lam["logE"])), fmt(prim.loc["logE", "rho_p"]))),
        "Family 1 f_D logE_storm": ("No association of the shallow or swelling-clay soil share with log E_storm was detectable with 39 blocks (partial "
                                    "Spearman rho = %s, 90 %% sampling interval %s to %s; minimum detectable effect about %s at 80 %% power, %s after "
                                    "attenuation by the noise of the block responses)." % (
                                        fmt(prim.loc["logE_storm", "rho_p"]), fmt(iv["logE_storm"]["fisher_lo"]), fmt(iv["logE_storm"]["fisher_hi"]),
                                        fmt(T110.mde(39, 3, 0.05)), fmt(T110.mde(39, 3, 0.05) / np.sqrt(lam["logE_storm"])))),
        "Family 1 f_D tau_adj_lc": ("No association of the shallow or swelling-clay soil share with the adjusted Kendall tau at l_c was detectable with 39 "
                                    "blocks (partial Spearman rho = %s, 90 %% sampling interval %s to %s; minimum detectable effect about %s at 80 %% "
                                    "power, %s after attenuation)." % (fmt(prim.loc["tau_adj_lc", "rho_p"]), fmt(iv["tau_adj_lc"]["fisher_lo"]),
                                                                        fmt(iv["tau_adj_lc"]["fisher_hi"]), fmt(T110.mde(39, 3, 0.05)),
                                                                        fmt(T110.mde(39, 3, 0.05) / np.sqrt(lam["tau_adj_lc"])))),
        "Family 1 f_D lc": (
            "Pooled over the three seas, blocks with a larger shallow or swelling-clay soil share had shorter centroid lags (partial Spearman rho = %s, "
            "90 %% sampling interval %s to %s, q = %s), which is material under the pre-registered rule. The association is not robust and is "
            "exploratory in character: %d %% of it comes from the Black Sea (within-sea partial rho = %s), where the soil share separates the eastern "
            "catchments from the western ones at a share of 0; no association was detectable within the Aegean (%s) or the Mediterranean (%s); "
            "without the %d Black Sea blocks east of %.0f° E the pooled rho is %s; it does not survive the coastline rotation after multiplicity "
            "(q = %s) or %d of %d sensitivities. The soil share here marks the eastern Pontic catchment type, not a soil mechanism." % (
                fmt(lc["rho_p"]), fmt(iv["lc"]["fisher_lo"]), fmt(iv["lc"]["fisher_hi"]), fmt(lc["q_BH"], 3), round(100 * decomp["lc"]["Black Sea"]["share"]),
                fmt(within["Black Sea"]["lc"]["rho_p"]), fmt(within["Aegean"]["lc"]["rho_p"]), fmt(within["Mediterranean"]["lc"]["rho_p"]),
                int(east.sum()), EAST_BS_LON, fmt(ne["lc"]["rho_p"]), fmt(qrot_of["lc"], 2), n_lost, n_sens_lc)),
        "positive control theta_Q": (
            "The shallow or swelling-clay soil share was associated with more clustered modelled discharge extremes (lower theta_Q; partial Spearman "
            "rho = %s, 90 %% sampling interval %s to %s, rotation p = %s), the opposite of the positive sign expected for quick-responding catchments "
            "(design note 12.5). The association comes from the Black Sea (within-sea residual r = %s) and the Aegean (%s) and is absent in the "
            "Mediterranean (%s). theta_Q and l_c carry the same eastern Black Sea signal (partial rho %s), so the control is not independent support "
            "for the l_c result." % (fmt(ctrl["rho_p"]), fmt(iv["theta_Q"]["fisher_lo"]), fmt(iv["theta_Q"]["fisher_hi"]), fmt_p(ctrl["p_rot"]),
                                       fmt(decomp["theta_Q"]["Black Sea"]["r"]), fmt(decomp["theta_Q"]["Aegean"]["r"]),
                                       fmt(decomp["theta_Q"]["Mediterranean"]["r"]), fmt(pl["rho"]))),
        "Family 2 f_dry": "Not tested: f_dry fails the testability gate (%d of 39 blocks at a share of 0.05 or more); Family 2 is empty." % int(
            an[(an.row_type == "collinearity") & (an.covariate == "f_dry")].n_ge_share.iloc[0]),
    }
    status = {
        "lc": dict(pre_registered_outcome=str(lc["outcome"]), review_status="material under the pre-registered rule; not robust; exploratory in character; "
                   "not recommended for the abstract (D25 would allow it; author decision)",
                   black_sea_cov_share=decomp["lc"]["Black Sea"]["share"], aegean_cov_share=decomp["lc"]["Aegean"]["share"],
                   mediterranean_cov_share=decomp["lc"]["Mediterranean"]["share"], r_within=dict((s, decomp["lc"][s]["r"]) for s in SEAS3),
                   within_sea_rho=dict((s, within[s]["lc"]["rho_p"]) for s in SEAS3), rho_without_east_BS=ne["lc"]["rho_p"],
                   p_rot_without_east_BS=ne["lc"]["p_rot"], rho_AE_ME=aeme["lc"]["rho_p"], rho_coast_control=coast["lc"]["rho_p"],
                   p_rot_coast_control=coast["lc"]["p_rot"], q_rot=qrot_of["lc"], sensitivities_losing_detection="%d of %d" % (n_lost, n_sens_lc),
                   registration_rho_range=[min(reg_lc), max(reg_lc)], speckle_rho_range=[min(spk_lc), max(spk_lc)],
                   fisher_interval=[iv["lc"]["fisher_lo"], iv["lc"]["fisher_hi"]]),
        "theta_Q": dict(pre_registered_outcome=str(ctrl["outcome"]), review_status="detected under the two-sided rule with the sign opposite to the "
                        "pre-registered expectation; it does not confirm that f_D marks quick-responding catchments; whether a control of the wrong sign "
                        "makes Family 1 informative is an author decision", r_within=dict((s, decomp["theta_Q"][s]["r"]) for s in SEAS3),
                        cov_share=dict((s, decomp["theta_Q"][s]["share"]) for s in SEAS3), link_with_lc=pl["rho"],
                        registration_rho_range=[min(reg_th), max(reg_th)], karst_reading="withdrawn: the association is absent in the Mediterranean "
                        "(Taurus) blocks, and the modelled discharge (MERRA-2 runoff, companion reconstruction routing at a constant channel velocity) has no karst"),
        "logE": dict(pre_registered_outcome=str(prim.loc["logE", "outcome"]), review_status="uninformative (attenuated MDE %.3f >= 1)" % (T110.mde(39, 3, 0.05) / np.sqrt(lam["logE"]))),
        "logE_storm": dict(pre_registered_outcome=str(prim.loc["logE_storm", "outcome"]), review_status="not detectable; attenuated MDE %.3f" % (
            T110.mde(39, 3, 0.05) / np.sqrt(lam["logE_storm"]))),
        "tau_adj_lc": dict(pre_registered_outcome=str(prim.loc["tau_adj_lc", "outcome"]), review_status="not detectable; attenuated MDE %.3f" % (
            T110.mde(39, 3, 0.05) / np.sqrt(lam["tau_adj_lc"]))),
    }
    for k, v in wording.items():
        assert "\u2013" not in v and "\u2014" not in v and "Turkey" not in v
        log("wording %s: %s" % (k, v))

    # ---------------------------------------------------------------------------------------------- write the review table
    T = pd.DataFrame(rows)
    lead = ["row_type", "analysis", "sensitivity", "config_id", "family", "covariate", "response", "sea", "strata", "n_blocks", "k_controls", "rho_p",
            "delta_R2", "fisher_lo", "fisher_hi", "p_FL", "q_BH", "p_rot", "n_rot", "q_rot", "B"]
    cols = [c for c in lead if c in T.columns] + [c for c in T.columns if c not in lead]
    T = T[cols]
    text = T.to_csv(index=False, float_format="%.10g", lineterminator="\n")
    assert "\u2013" not in text and "\u2014" not in text
    data = text.encode("utf-8")
    with open(out, "xb") as f:
        f.write(data)
    sha_out = hashlib.sha256(data).hexdigest()
    meta = dict(
        created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, version=VERSION, design_note=DESIGN_NOTE, table=out, sha256=sha_out, n_rows=int(len(T)),
        row_types={k: int(v) for k, v in T.row_type.value_counts().items()},
        status=("POST HOC review diagnostics (26 September 2026), written after the pre-registered results of script 110 were read. They change no "
                "pre-registered decision of tables/p2_soil_analysis_v1.csv; they qualify the wording. The tests of v1 ran before spec r12 "
                "(--before-r12) on the PROPOSED D22 to D26; any amendment of D23 (the 25-pixel speckle threshold, Vertisols and rock debris in the D "
                "class) is now a post-results choice and must be declared as such."),
        inputs=dict(covariates=dict(path=COV_TABLE, sha256=sha_cov), analysis_v1=dict(path=ANALYSIS, sha256=sha_an),
                    master=dict(path=MASTER, sha256=sha256_file(MASTER)), mouth=dict(path=MOUTH, sha256=sha256_file(MOUTH)),
                    masks=dict(path=MASKS, sha256=sha256_file(MASKS)), dsmw=dict(path=DSMW, sha256=sha256_file(DSMW)),
                    legend=dict(path=LEGEND, sha256=sha256_file(LEGEND)), reaches=dict(path=REACHES, sha256=sha256_file(REACHES)),
                    bootstrap_chunks=[dict(path=b["path"], sha256=b["sha256"]) for b in bfiles]),
        modules={"script 110 (imported read only)": dict(path=T110_PATH, sha256=sha256_file(T110_PATH)),
                 "script 109 (imported read only)": dict(path=S109_PATH, sha256=sha256_file(S109_PATH)),
                 "script": dict(path=os.path.abspath(__file__).replace("\\", "/"), sha256=sha256_file(os.path.abspath(__file__)))},
        label=dict(old=LABEL_OLD, new=LABEL_NEW, reason="the largest f_D values (Mediterranean median 71 %) are mostly Lithosols over Taurus limestone, "
                   "where the group D criterion of an impermeable layer within 50 cm is doubtful (design note limitation 4); Vertisol shares in small "
                   "steep Taurus catchments reflect 1:5,000,000 generalisation; the neutral label describes the soils, not their runoff"),
        seeds="numpy SeedSequence(%d, spawn_key=(analysis code, response code, extra)); codes %s %s; registration extra 100 + shift index, speckle "
              "extra 200 + threshold index" % (SEED_ENTROPY, ANALYSIS_CODE, RESP_CODE),
        settings=dict(B_perm=B_PERM, alpha=ALPHA, band_level=BAND_LEVEL, negligible_rho=NEGLIGIBLE_RHO, east_black_sea_lon=EAST_BS_LON, shifts_east_north_px=SHIFTS,
                      speckle_alt=SPECKLE_ALT, dfD_count=DFD_COUNT, pair_dfD=PAIR_DFD, small_km2=SMALL_KM2),
        rotation_bh={r: dict(p_rot=float(p), q_rot=float(q)) for r, p, q in zip(fam1, prot, q_rot)},
        calibration_note=("From v1: the within-sea permutation has size 0.089 at 0.05 under along-coast AR(1) 0.3 and 0.142 at 0.6 (liberal); the "
                          "rotation test has size 0.059 and 0.066 at 0.05, and 0.110 and 0.130 at the 0.10 level of the decision rule. Pooled within-sea "
                          "lag-1 autocorrelation of the rank residuals along the coast is reported by the review as 0.54 for l_c and 0.38 for f_D."),
        band_note=("The pre-registered 90 %% band is a percentile band over the water-year bootstrap with the blocks fixed: it measures the estimation "
                   "noise of the block responses, not the between-block sampling uncertainty of rho_p. The Fisher-z interval (n - 3 - k = %d) is "
                   "that sampling interval. For log E and log E_storm the replicate block responses are biased and the bias correlates with f_D, so "
                   "the percentile bands are shifted to the right of the estimate (observed rho_p at percentile %.3f and %.3f of the replicates). "
                   "%s" % (des0.n - 3 - des0.k, iv["logE"]["observed_percentile"], iv["logE_storm"]["observed_percentile"],
                           ("The basic band gives the same Family 1 detection verdicts as the percentile band." if all(
                               int(iv[r]["detected_with_basic_band"]) == int(iv[r]["detected_v1"]) for r in fam1) else
                            "The basic band changes a Family 1 detection verdict: %s." % [r for r in fam1 if int(iv[r]["detected_with_basic_band"]) != int(iv[r]["detected_v1"])]))),
        black_sea=bs_facts, decomposition={r: decomp[r] for r in RESP_ORDER},
        within_sea={s: {r: dict(rho_p=v["rho_p"], p_FL=v["p_FL"], p_rot=v["p_rot"], n=v["n_blocks"]) for r, v in within[s].items()} for s in SEAS3},
        subsets={t: {r: dict(rho_p=v["rho_p"], p_FL=v["p_FL"], p_rot=v["p_rot"], n=v["n_blocks"], k=v["k_controls"]) for r, v in subsets[t].items()} for t in subsets},
        control_link=dict(rho_p=pl["rho"], r_within=link_sea),
        reading=dict(rule="substantive = verdict change, or a sign flip with |rho_p| >= %.2f in both runs" % NEGLIGIBLE_RHO, substantive=subst_list,
                     pre_registered_flag_only=flag_only),
        registration={k: dict(n_mouths_changed=v["n_changed"], max_abs_dfD=v["max_abs"], rho_lc=v["res"]["lc"]["rho_p"], p_rot_lc=v["res"]["lc"]["p_rot"],
                              rho_theta_Q=v["res"]["theta_Q"]["rho_p"]) for k, v in reg_res.items()},
        speckle={str(k): dict(reassigned_share_box=v["reassigned"], n_mouths_changed=v["n_changed"], max_abs_dfD=v["max_abs"], rho_lc=v["res"]["lc"]["rho_p"],
                              p_rot_lc=v["res"]["lc"]["p_rot"], rho_theta_Q=v["res"]["theta_Q"]["rho_p"]) for k, v in spk_res.items()},
        legend_check=lc_rows, scale=scale_facts,
        scale_pairs=[dict(hyriv=a_, hyriv_2=b_, m2_cell=c_, f_D=f1_, f_D_2=f2_) for a_, b_, c_, f1_, f2_ in pairs],
        wording=wording, wording_rule="revised after review: templates of design note 12.6 kept where they apply; the l_c sentence carries the "
                                      "decomposition and the fragility; log E is 'uninformative'; the karst reading of the positive control is withdrawn; "
                                      "the author writes the text; never 'no effect'; the H2 sea contrast is never attributed to soil",
        review_status=status, checks=checks, runtime_s=None, python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__)
    meta["runtime_s"] = round(time.time() - t0, 1)
    mtext = json.dumps(json_safe(meta), indent=1, ensure_ascii=False)
    assert "\u2013" not in mtext and "\u2014" not in mtext
    with open(out.replace(".csv", "_meta.json"), "x", encoding="utf-8") as f:
        f.write(mtext)
    log("written %s (%d rows, SHA-256 %s) and meta" % (out, len(T), sha_out))

    # ---------------------------------------------------------------------------------------------- covariate meta r2 (review section)
    asi = so.loc[20692476]
    sb = soil[soil.set_b == 1]
    cm2 = dict(cmeta)
    cm2["review_r2"] = dict(
        created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, note="review section added on 26 September 2026; the covariate table "
        "tables/p2_catchment_soil_v1.csv and its SHA-256 %s are unchanged; this file supersedes tables/p2_catchment_soil_v1_meta.json only by "
        "adding this section (the original meta is kept)" % sha_cov,
        label=dict(old=LABEL_OLD, new=LABEL_NEW, applies_to="f_D in Figure S4 v2, Table 3 v3 and the text; the class name D and the lookup stay"),
        miscellaneous_units=dict(
            limitation=("On the NRLL 2007 poster the miscellaneous units are pattern fills: rock debris is drawn with #ffd37f and #4e4e4e, salt flats "
                        "contain #ffd37f and #4e4e4e, dunes #686868 with #4e4e4e (vector paths of the poster PDF, review check of 26 September 2026, "
                        "scratch soilrev/legend_pdf.py and poster_fills.py). A colour-matched raster therefore cannot identify them: the lookup "
                        "entries 'RK (106) -> D_shallow' and 'ST (99) -> non_soil' are not recoverable from single pixels, and a true rock-debris "
                        "polygon would render mostly as value 99 (salt flats), which is excluded from A_soil. Value 64 is shared by Ochric Andosols "
                        "(To) and dunes (DS). The 129 soil-unit colours of dsmw_legend.json match the poster legend swatches exactly."),
            effect_on_set_A=("no set A catchment holds a pixel of value 106, 99 or 64 after cleaning (raw %s, cleaned %s cells of the 15 arc-second "
                             "grid); g_rock_debris, g_salt_flats, g_andosols and nonsoil_share are 0 for all 59 set A mouths" % (
                                 lc_rows["setA_cells_raw"], lc_rows["setA_cells_cleaned"])),
            rock_debris_pixels=("value 106 in the box %s: %d pixels in %d patches, %d patches of at least 25 pixels (%d pixels) whose interior share "
                                "(all 8 neighbours also 106) is %s, i.e. line-like: they are anti-aliased coastline and boundary strokes (for example "
                                "along the Marmara coast near Istanbul), not rock-debris polygons" % (
                                    TR_BOX, lc_rows["rock_px_box"], lc_rows["rock_patches_box"], lc_rows["rock_patches_ge25_box"],
                                    lc_rows["rock_px_in_patches_ge25"], fmt(lc_rows["rock_interior_share_patches_ge25"], 3)))),
        commission_gate=dict(
            as_designed="raw commission (share of in-mask CATCH_SKM from reaches not upstream of the mouth) at most 0.03 (design note 12.3, scout B)",
            as_applied="commission counts only in-mask reaches whose downstream path ends at another outlet of the companion reconstruction box; reaches whose path "
                       "leaves the truncated box are reported as reach_unresolved_share and kept in reach_commission_raw",
            consequence=("under the designed definition Asi (20692476) with raw commission %.4f (equal to its unresolved share %.4f; resolved "
                         "commission %.4f) would have stopped script 109; the redefinition was made after Asi failed the designed gate and must be "
                         "recorded explicitly in r12; Asi enters only set B (sensitivity R2). Set B raw maximum %.4f, resolved maximum %.4f; set A "
                         "unaffected (raw = resolved, maximum %.4f)" % (asi.reach_commission_raw, asi.reach_unresolved_share, asi.reach_commission,
                                                                        sb.reach_commission_raw.max(), sb.reach_commission.max(),
                                                                        soil[soil.set_a == 1].reach_commission_raw.max()))),
        registration=("DSMW line accuracy about 2.5 km (about one pixel); shifting the map by 1 or 2 pixels changes f_D by more than %.2f at %d to %d of "
                      "the 59 set A mouths (largest change %.3f), while the block rho_p of l_c stays between %s and %s and that of theta_Q between %s "
                      "and %s (tables/p2_soil_analysis_review_v1.csv, row_type registration)" % (
                          DFD_COUNT, min(v["n_changed"] for v in reg_res.values()), max(v["n_changed"] for v in reg_res.values()),
                          max(v["max_abs"] for v in reg_res.values()), fmt(min(reg_lc), 3), fmt(max(reg_lc), 3), fmt(min(reg_th), 3), fmt(max(reg_th), 3))),
        speckle_threshold=("post-results check of the D23 threshold: 10, 50 and 100 pixels give block rho_p of l_c between %s and %s" % (
            fmt(min(spk_lc), 3), fmt(max(spk_lc), 3))),
        scale=("%d set A mouths under 1,000 km2 take their runoff from a median of %.1f MERRA-2 cells, with a median %.0f %% of the catchment area in "
               "one cell; %d pairs of mouths share their dominant cell while differing in f_D by 0.25 or more. The modelled discharge cannot "
               "express these soil differences, which supports the catchment-type wording." % (
                   scale_facts["n_small"], scale_facts["median_cells_small"], 100 * scale_facts["median_dom_share_small"], len(pairs))))
    ctext = json.dumps(json_safe(cm2), indent=1, ensure_ascii=False)
    assert "\u2013" not in ctext and "\u2014" not in ctext
    with open(out_cm, "x", encoding="utf-8") as f:
        f.write(ctext)
    log("written %s (covariate meta with the review section)" % out_cm)
    log("=== done in %.1f s" % (time.time() - t0))
    return 0


def RESPONSES_ALL():
    return RESP_ORDER


if __name__ == "__main__":
    sys.exit(main())
