"""112_p2_soil_tests_p3.py  this study (compound flood drivers at the river mouths of Türkiye), soil covariate step 3: the P3 extension of
the soil tests (RQ6, hypothesis H6b): the frozen catchment soil covariates against the between-block differences of the P3 amplification
factors ln A_null and ln A_season at the 1-year pair (Q, TWLd), combined sample.

Version
  v1 (26 September 2026). Implements review/soil_covariate_design_2026-09-25.md, section 12.7 (P3 extension, PROPOSED D26), with the
  controls, statistic, permutation, rotation, decision rule and wording of 12.5 and 12.6 and product 4 of 12.8: the analysis table v2
  holds the rows of tables/p2_soil_analysis_v1.csv unchanged plus the P3 rows (v1 is kept). P3 itself is not changed and no P3 driver is
  run: the script reads the finished real P3 table and the bootstrap checkpoints of driver 80.
  v1.1 (26 September 2026, review r2 of the v1 outputs; v1 is kept as code/_prev/112_p2_soil_tests_p3_pre_metar2_2026-09-26.py).
  Numbers, rows and the analysis table v2 are unchanged; only text changes: thousands separators in the counts of the log and in the
  meta (B = 9,999, 2,496 rotation arrangements, 1,000 replicates); the wording of an uninformative response no longer says 'no
  correlation can be detected' (it contradicted "not 'not detectable'"); the wording rule names both criteria of 'uninformative'
  (reliability ratio 0 or less, or attenuated MDE 1 or more); the review status strings write negatives with U+2212; the wording
  strings avoid the pipeline stage name 'P3' (in the paper P3 is the station pairing of spec 2.4, the daily maximum within 25 km);
  the meta records basin name, longitude and upland area of every dropped mouth and the geography of the dropped blocks. The new
  option --meta-r2 recomputes everything, requires the table text to equal tables/p2_soil_analysis_v2.csv byte for byte and every
  number of the v2 meta to be unchanged, writes nothing to the table and writes tables/p2_soil_analysis_v2_meta_r2.json (the v2
  meta is kept).

Frozen inputs
  tables/p2_catchment_soil_v1.csv (SHA-256 of script 109, as in scripts 110 and 113) and tables/p2_soil_analysis_v1.csv (SHA-256 of
  script 110); any other file is refused. The P3 table tables/p2_jrp_v1.csv and its bootstrap checkpoints are hashed into the meta.

Design (12.7)
  Responses: rows of tables/p2_jrp_v1.csv with config S00, pair Q_TWLd, level 1yr and sample combined: ln A_null (H3 headline) and
  ln A_season. Mouths with extrapolation_flag 1 or a missing or non-positive A are dropped BEFORE the block means (4.6); every block
  quantity (responses, covariates, ln upland, coastline position) is then the unweighted mean over the remaining set A mouths of the
  block (the P2 blocks of 3.7, column block of the S00 rows of the mouth table); blocks with no remaining mouth drop.
  Block rule: the test runs only if at least 20 blocks remain outside the Marmara with at least 4 in each sea; otherwise the rows are
  descriptive only, with the reason stated.
  Controls, statistic and tests as script 110 (imported read only): Z = [1, d_Aegean, d_Mediterranean, rank(ln upland)], partial
  Spearman rho_p on average ranks, Delta R2; Freedman-Lane permutation within sea, B = 9,999, two-sided, p = (1 + #) / (B + 1), numpy
  SeedSequence(20260925, spawn_key = (covariate code, response code, configuration code)); exact coastline rotation within each sea with
  a common reversal or none.
  Families (BH at q = 0.10): Family 3 confirmatory (H6b) f_D x (ln A_null, ln A_season); Family 4 exploratory f_dry x the same, empty when
  f_dry fails the testability gate (at least 8 analysed blocks with a share of 0.05 or more and a variance inflation factor at most 5)
  on the P3 block set.
  Band (12.7): driver 80 checkpoints the P3 water-year bootstrap (cache/p2_p3_S00_BOOT_chunk000 to chunk009, 1,000 replicates, the
  packed layout of runner.pack_p3 rebuilt here from the constants of p2lib.jrp); the band is the 90 % percentile band of rho_p over the
  replicates with soil and controls fixed, the block response of replicate b being the mean of ln A_b over the same remaining mouths
  (T_AND,null held at its observed median inside A_null, as in the driver's bands); a replicate with a missing block value is dropped
  for that response. Gate: the band routine of p2lib.jrp on the unpacked replicates reproduces A_null_lo, A_null_hi, A_season_lo and
  A_season_hi of the table at every mouth (which also fixes the mouth order of the checkpoints).
  Decision (12.6): detected = q_BH <= 0.10 AND band excludes 0 AND p_rot <= 0.10; material = detected AND Delta R2 >= 0.05.
  Positive control on the P3 block set: f_D against the block mean of theta_Q (P2 S00 mouth table; band from the P2 S00 water-year
  bootstrap of script 110), detected when p_FL <= 0.10 and the band excludes 0; when it is not detected the Family 3 tests are
  "uninformative about soil control of the modelled discharge".
  Sensitivities (one factor at a time, no band): R1 Marmara as a fourth stratum; R3 mouths of at least 1,000 km2 only; R4 f_shallow;
  R5 uncleaned classes; R7 rank of the block mean catchment slope added to Z.
  Review diagnostics of script 113 (defined after the P2 soil results were read and before any P3 soil statistic existed), applied to
  the P3 rows: 90 % Fisher-z sampling interval (n - 3 - k degrees of freedom); position of the observed rho_p among the replicates and
  the basic band; reliability ratio and the attenuated minimum detectable effect ('uninformative' when it is 1 or more); BH over the
  family's rotation p; decomposition of the residual covariance by sea; separate within-sea models; the substantive-change reading of
  the sensitivities (sign flips of correlations below 0.10 in both runs ignored).

Outputs (never overwritten)
  tables/p2_soil_analysis_v2.csv with _meta.json   the v1 rows unchanged (all v1 columns, cell for cell) plus the P3 rows, whose row_type
                                                   carries the prefix p3_ (p3_gate, p3_mouth, p3_block, p3_collinearity, p3_control,
                                                   p3_test, p3_interval, p3_power, p3_rotation_bh, p3_decomposition, p3_within_sea,
                                                   p3_sensitivity) and whose column stage reads 'P3 H6b'
  logs/112_p2_soil_tests_p3.log
  with --meta-r2 (v1.1): tables/p2_soil_analysis_v2_meta_r2.json (the v2 meta with the text corrections of v1.1 and a review_r2
  section) and logs/112_p2_soil_tests_p3_meta_r2.log; the table itself is only compared, never written
Usage (from <P2_ROOT>, OMP, OpenBLAS and MKL threads 1)
  python -B code/112_p2_soil_tests_p3.py --before-r12 [--scratch] [--meta-r2]
  Exit codes: 0 done; 1 a gate failed; 2 refused (input hash differs, r12 missing without --before-r12, output exists).
Needs Python 3.14, numpy, pandas, scipy; p2_config, p2lib.jrp and p2lib.inference (imported read only), script 110 (imported read only
for its machinery). Created 26 September 2026.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys

sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import io              # noqa: E402
import re              # noqa: E402
import json            # noqa: E402
import glob            # noqa: E402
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
import p2_config as C                  # noqa: E402
from p2lib import jrp as J             # noqa: E402


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


T110_PATH = CODE_DIR + "/110_p2_soil_tests.py"
T110 = load_module("p2_soil_tests_110", T110_PATH)

SCRIPT = "code/112_p2_soil_tests_p3.py"
VERSION = "v1.1 (26 September 2026, review r2: text of the meta and the log; numbers and table unchanged)"
DESIGN_NOTE = "review/soil_covariate_design_2026-09-25.md"
STAGE = "P3 H6b"

# ------------------------------------------------------------------------------------------------ configuration (all settings live here)
COV_TABLE = C.TABLES + "/p2_catchment_soil_v1.csv"
FROZEN_SHA256 = "a21b683dda36ece1fea8184318979628c6605062da742e0e2126212123ca90d1"      # script 109, 26 September 2026
ANALYSIS_V1 = C.TABLES + "/p2_soil_analysis_v1.csv"
ANALYSIS_V1_SHA256 = "b031e5fce98ffa636a6fed135bb8ff3b2a11e3ae0c47fbf51abd4febb63e686b"  # script 110, 26 September 2026
R12 = C.P2 + "/design_spec_paper2_2026-09-11_r12.md"
MASTER = C.TABLES + "/p2_outlets_master_v4.csv"
MOUTH = C.TABLES + "/p2_dependence_mouth_v1.csv"
JRP = C.TABLES + "/p2_jrp_v1.csv"
JRP_META = C.TABLES + "/p2_jrp_v1_meta.json"
P3_BOOT_GLOB = C.CACHE + "/p2_p3_S00_BOOT_chunk%03d_*_v1.npz"
P3_N_CHUNKS = 10
OUT = C.TABLES + "/p2_soil_analysis_v2.csv"
LOGFILE = C.LOGS + "/112_p2_soil_tests_p3.log"
OUT_SHA256 = "d3846de6ba4f7b4b85aa540b26e7a7f72a77a77fe8db9dcda354d7556feeb63f"      # v2 written by v1 of this script, 26 September 2026
OUT_META_R2 = C.TABLES + "/p2_soil_analysis_v2_meta_r2.json"
LOGFILE_R2 = C.LOGS + "/112_p2_soil_tests_p3_meta_r2.log"
SCRIPT_V1 = CODE_DIR + "/_prev/112_p2_soil_tests_p3_pre_metar2_2026-09-26.py"
# meta fields that hold results: in --meta-r2 mode they must equal the v2 meta exactly (JSON round trip)
META_NUMERIC_KEYS = ("n_rows", "n_rows_v1", "n_rows_p3", "row_types_p3", "frozen_covariates", "block_rule", "testability_gate", "positive_control",
                     "family3", "family4", "family4_descriptive", "decomposition", "within_sea", "sensitivities", "r3", "reading", "power")
EAST_BS_LON = 38.0                      # 'east of 38 degrees E' as in the l_c subset of script 113

CFG = "S00"
PAIR, LEVEL, SAMPLE = "Q_TWLd", "1yr", "combined"
SEAS3 = T110.SEAS3
SEAS4 = T110.SEAS4
B_PERM = 9999
SEED_ENTROPY = 20260925                 # the entropy of the pre-registered design (12.5); P3 streams differ by configuration code
ALPHA_FDR = 0.10
ALPHA_ROT = 0.10
ALPHA_CONTROL = 0.10
MATERIAL_DR2 = 0.05
BAND_LEVEL = 0.90
Z90 = float(stats.norm.ppf(0.95))
GATE_MIN_BLOCKS = 8
GATE_SHARE = 0.05
GATE_VIF_MAX = 5.0
MIN_BLOCKS_TOTAL = 20                   # 12.7: at least 20 blocks outside the Marmara
MIN_BLOCKS_SEA = 4                      # 12.7: at least 4 blocks in each sea
R3_MIN_KM2 = 1000.0
NEGLIGIBLE_RHO = 0.10                   # script 113 reading rule
BAND_GATE_REL = 1e-9

RESP3 = {
    "logA_null": dict(col="A_null", code=6, label="ln A_null (1-year pair Q and TWLd, combined sample)",
                      text="ln A_null (amplification of the 1-year joint return period of discharge and daily total water level over the "
                           "N1 null)"),
    "logA_season": dict(col="A_season", code=7, label="ln A_season (1-year pair Q and TWLd, combined sample)",
                        text="ln A_season (amplification over the seasonal reference)"),
}
RESP_ORDER = ("logA_null", "logA_season")
CTRL = "theta_Q"
CTRL_CODE = 5
COV_CODE = {"f_D": 1, "f_dry": 2, "f_shallow": 3, "f_D_uncleaned": 4}
CFG_CODE = {"p3_primary": 10, "p3_R1": 11, "p3_R3": 13, "p3_R4": 14, "p3_R5": 15, "p3_R7": 17,
            "p3_within_Black Sea": 21, "p3_within_Aegean": 22, "p3_within_Mediterranean": 23}
SENS = {
    "p3_R1": ("R1", "Marmara added as a fourth stratum (rotation includes the Marmara blocks, ordered west to east)"),
    "p3_R3": ("R3", "only mouths of at least 1,000 km2 (DSMW legibility limit) among the remaining mouths, before the block means"),
    "p3_R4": ("R4", "f_shallow (Lithosols, Rendzinas, Rankers, rock debris) in place of f_D"),
    "p3_R5": ("R5", "uncleaned DSMW classes (f_D_uncleaned)"),
    "p3_R7": ("R7", "terrain: rank of the block mean GEBCO catchment slope added to Z (k = 4)"),
}
COVS = ("f_D", "f_dry", "f_shallow", "f_D_uncleaned", "f_D_reach", "slope_mean_deg", "c_d_shallow", "c_d_impeded", "c_dry", "c_other_soil",
        "c_lake", "c_non_soil")
LABEL_FD = "shallow or swelling-clay soil share"


# ------------------------------------------------------------------------------------------------ helpers
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


json_safe = T110.json_safe


def rng_for(cov, resp_code, cfg):
    return np.random.default_rng(np.random.SeedSequence(SEED_ENTROPY, spawn_key=(COV_CODE[cov], int(resp_code), CFG_CODE[cfg])))


def fisher(rho, n, k, z=Z90):
    d = n - 3 - k
    if d <= 0 or not np.isfinite(rho) or abs(rho) >= 1:
        return np.nan, np.nan
    zz = np.arctanh(rho)
    return float(np.tanh(zz - z / np.sqrt(d))), float(np.tanh(zz + z / np.sqrt(d)))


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


def sep(n):
    """Integer with thousands separators (house rule)."""
    return "{:,}".format(int(n))


def sep_replicates(log):
    """log wrapper for the lines of script 110 (imported read only): '<n> replicates' with thousands separators."""
    return lambda msg: log(re.sub(r"(?<![\d,.])(\d{4,})(?= replicates)", lambda m: sep(m.group(1)), str(msg)))


def diff_paths(a, b, path=""):
    """Paths (dot-joined keys) at which two JSON-like values differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in list(a) + [k for k in b if k not in a]:
            p = "%s.%s" % (path, k) if path else str(k)
            if k not in a or k not in b:
                out.append(p)
            else:
                out += diff_paths(a[k], b[k], p)
        return out
    return [] if a == b else [path]


def p3_layout():
    """The packed replicate layout of code/p2lib/runner.py p3_layout (read, not imported): blocks (name, shape) and the width per pair."""
    nl = len(J.LEVELS)
    blocks = [(k, (3, nl)) for k in J.STATS_LEVEL] + [(k, (2,)) for k in J.STATS_SAMPLE] + [(k, ()) for k in J.STATS_MARGINAL] + \
             [("A_null_inner", (3, nl))]
    width = sum(int(np.prod(s)) if s else 1 for _, s in blocks)
    return blocks, width


def unpack_stat(D, pairs, pair, name):
    blocks, width = p3_layout()
    A = D.reshape(D.shape[:-1] + (len(pairs), width))
    po = pairs.index(pair)
    k = 0
    for nm, shp in blocks:
        w = int(np.prod(shp)) if shp else 1
        if nm == name:
            return A[..., po, k:k + w].reshape(D.shape[:-1] + tuple(shp))
        k += w
    raise KeyError(name)


def load_p3_boot(log, n_mouths, pairs):
    files, datas = [], []
    b_next = 0
    _, width = p3_layout()
    for k in range(P3_N_CHUNKS):
        fs = sorted(glob.glob(P3_BOOT_GLOB % k))
        assert len(fs) == 1, "P3 chunk %d: %s" % (k, fs)
        z = np.load(fs[0])
        assert int(z["b0"]) == b_next, "P3 chunks not contiguous at %s" % fs[0]
        b_next = int(z["b1"])
        d = z["data"]
        assert d.shape[1] == n_mouths and d.shape[2] == len(pairs) * width, "P3 chunk layout %s, expected (*, %d, %d)" % (
            d.shape, n_mouths, len(pairs) * width)
        datas.append(d)
        files.append(dict(path=fs[0].replace("\\", "/"), sha256=sha256_file(fs[0]), b0=int(z["b0"]), b1=int(z["b1"]),
                          config_int=int(z["config_int"]), kind_code=int(z["kind_code"]), spec_hash=str(z["spec_hash"]),
                          master_seed=int(z["master_seed"])))
    D = np.concatenate(datas)
    log("P3 bootstrap: %s replicates x %s mouths x %s columns (%d pairs x %s) from %d chunks" % (sep(D.shape[0]), sep(D.shape[1]), sep(D.shape[2]),
                                                                                              len(pairs), sep(width), len(files)))
    return D, files


def block_frame_p3(d, d_all):
    """Block means over the remaining mouths d (all block quantities); n_mouths_set_a counts the set A mouths of the block before the drop."""
    rows = []
    for bl, g in d.groupby("block", sort=True):
        seas = g.sea.astype(str).unique()
        assert len(seas) == 1, "block %s spans seas %s" % (bl, seas)
        r = dict(block=int(bl), sea=seas[0], n_mouths=int(len(g)), n_mouths_set_a=int((d_all.block == bl).sum()),
                 hyriv_list=" ".join(str(h) for h in g.hyriv), lon_block=float(g.lon.mean()), lat_block=float(g.lat.mean()),
                 log_area_block=float(g.ln_up.mean()))
        r["n_mouths_dropped"] = r["n_mouths_set_a"] - r["n_mouths"]
        r["coast_position"] = T110.coast_position(r["sea"], r["lon_block"], r["lat_block"])
        for c in COVS:
            r[c] = float(g[c].mean())
        for c in RESP_ORDER + (CTRL,):
            v = g[c].to_numpy(float)
            r["y_" + c] = float(np.nanmean(v)) if np.isfinite(v).any() else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def boot_blocks(pos_of, dk, V, blocks):
    """Replicates x blocks: mean over the remaining mouths of each block of the replicate values V (replicates x mouths, columns indexed by
    pos_of[hyriv]); NaN where no mouth of the block has a finite value."""
    out = np.full((V.shape[0], len(blocks)), np.nan)
    hy = dk.hyriv.to_numpy()
    bl = dk.block.to_numpy()
    with np.errstate(invalid="ignore"):
        for j, b in enumerate(blocks):
            cols = [pos_of[int(h)] for h in hy[bl == b]]
            sub = V[:, cols]
            cnt = np.isfinite(sub).sum(1)
            s = np.nansum(np.where(np.isfinite(sub), sub, 0.0), axis=1)
            out[:, j] = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan)
    return out


def block_rule(A):
    n_sea = {s: int((A.sea == s).sum()) for s in SEAS3}
    n_tot = int(sum(n_sea.values()))
    ok = bool(n_tot >= MIN_BLOCKS_TOTAL and all(v >= MIN_BLOCKS_SEA for v in n_sea.values()))
    return ok, n_tot, n_sea


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study soil covariate step 3: P3 extension of the soil tests (H6b)")
    ap.add_argument("--before-r12", action="store_true", help="allow the run before the spec revision r12 records the covariate hash")
    ap.add_argument("--scratch", action="store_true", help="write the outputs to <scratch>/soil_p3/ (test run)")
    ap.add_argument("--meta-r2", action="store_true", help="v1.1: recompute, require the table text to equal tables/p2_soil_analysis_v2.csv and "
                                                          "the v2 meta numbers to be unchanged, write only the meta r2 (the table is never written)")
    args = ap.parse_args(argv)
    sha_cov = sha256_file(COV_TABLE)
    sha_v1 = sha256_file(ANALYSIS_V1)
    if sha_cov != FROZEN_SHA256 or sha_v1 != ANALYSIS_V1_SHA256:
        print("REFUSED: covariate table %s or analysis table v1 %s differs from the frozen hashes" % (sha_cov[:16], sha_v1[:16]), file=sys.stderr)
        return 2
    r12_state = "absent"
    if os.path.exists(R12):
        if FROZEN_SHA256 not in open(R12, encoding="utf-8").read():
            print("REFUSED: %s exists but does not record the covariate hash %s" % (R12, FROZEN_SHA256), file=sys.stderr)
            return 2
        r12_state = "present, hash recorded"
    elif not args.before_r12:
        print("REFUSED: spec r12 (%s) is not written yet; run with --before-r12 (recorded in the meta)" % R12, file=sys.stderr)
        return 2
    meta_v2_path = OUT.replace(".csv", "_meta.json")
    meta_r2_path = None
    if args.meta_r2:
        for p in (OUT, meta_v2_path):
            if not os.path.exists(p):
                print("REFUSED: --meta-r2 needs the existing v2 output %s" % p, file=sys.stderr)
                return 2
        if sha256_file(OUT) != OUT_SHA256:
            print("REFUSED: %s is not the v2 table written by v1 of this script (SHA-256 %s)" % (OUT, OUT_SHA256[:16]), file=sys.stderr)
            return 2
        if args.scratch:
            sdir = C.SCRATCH + "/soil_p3"
            os.makedirs(sdir, exist_ok=True)
            meta_r2_path = C.fresh(sdir + "/p2_soil_analysis_v2_meta_r2.json")
            logfile = sdir + "/112_p2_soil_tests_p3_meta_r2_scratch.log"
        else:
            if os.path.exists(OUT_META_R2):
                print("REFUSED: output exists (never overwritten): %s" % OUT_META_R2, file=sys.stderr)
                return 2
            meta_r2_path, logfile = OUT_META_R2, LOGFILE_R2
        out = OUT
    elif args.scratch:
        sdir = C.SCRATCH + "/soil_p3"
        os.makedirs(sdir, exist_ok=True)
        out = C.fresh(sdir + "/p2_soil_analysis_v2.csv")
        logfile = sdir + "/112_p2_soil_tests_p3_scratch.log"
    else:
        out, logfile = OUT, LOGFILE
        for p in (out, out.replace(".csv", "_meta.json")):
            if os.path.exists(p):
                print("REFUSED: output exists (never overwritten): %s" % p, file=sys.stderr)
                return 2
    log = C.logger(logfile)
    t0 = time.time()
    log("=== %s %s%s%s; covariate table %s and analysis table v1 %s verified; r12 %s" % (
        SCRIPT, VERSION, " (scratch)" if args.scratch else "", " (meta r2 mode: the table is compared, not written)" if args.meta_r2 else "",
        sha_cov[:16], sha_v1[:16], r12_state))

    soil = pd.read_csv(COV_TABLE)
    master = pd.read_csv(MASTER)
    M = pd.read_csv(MOUTH, low_memory=False, dtype={"dropped_reason": str, "null_primary_kind": str, "null_storm_kind": str})
    jr = pd.read_csv(JRP, low_memory=False)
    jmeta = json.load(open(JRP_META, encoding="utf-8"))
    v1 = pd.read_csv(ANALYSIS_V1, dtype=str, keep_default_na=False)
    sha_jrp = sha256_file(JRP)
    rows, checks = [], []

    def chk(name, ok, detail=""):
        checks.append(dict(check=name, ok=bool(ok), detail=str(detail)))
        log("check %-4s %s%s" % ("ok" if ok else "FAIL", name, (": " + str(detail)[:300]) if detail != "" else ""))
        rows.append(dict(row_type="p3_gate", analysis="p3_primary", stage=STAGE, config_id=CFG, check=name, ok=int(bool(ok)), detail=str(detail)[:500]))
        return ok

    # ---------------------------------------------------------------------------------------------- P3 table and gates
    ok_real = chk("P3 table from the real run (meta: synthetic_input false, g2_decision GO, gate real, pairs %s)" % jmeta.get("pairs"),
                  jmeta.get("synthetic_input") is False and jmeta.get("g2_decision") == "GO" and bool(jmeta.get("gate", {}).get("real")),
                  "script %s, version %s, created %s, SHA-256 %s" % (jmeta.get("script"), jmeta.get("version"), jmeta.get("created"), sha_jrp[:16]))
    pairs = list(jmeta["pairs"])
    S = jr[(jr.config_id.astype(str) == CFG) & (jr.pair == PAIR) & (jr.level == LEVEL) & (jr["sample"] == SAMPLE)].reset_index(drop=True)
    setA = set(master.hyriv[master.set_a_pre_g1 == 1].astype(int))
    order = [int(h) for h in dict.fromkeys(jr[jr.config_id.astype(str) == CFG].hyriv)]
    ok_rows = chk("S00 %s %s %s rows: 59, one per set A mouth, in the mouth order of the table" % (PAIR, LEVEL, SAMPLE),
                  len(S) == 59 and set(S.hyriv.astype(int)) == setA and [int(h) for h in S.hyriv] == order, "%d rows" % len(S))
    m0 = M[M.config_id.astype(str) == CFG].set_index("hyriv")
    ms = master.set_index("hyriv")
    so = soil.set_index("hyriv")
    hy = S.hyriv.astype(int).to_numpy()
    ok_blk = chk("block and sea of every P3 row equal the S00 rows of the P2 mouth table (blocks of 3.7)",
                 bool((m0.loc[hy, "block"].to_numpy() == S.block.to_numpy()).all() and (m0.loc[hy, "sea"].astype(str).to_numpy() == S.sea.astype(str).to_numpy()).all()))
    ok_up = chk("upland_km2 of the P3 rows equals the master table", bool(np.allclose(ms.loc[hy, "upland_km2"].to_numpy(float), S.upland_km2.to_numpy(float),
                                                                                       rtol=1e-9, atol=1e-6)))
    rel_n = float(np.nanmax(np.abs(S.T_AND_null / S.T_AND - S.A_null) / S.A_null))
    rel_s = float(np.nanmax(np.abs(S.T_AND_season / S.T_AND - S.A_season) / S.A_season))
    ok_def = chk("A_null = T_AND_null / T_AND and A_season = T_AND_season / T_AND at every mouth (relative 1e-9)", rel_n < 1e-9 and rel_s < 1e-9,
                 "max relative differences %.2g and %.2g" % (rel_n, rel_s))
    ok_B = chk("B_boot 1,000 at every row", bool((S.B_boot == 1000).all()), sorted(set(S.B_boot)))
    D3, p3files = load_p3_boot(log, len(order), pairs)
    ok_cfg = chk("P3 checkpoints: one configuration, kind and spec hash, equal to the S00 engine record of the run summary",
                 len({f["config_int"] for f in p3files}) == 1 and len({f["spec_hash"] for f in p3files}) == 1 and
                 p3files[0]["spec_hash"] == jmeta.get("engine", {}).get("S00_BOOT_B1000", {}).get("spec_hash"),
                 "config_int %s, spec_hash %s" % (p3files[0]["config_int"], p3files[0]["spec_hash"]))
    li, si = J.LEVELS.index(LEVEL), J.SAMPLES.index(SAMPLE)
    Rrep = {}
    band_rel = {}
    for resp in RESP_ORDER:
        col = RESP3[resp]["col"]
        R = unpack_stat(D3, pairs, PAIR, col)[:, :, si, li]
        b = J.jrp_bands(R)
        band_rel[resp] = max(float(np.nanmax(np.abs(b["lo"] / S[col + "_lo"].to_numpy(float) - 1))),
                             float(np.nanmax(np.abs(b["hi"] / S[col + "_hi"].to_numpy(float) - 1))))
        Rrep[resp] = R
    ok_band = chk("p2lib.jrp.jrp_bands of the unpacked replicates reproduces A_null_lo/hi and A_season_lo/hi of the table at all 59 mouths "
                  "(relative %.0e; fixes the layout and the mouth order of the checkpoints)" % BAND_GATE_REL,
                  all(v < BAND_GATE_REL for v in band_rel.values()), "max relative differences %s" % {k: "%.2g" % v for k, v in band_rel.items()})
    if not (ok_real and ok_rows and ok_blk and ok_up and ok_def and ok_B and ok_cfg and ok_band):
        log("STOPPED: a gate failed")
        return 1

    # ---------------------------------------------------------------------------------------------- mouth frame and the drop rule
    dm = pd.DataFrame(dict(hyriv=hy, river_basin_name=S.river_basin_name.to_numpy(), sea=S.sea.astype(str).to_numpy(), block=S.block.astype(int).to_numpy()))
    dm["upland_master"] = ms.loc[hy, "upland_km2"].to_numpy(float)
    dm["ln_up"] = np.log(dm.upland_master)
    dm["lon"] = ms.loc[hy, "lon_mouth"].to_numpy(float)
    dm["lat"] = ms.loc[hy, "lat_mouth"].to_numpy(float)
    for c in COVS:
        dm[c] = so.loc[hy, c].to_numpy(float)
    for resp in RESP_ORDER:
        a = S[RESP3[resp]["col"]].to_numpy(float)
        dm[RESP3[resp]["col"]] = a
        with np.errstate(invalid="ignore", divide="ignore"):
            dm[resp] = np.where(np.isfinite(a) & (a > 0), np.log(np.where(a > 0, a, 1.0)), np.nan)
    dm["extrapolation_flag"] = S.extrapolation_flag.to_numpy(float)
    dm["n_and_events"] = S.n_and_events.to_numpy(float)
    dm["T_AND"] = S.T_AND.to_numpy(float)
    dm["gof_flag"] = S.gof_flag.to_numpy(float)
    dm[CTRL] = m0.loc[hy, CTRL].to_numpy(float)
    miss = ~(np.isfinite(dm.logA_null) & np.isfinite(dm.logA_season))
    flag = dm.extrapolation_flag.to_numpy() == 1
    dm["keep"] = (~flag) & (~miss)
    dm["drop_reason"] = np.where(flag, "extrapolation_flag 1", np.where(miss, "missing or non-positive A", ""))
    dk = dm[dm.keep].reset_index(drop=True)
    log("drop rule (4.6): %d of 59 set A mouths dropped (%d extrapolation-flagged, %d with a missing A); %d remain" % (
        int((~dm.keep).sum()), int(flag.sum()), int((miss & ~flag).sum()), len(dk)))
    for r in dm.itertuples():
        rows.append(dict(row_type="p3_mouth", analysis="p3_primary", stage=STAGE, config_id=CFG, pair=PAIR, level=LEVEL, sample=SAMPLE, hyriv=int(r.hyriv),
                         river_basin_name=r.river_basin_name if isinstance(r.river_basin_name, str) else "", sea=r.sea, block=int(r.block),
                         upland_km2=r.upland_master, f_D=r.f_D, A_null=r.A_null, A_season=r.A_season, extrapolation_flag=int(r.extrapolation_flag),
                         n_and_events=r.n_and_events, T_AND=r.T_AND, gof_flag=int(r.gof_flag), kept=int(r.keep), drop_reason=r.drop_reason))

    # ---------------------------------------------------------------------------------------------- blocks and the block rule
    B_all = block_frame_p3(dk, dm)
    B_full = block_frame_p3(dm.assign(keep=True), dm)
    dropped_blocks = sorted(set(B_full.block) - set(B_all.block))
    # v1.1: geography of the drop (basin name, longitude and upland area of the dropped mouths; blocks dropped entirely or in part)
    def _mouths(g):
        return [dict(hyriv=int(r.hyriv), river_basin_name=(r.river_basin_name if isinstance(r.river_basin_name, str) else ""),
                     lon_mouth=round(float(r.lon), 4), upland_km2=round(float(r.upland_master), 1)) for r in g.itertuples()]
    drop_detail = []
    for b in sorted(set(dm.block[~dm.keep])):
        g_all, g_drop = dm[dm.block == b], dm[(dm.block == b) & (~dm.keep)]
        drop_detail.append(dict(block=int(b), sea=str(g_all.sea.iloc[0]), entirely=bool(b in dropped_blocks), n_set_a=int(len(g_all)),
                                n_dropped=int(len(g_drop)), lon_min=round(float(g_all.lon.min()), 4), lon_max=round(float(g_all.lon.max()), 4),
                                dropped=_mouths(g_drop), remaining=_mouths(g_all[g_all.keep])))
    bs_ent = [d for d in drop_detail if d["sea"] == "Black Sea" and d["entirely"]]
    bs_east_left = sorted(int(b) for b in B_all.block[(B_all.sea == "Black Sea") & (B_all.lon_block > EAST_BS_LON)])
    big = dm[~dm.keep].sort_values("upland_master", ascending=False).head(2)
    drop_geo = ("Black Sea blocks dropped entirely: %s; %d of them east of %.0f degrees E; the Black Sea blocks east of %.0f degrees E that remain: %s "
                "(%s); the two largest dropped catchments: %s" % (
                    "; ".join("%d at %s degrees E%s" % (d["block"], ("%.2f" % d["lon_min"]) if d["lon_min"] == d["lon_max"] else
                                                        "%.2f to %.2f" % (d["lon_min"], d["lon_max"]),
                                                        (" (" + ", ".join("%s, HYRIV %d" % (m_["river_basin_name"], m_["hyriv"]) for m_ in d["dropped"]
                                                                          if m_["river_basin_name"]) + ")") if any(m_["river_basin_name"] for m_ in d["dropped"]) else "")
                              for d in bs_ent),
                    sum(d["lon_min"] > EAST_BS_LON for d in bs_ent), EAST_BS_LON, EAST_BS_LON, ", ".join(str(b) for b in bs_east_left),
                    "; ".join("block %d loses %d of %d mouths" % (d["block"], d["n_dropped"], d["n_set_a"]) for d in drop_detail
                              if d["sea"] == "Black Sea" and not d["entirely"]) or "none loses a mouth",
                    " and ".join("%s (HYRIV %d, block %d, %s km2)" % (r.river_basin_name if isinstance(r.river_basin_name, str) else "unnamed",
                                                                     int(r.hyriv), int(r.block), "{:,.1f}".format(float(r.upland_master))) for r in big.itertuples())))
    log("drop geography: %s" % drop_geo)
    A0 = B_all[B_all.sea.isin(SEAS3)].reset_index(drop=True)
    rule_ok, n_tot, n_sea = block_rule(A0)
    n_sea_all = {s: int((B_full.sea == s).sum()) for s in SEAS4}
    ok_rule = chk("block rule of 12.7: at least %d blocks outside the Marmara and at least %d per sea" % (MIN_BLOCKS_TOTAL, MIN_BLOCKS_SEA), rule_ok,
                  "%d blocks remain outside the Marmara (%s); Marmara %d of %d; blocks dropped entirely: %s" % (
                      n_tot, ", ".join("%s %d of %d" % (s, n_sea[s], n_sea_all[s]) for s in SEAS3), int((B_all.sea == "Marmara").sum()),
                      n_sea_all["Marmara"], dropped_blocks))
    tested_all = bool(rule_ok)
    blocks0 = A0.block.to_numpy()
    des0 = T110.Design(A0.sea, A0.log_area_block, A0.coast_position, SEAS3)
    rot0 = des0.rotation_index()
    log("P3 primary design: %d blocks, strata %s, k = %d controls, %s rotation arrangements" % (des0.n, des0.strata, des0.k, sep(len(rot0))))

    # bootstrap block responses
    pos3 = {h: i for i, h in enumerate(order)}
    Yb = {}
    nan_mouth_rep = {}
    for resp in RESP_ORDER:
        R = Rrep[resp]
        with np.errstate(invalid="ignore", divide="ignore"):
            V = np.where(np.isfinite(R) & (R > 0), np.log(np.where(R > 0, R, 1.0)), np.nan)
        cols = [pos3[int(h)] for h in dk.hyriv]
        nan_mouth_rep[resp] = int((~np.isfinite(V[:, cols])).sum())
        Yb[resp] = boot_blocks(pos3, dk, V, blocks0)
    d0 = T110.mouth_frame(M, CFG, soil, master)
    Dp2, _dep, ix, p2files = T110.load_boot(sep_replicates(log), len(d0))
    pos2 = {int(h): i for i, h in enumerate(d0.hyriv)}
    Yb[CTRL] = boot_blocks(pos2, dk, Dp2[:, :, ix["theta_Q"]], blocks0)
    th_chk = float(np.max(np.abs(d0.set_index("hyriv").loc[dk.hyriv, "theta_Q"].to_numpy(float) - dk.theta_Q.to_numpy(float))))
    chk("theta_Q of the remaining mouths equals the S00 mouth frame of script 110 (P2 bootstrap mouth order)", th_chk < 1e-12, "max %.2g" % th_chk)
    for resp in RESP_ORDER + (CTRL,):
        okr = np.isfinite(Yb[resp]).all(1)
        log("bootstrap block responses %-11s: %s replicates, %s with a missing block value (dropped); non-finite mouth-replicate values %s" % (
            resp, sep(Yb[resp].shape[0]), sep(int((~okr).sum())), nan_mouth_rep.get(resp, "n/a (P2 bootstrap)")))

    # ---------------------------------------------------------------------------------------------- collinearity and testability
    gate = {}
    for cov in ("f_D", "f_dry", "f_shallow", "f_D_uncleaned"):
        s = A0[cov].to_numpy()
        rs = stats.rankdata(s)
        e = des0.resid(rs)
        sst = ((rs - rs.mean()) ** 2).sum()
        r2s = 1 - float(e @ e) / sst if sst > 0 else np.nan
        vif = 1 / (1 - r2s) if r2s < 1 else np.inf
        rho_a = stats.spearmanr(s, A0.log_area_block).statistic
        n_ge = int((s >= GATE_SHARE).sum())
        testable = bool(n_ge >= GATE_MIN_BLOCKS and vif <= GATE_VIF_MAX)
        gate[cov] = dict(n_ge=n_ge, vif=vif, r2s=r2s, rho_area=rho_a, testable=testable)
        rows.append(dict(row_type="p3_collinearity", analysis="p3_primary", stage=STAGE, config_id=CFG, covariate=cov, n_blocks=des0.n,
                         spearman_log_area=rho_a, R2_s=r2s, vif=vif, n_ge_share=n_ge, gate_share=GATE_SHARE, gate_min_blocks=GATE_MIN_BLOCKS,
                         gate_vif_max=GATE_VIF_MAX, testable=int(testable),
                         role={"f_D": "SOIL-1 confirmatory (Family 3)", "f_dry": "SOIL-2 exploratory (Family 4)", "f_shallow": "SOIL-3 sensitivity R4",
                               "f_D_uncleaned": "sensitivity R5"}[cov]))
        log("collinearity %-14s Spearman with log area %+.3f, R2_s %.3f, VIF %.2f, blocks >= 0.05: %d of %d -> %s" % (
            cov, rho_a, r2s, vif, n_ge, des0.n, "testable" if testable else "NOT testable"))

    # ---------------------------------------------------------------------------------------------- primary rows
    def resp_code(resp):
        return RESP3[resp]["code"] if resp in RESP3 else CTRL_CODE

    def resp_label(resp):
        return RESP3[resp]["label"] if resp in RESP3 else "discharge extremal index theta_Q (positive control, P3 block set)"

    def run_primary(cov, resp, family, row_type, tested):
        s = A0[cov].to_numpy()
        y = A0["y_" + resp].to_numpy()
        assert (np.isfinite(y) & np.isfinite(s)).all(), "missing block values for %s %s" % (cov, resp)
        ps = T110.partial_spearman(des0, y, s)
        r = dict(row_type=row_type, analysis="p3_primary", stage=STAGE, config_id=CFG, mouth_set="set_a", pair=PAIR, level=LEVEL, sample=SAMPLE,
                 family=family, covariate=cov, response=resp, response_label=resp_label(resp), strata="+".join(des0.strata), n_blocks=des0.n,
                 k_controls=des0.k, rho_p=ps["rho"], delta_R2=ps["dr2"], R2_reduced=ps["r2_red"], R2_full=ps["r2_full"], tested=int(tested))
        if tested:
            r["p_FL"], _ = T110.fl_test(des0, ps, rng_for(cov, resp_code(resp), "p3_primary"), B_PERM)
            r["B"] = B_PERM
            r["p_rot"], r["n_rot"] = T110.rot_test(des0, ps, rot0)
            r["seed_entropy"] = SEED_ENTROPY
            r["seed_spawn_key"] = "%d,%d,%d" % (COV_CODE[cov], resp_code(resp), CFG_CODE["p3_primary"])
        lo, hi, nb, ndrop, rb = T110.band_rho(des0, Yb[resp], ps["rs"])
        lam = T110.reliability(Yb[resp], y)
        flo, fhi = fisher(ps["rho"], des0.n, des0.k)
        r.update(band_lo=lo, band_hi=hi, band_excludes_0=int(np.isfinite(lo) and (lo > 0 or hi < 0)), n_boot=nb, n_boot_dropped=ndrop,
                 band_source=("P3 water-year bootstrap of driver 80 (cache/p2_p3_S00_BOOT, 1,000 replicates; T_AND,null fixed at its observed median)"
                              if resp in RESP3 else "P2 S00 water-year bootstrap of driver 79 (cache/p2_p2_S00_BOOT, 1,000 replicates)"),
                 lambda_rel=lam, fisher_lo=flo, fisher_hi=fhi, fisher_excludes_0=int(np.isfinite(flo) and (flo > 0 or fhi < 0)))
        r["lambda_nonpositive"] = int(not (np.isfinite(lam) and lam > 0))
        r["noise_to_signal"] = 1.0 - lam if np.isfinite(lam) else np.nan     # mean bootstrap variance / between-block variance
        for a, tag in ((0.05, "a05"), (0.025, "a025")):
            r["mde_" + tag] = T110.mde(des0.n, des0.k, a)
            r["r_crit_" + tag] = T110.r_crit(des0.n, des0.k, a)
            r["mde_att_" + tag] = r["mde_" + tag] / np.sqrt(lam) if np.isfinite(lam) and lam > 0 else np.nan   # undefined when lambda <= 0
        return r, ps, rb

    def informative(r):
        return bool(r["lambda_nonpositive"] == 0 and np.isfinite(r["mde_att_a05"]) and r["mde_att_a05"] < 1.0)

    ctrl, ps_c, rb_c = run_primary("f_D", CTRL, "control", "p3_control", tested_all)
    ctrl_detected = bool(tested_all and ctrl["p_FL"] <= ALPHA_CONTROL and ctrl["band_excludes_0"] == 1)
    ctrl.update(detected=int(ctrl_detected), detected_rule="positive control detected when p_FL <= 0.10 and the 90 % band excludes 0",
                expected_sign="positive (design note 12.5)",
                outcome="%s (two-sided rule); observed sign %s, %s the sign expected in design note 12.5" % (
                    "detected" if ctrl_detected else "not detected", "negative" if ctrl["rho_p"] < 0 else "positive",
                    "opposite to" if ctrl["rho_p"] < 0 else "as"))
    rows.append(ctrl)
    log("positive control (P3 block set) f_D vs theta_Q: rho_p %+.3f, p_FL %.4f, p_rot %.4f, band %+.3f to %+.3f (%s), Fisher %+.3f to %+.3f -> %s" % (
        ctrl["rho_p"], ctrl["p_FL"], ctrl["p_rot"], ctrl["band_lo"], ctrl["band_hi"], sep(ctrl["n_boot"]), ctrl["fisher_lo"], ctrl["fisher_hi"],
        "detected" if ctrl_detected else "NOT detected"))
    resid_cols = {"res_theta_Q": ps_c["e_y"]}
    fam_rows = {3: [], 4: []}
    ps_all = {CTRL: ps_c}
    rb_all = {CTRL: rb_c}
    for fam, cov in ((3, "f_D"), (4, "f_dry")):
        tested = tested_all and gate[cov]["testable"]
        for resp in RESP_ORDER:
            r, ps, rb = run_primary(cov, resp, fam, "p3_test", tested)
            if not tested:
                r["outcome"] = ("not tested (%s); rho_p and band descriptive only" % (
                    "block rule of 12.7 not met" if not tested_all else "testability gate not met: %d of %d blocks >= %.2f, VIF %.2f" % (
                        gate[cov]["n_ge"], des0.n, GATE_SHARE, gate[cov]["vif"])))
            fam_rows[fam].append(r)
            if cov == "f_D":
                ps_all[resp] = ps
                rb_all[resp] = rb
                resid_cols["res_" + resp] = ps["e_y"]
                resid_cols["res_f_D"] = ps["e_s"]
    for fam in (3, 4):
        fr = fam_rows[fam]
        if fr and fr[0]["tested"]:
            p = np.array([r["p_FL"] for r in fr])
            q = T110.bh_q(p)
            flag_, thr = T110.I.bh_fdr(p, np.ones(len(p), bool), ALPHA_FDR)
            assert all((f == 1) == (qq <= ALPHA_FDR + 1e-12) for f, qq in zip(flag_, q)), "BH flags and q disagree"
            qrot = T110.bh_q(np.array([r["p_rot"] for r in fr]))
            for r, qq, f, qr in zip(fr, q, flag_, qrot):
                r.update(q_BH=qq, bh_flag=int(f), bh_threshold=thr, q_rot=qr)
                r["detected"] = int(qq <= ALPHA_FDR and r["band_excludes_0"] == 1 and r["p_rot"] <= ALPHA_ROT)
                r["material"] = int(r["detected"] == 1 and r["delta_R2"] >= MATERIAL_DR2)
                r["detected_q_rot"] = int(qq <= ALPHA_FDR and r["p_rot"] <= ALPHA_ROT)
                r["outcome"] = "material" if r["material"] else ("detected_small" if r["detected"] else "not_detectable")
                if fam == 3 and not ctrl_detected:
                    r["outcome"] += "; uninformative about soil control of the modelled discharge (positive control not detected)"
        rows.extend(fr)
        for r in fr:
            log("Family %d %-6s %-11s rho_p %+.3f dR2 %.3f p_FL %s q %s p_rot %s q_rot %s band %+.3f to %+.3f (%s) Fisher %+.3f to %+.3f lambda %.3f "
                "MDE %.3f att %.3f -> %s" % (fam, r["covariate"], r["response"], r["rho_p"], r["delta_R2"], fmt_p(r.get("p_FL")), fmt_p(r.get("q_BH")),
                                             fmt_p(r.get("p_rot")), fmt_p(r.get("q_rot")), r["band_lo"], r["band_hi"], sep(r["n_boot"]), r["fisher_lo"],
                                             r["fisher_hi"], r["lambda_rel"], r["mde_a05"], r["mde_att_a05"], r["outcome"]))
    f3 = {r["response"]: r for r in fam_rows[3]}

    # interval, power and rotation BH rows (review diagnostics of script 113)
    for resp in RESP_ORDER + (CTRL,):
        r = f3[resp] if resp in f3 else ctrl
        rb = rb_all[resp]
        rho = r["rho_p"]
        med = float(np.median(rb)) if rb.size else np.nan
        pos_ = float(np.mean(rb <= rho)) if rb.size else np.nan
        basic = (2 * rho - r["band_hi"], 2 * rho - r["band_lo"])
        det_basic = np.nan
        if resp in f3 and r["tested"]:
            det_basic = int(r["q_BH"] <= ALPHA_FDR and (basic[0] > 0 or basic[1] < 0) and r["p_rot"] <= ALPHA_ROT)
        rows.append(dict(row_type="p3_interval", analysis="p3_primary", stage=STAGE, config_id=CFG, family=(3 if resp in f3 else "control"),
                         covariate="f_D", response=resp, rho_p=rho, n_blocks=des0.n, k_controls=des0.k, fisher_lo=r["fisher_lo"], fisher_hi=r["fisher_hi"],
                         fisher_excludes_0=r["fisher_excludes_0"], band_lo=r["band_lo"], band_hi=r["band_hi"], n_boot=r["n_boot"], replicate_median=med,
                         observed_percentile=pos_, basic_lo=basic[0], basic_hi=basic[1], basic_excludes_0=int(basic[0] > 0 or basic[1] < 0),
                         band_contains_estimate=int(r["band_lo"] <= rho <= r["band_hi"]), detected=r.get("detected", np.nan),
                         detected_with_basic_band=det_basic,
                         note="Fisher z: between-block sampling interval, n - 3 - k = %d; band: 90 %% water-year percentile band (estimation noise of "
                              "the block responses, blocks fixed); basic = 2 rho - (upper, lower)" % (des0.n - 3 - des0.k)))
        rows.append(dict(row_type="p3_power", analysis="p3_primary", stage=STAGE, config_id=CFG, covariate="f_D", response=resp, n_blocks=des0.n,
                         k_controls=des0.k, lambda_rel=r["lambda_rel"], lambda_nonpositive=r["lambda_nonpositive"], noise_to_signal=r["noise_to_signal"],
                         mde_a05=r["mde_a05"], mde_att_a05=r["mde_att_a05"], r_crit_a05=r["r_crit_a05"], informative=int(informative(r)),
                         note="attenuated MDE = MDE / sqrt(lambda); 1 or more, or lambda <= 0 (bootstrap variance of the block response at least its "
                              "between-block variance; attenuated MDE undefined): the test cannot detect any correlation and is reported as uninformative"))
        log("interval %-11s rho %+.3f Fisher %+.3f to %+.3f; band %+.3f to %+.3f (replicate median %+.3f, observed at percentile %.3f); basic %+.3f to "
            "%+.3f; lambda %.3f, MDE %.3f, attenuated %.3f" % (resp, rho, r["fisher_lo"], r["fisher_hi"], r["band_lo"], r["band_hi"], med, pos_,
                                                               basic[0], basic[1], r["lambda_rel"], r["mde_a05"], r["mde_att_a05"]))
    if fam_rows[3] and fam_rows[3][0]["tested"]:
        for r in fam_rows[3]:
            rows.append(dict(row_type="p3_rotation_bh", analysis="p3_primary", stage=STAGE, config_id=CFG, family=3, covariate="f_D", response=r["response"],
                             p_rot=r["p_rot"], q_rot=r["q_rot"], q_BH=r["q_BH"], detected_rot_bh=int(r["q_rot"] <= ALPHA_ROT),
                             note="BH over the two Family 3 rotation p values (script 113 rule)"))

    # decomposition by sea and within-sea models
    sea_arr = A0.sea.to_numpy()
    decomp = {}
    for resp in RESP_ORDER + (CTRL,):
        ps = ps_all[resp]
        ey, es = ps["e_y"], ps["e_s"]
        tot = float(ey @ es)
        rc = T110.r_crit(des0.n, des0.k, 0.05)
        reportable = int(abs(ps["rho"]) >= rc)
        decomp[resp] = {}
        rows.append(dict(row_type="p3_decomposition", analysis="p3_primary", stage=STAGE, config_id=CFG, covariate="f_D", response=resp, sea="all",
                         n_blocks=des0.n, cov_share=1.0, r_within=ps["rho"], slope=float(tot / (es @ es)), x_min=float(es.min()), x_max=float(es.max()),
                         cov_share_reportable=reportable))
        for s in SEAS3:
            mk = sea_arr == s
            sh = float((ey[mk] @ es[mk]) / tot) if tot != 0 else np.nan
            rw = float(np.corrcoef(ey[mk], es[mk])[0, 1]) if (np.std(es[mk]) > 0 and np.std(ey[mk]) > 0) else np.nan
            sl = float((ey[mk] @ es[mk]) / (es[mk] @ es[mk])) if (es[mk] @ es[mk]) > 0 else np.nan
            decomp[resp][s] = dict(share=sh, r=rw, slope=sl, n=int(mk.sum()))
            rows.append(dict(row_type="p3_decomposition", analysis="p3_primary", stage=STAGE, config_id=CFG, covariate="f_D", response=resp, sea=s,
                             n_blocks=int(mk.sum()), cov_share=sh, r_within=rw, slope=sl, x_min=float(es[mk].min()), x_max=float(es[mk].max()),
                             cov_share_reportable=reportable,
                             note="residuals of the pooled model; cov_share = sum over the sea of e_y e_s / total; reported in text only when |rho_p| >= "
                                  "the critical value"))
        log("decomposition %-11s %s" % (resp, "; ".join("%s share %s r %s" % (s, fmt(decomp[resp][s]["share"], 3), fmt(decomp[resp][s]["r"], 3)) for s in SEAS3)))
    within = {}
    for s in SEAS3:
        As = A0[A0.sea == s].reset_index(drop=True)
        ds = T110.Design(As.sea, As.log_area_block, As.coast_position, (s,))
        ridx = ds.rotation_index()
        within[s] = {}
        for resp in RESP_ORDER + (CTRL,):
            ps = T110.partial_spearman(ds, As["y_" + resp].to_numpy(), As["f_D"].to_numpy())
            if ps is None:
                rows.append(dict(row_type="p3_within_sea", analysis="p3_within_" + s, stage=STAGE, config_id=CFG, covariate="f_D", response=resp, sea=s,
                                 n_blocks=ds.n, outcome="not estimable (no residual variation)"))
                continue
            p_fl, _ = T110.fl_test(ds, ps, rng_for("f_D", resp_code(resp), "p3_within_" + s), B_PERM)
            p_rot, n_rot = T110.rot_test(ds, ps, ridx)
            lo, hi = fisher(ps["rho"], ds.n, ds.k)
            within[s][resp] = dict(rho_p=ps["rho"], p_FL=p_fl, p_rot=p_rot, n=ds.n, fisher_lo=lo, fisher_hi=hi)
            rows.append(dict(row_type="p3_within_sea", analysis="p3_within_" + s, stage=STAGE, config_id=CFG, covariate="f_D", response=resp, sea=s,
                             n_blocks=ds.n, k_controls=ds.k, n_zero_fD=int((As.f_D == 0).sum()), rho_p=ps["rho"], delta_R2=ps["dr2"], p_FL=p_fl, B=B_PERM,
                             p_rot=p_rot, n_rot=n_rot, fisher_lo=lo, fisher_hi=hi, seed_entropy=SEED_ENTROPY,
                             seed_spawn_key="%d,%d,%d" % (COV_CODE["f_D"], resp_code(resp), CFG_CODE["p3_within_" + s]),
                             note="separate model inside one sea: partial Spearman given rank area, Freedman-Lane permutation, rotation along the coast "
                                  "of the sea (2 x n arrangements); descriptive (outside the families)"))
            log("within %-13s %-11s n %2d rho_p %+.3f Fisher %+.3f to %+.3f p_FL %.4f p_rot %.4f" % (s, resp, ds.n, ps["rho"], lo, hi, p_fl, p_rot))

    # ---------------------------------------------------------------------------------------------- block rows
    for _, b in B_all.iterrows():
        r = dict(row_type="p3_block", analysis="p3_primary", stage=STAGE, config_id=CFG, mouth_set="set_a", analysed=int(b.sea in SEAS3))
        r.update({k: b[k] for k in B_all.columns})
        if b.sea in SEAS3:
            j = int(np.flatnonzero(blocks0 == b.block)[0])
            for k_, v in resid_cols.items():
                r[k_] = float(v[j])
        rows.append(r)

    # ---------------------------------------------------------------------------------------------- sensitivities (f_D, one factor at a time)
    sens_out = {}

    def run_sens(tag, blocks_df, cov, strata, extra=None):
        A = blocks_df[blocks_df.sea.isin(strata)].reset_index(drop=True)
        des = T110.Design(A.sea, A.log_area_block, A.coast_position, strata, extra=[A[x].to_numpy() for x in (extra or [])])
        ridx = des.rotation_index()
        ok_r, n_t, n_s = block_rule(A[A.sea.isin(SEAS3)])
        out_ = []
        for resp in RESP_ORDER:
            ps = T110.partial_spearman(des, A["y_" + resp].to_numpy(), A[cov].to_numpy())
            r = dict(row_type="p3_sensitivity", analysis=tag, sensitivity="%s: %s" % SENS[tag], stage=STAGE, config_id=CFG, mouth_set="set_a", family=3,
                     covariate=cov, response=resp, response_label=RESP3[resp]["label"], strata="+".join(des.strata), n_blocks=des.n, k_controls=des.k,
                     meets_block_rule=int(ok_r), blocks_per_sea=json.dumps({s: int((A.sea == s).sum()) for s in des.strata}))
            if ps is None:
                r["outcome"] = "not estimable (no residual variation)"
                out_.append(r)
                continue
            p_fl, _ = T110.fl_test(des, ps, rng_for(cov, resp_code(resp), tag), B_PERM)
            p_rot, n_rot = T110.rot_test(des, ps, ridx)
            lo, hi = fisher(ps["rho"], des.n, des.k)
            r.update(rho_p=ps["rho"], delta_R2=ps["dr2"], R2_reduced=ps["r2_red"], R2_full=ps["r2_full"], p_FL=p_fl, B=B_PERM, p_rot=p_rot, n_rot=n_rot,
                     fisher_lo=lo, fisher_hi=hi, seed_entropy=SEED_ENTROPY, seed_spawn_key="%d,%d,%d" % (COV_CODE[cov], resp_code(resp), CFG_CODE[tag]),
                     mde_a05=T110.mde(des.n, des.k, 0.05), r_crit_a05=T110.r_crit(des.n, des.k, 0.05), tested=1)
            out_.append(r)
        good = [r for r in out_ if "p_FL" in r]
        if good:
            q = T110.bh_q(np.array([r["p_FL"] for r in good]))
            for r, qq in zip(good, q):
                pr = f3[r["response"]]
                r["q_BH"] = qq
                r["detected_q_rot"] = int(qq <= ALPHA_FDR and r["p_rot"] <= ALPHA_ROT)
                r["sign_change"] = int(np.sign(r["rho_p"]) != np.sign(pr["rho_p"]))
                r["changes_reading"] = int(r["sign_change"] == 1 or r["detected_q_rot"] != pr.get("detected_q_rot", 0))
                negl = int(abs(r["rho_p"]) < NEGLIGIBLE_RHO and abs(pr["rho_p"]) < NEGLIGIBLE_RHO)
                vch = int(r["detected_q_rot"] != pr.get("detected_q_rot", 0))
                r["negligible_both"] = negl
                r["substantive_change"] = int(vch == 1 or (r["sign_change"] == 1 and min(abs(r["rho_p"]), abs(pr["rho_p"])) >= NEGLIGIBLE_RHO))
                r["outcome"] = ("changes the reading" if r["changes_reading"] else "same reading") + " (sign %s; q and rotation verdict %s vs primary %s)%s" % (
                    "changed" if r["sign_change"] else "kept", "detected" if r["detected_q_rot"] else "not detected",
                    "detected" if pr.get("detected_q_rot", 0) else "not detected", "" if ok_r else "; below the block rule of 12.7")
        for r in out_:
            log("%-7s %-11s n %2d k %d rho_p %s Fisher %s to %s p_FL %s p_rot %s q %s %s" % (
                tag, r["response"], r["n_blocks"], r["k_controls"], fmt(r.get("rho_p", np.nan), 3), fmt(r.get("fisher_lo", np.nan)),
                fmt(r.get("fisher_hi", np.nan)), fmt_p(r.get("p_FL")), fmt_p(r.get("p_rot")), fmt_p(r.get("q_BH")), r.get("outcome", "")))
        rows.extend(out_)
        sens_out[tag] = {r["response"]: r for r in out_}
        return out_

    n_r3 = None
    if tested_all:
        run_sens("p3_R1", B_all, "f_D", SEAS4)
        d3 = dk[dk.upland_master >= R3_MIN_KM2]
        B3 = block_frame_p3(d3, dm)
        n_r3 = dict(mouths=int(len(d3)), blocks=int(B3.sea.isin(SEAS3).sum()))
        log("R3 keeps %d of %d remaining mouths in %d blocks outside the Marmara" % (len(d3), len(dk), n_r3["blocks"]))
        run_sens("p3_R3", B3, "f_D", SEAS3)
        run_sens("p3_R4", B_all, "f_shallow", SEAS3)
        run_sens("p3_R5", B_all, "f_D_uncleaned", SEAS3)
        run_sens("p3_R7", B_all, "f_D", SEAS3, extra=["slope_mean_deg"])

    # ---------------------------------------------------------------------------------------------- wording (templates of 12.6 with the review rules)
    wording = {}
    reading = {}
    for resp in RESP_ORDER:
        r = f3[resp]
        txt_resp = RESP3[resp]["text"]
        subst = [t for t in sens_out if int(sens_out[t][resp].get("substantive_change", 0)) == 1]
        reading[resp] = dict(substantive=[SENS[t][0] for t in subst],
                             flag_only=[SENS[t][0] for t in sens_out if int(sens_out[t][resp].get("changes_reading", 0)) == 1 and t not in subst])
        if not r["tested"]:
            wording["Family 3 f_D %s" % resp] = "Descriptive only: %s (partial Spearman rho = %s)." % (r["outcome"], fmt(r["rho_p"]))
            continue
        base = "partial Spearman rho = %s, 90 %% sampling interval %s to %s" % (fmt(r["rho_p"]), fmt(r["fisher_lo"]), fmt(r["fisher_hi"]))
        if r["lambda_nonpositive"]:
            # v1.1: 'and no correlation can be detected' removed (it contradicted the closing "not 'not detectable'"); 'P3' removed
            txt = ("Uninformative: the water-year bootstrap variance of the block means of %s is %s times their variance between blocks "
                   "(reliability ratio %s), so the between-block differences lie within the estimation noise of the block responses; "
                   "%s. Not 'no effect' and not 'not detectable'." % (txt_resp.split(" (")[0], fmt(r["noise_to_signal"]), fmt(r["lambda_rel"]), base))
        elif not informative(r):
            txt = ("Uninformative: the block means of %s have a reliability of %s over the water-year bootstrap, so the minimum detectable effect "
                   "after attenuation is %s, above any possible correlation; %s. Not 'no effect' and not 'not detectable'." % (
                       txt_resp.split(" (")[0], fmt(r["lambda_rel"]), fmt(r["mde_att_a05"]), base))
        elif r["detected"]:
            dirn = "higher" if r["rho_p"] > 0 else "lower"
            dom = max(SEAS3, key=lambda s: decomp[resp][s]["share"] if np.isfinite(decomp[resp][s]["share"]) else -np.inf)
            txt = ("Within seas and at equal upland area, blocks with a larger %s had %s %s (%s, 90 %% bootstrap band %s to %s, q = %s, rotation p = %s)%s. "
                   "%d %% of the residual covariance comes from the %s (within-sea partial rho: %s). %s The soil share marks a catchment type; the "
                   "association is not a soil mechanism." % (
                       LABEL_FD, dirn, txt_resp.split(" (")[0], base, fmt(r["band_lo"]), fmt(r["band_hi"]), fmt_p(r["q_BH"]), fmt_p(r["p_rot"]),
                       ", which is material under the pre-registered rule" if r["material"] else ", detectable but small (rank R2 gain %s)" % fmt(r["delta_R2"], 3),
                       round(100 * decomp[resp][dom]["share"]), dom,
                       ", ".join("%s %s" % (s, fmt(within[s].get(resp, {}).get("rho_p", np.nan))) for s in SEAS3),
                       ("It does not survive the coastline rotation after multiplicity (q = %s)." % fmt(r["q_rot"], 3)) if r["q_rot"] > ALPHA_ROT else
                       "It survives the coastline rotation after multiplicity (q = %s)." % fmt(r["q_rot"], 3)))
            if subst:
                txt += " The verdict or the sign changes in sensitivities %s." % ", ".join(SENS[t][0] for t in subst)
        else:
            txt = ("No association of the %s with %s was detectable with %d blocks (%s; minimum detectable effect about %s at 80 %% power, %s after "
                   "attenuation by the noise of the block responses)." % (LABEL_FD, txt_resp.split(" (")[0], des0.n, base, fmt(r["mde_a05"]),
                                                                           fmt(r["mde_att_a05"])))
        if not ctrl_detected:
            txt += " The test is uninformative about soil control of the modelled discharge (the positive control on theta_Q was not detected on the same blocks)."
        wording["Family 3 f_D %s" % resp] = txt
    dom_c = max(SEAS3, key=lambda s: abs(decomp[CTRL][s]["r"]) if np.isfinite(decomp[CTRL][s]["r"]) else -np.inf)
    wording["positive control theta_Q (P3 blocks)"] = (
        "On the %d blocks of the amplification-factor analysis the %s was %s with the discharge extremal index theta_Q (partial Spearman rho = %s, 90 %% sampling interval "
        "%s to %s, band %s to %s, Freedman-Lane p = %s, rotation p = %s); the observed sign is %s, %s the positive sign expected in design note 12.5 "
        "(within-sea residual r: %s)." % (
            des0.n, LABEL_FD, "associated" if ctrl_detected else "not detectably associated", fmt(ctrl["rho_p"]), fmt(ctrl["fisher_lo"]), fmt(ctrl["fisher_hi"]),
            fmt(ctrl["band_lo"]), fmt(ctrl["band_hi"]), fmt_p(ctrl["p_FL"]), fmt_p(ctrl["p_rot"]), "negative" if ctrl["rho_p"] < 0 else "positive",
            "opposite to" if ctrl["rho_p"] < 0 else "as", ", ".join("%s %s" % (s, fmt(decomp[CTRL][s]["r"])) for s in SEAS3)))
    if ctrl_detected and ctrl["rho_p"] < 0:
        wording["positive control theta_Q (P3 blocks)"] += (" As for Family 1, a control detected with the sign opposite to the expectation does not "
                                                            "confirm that f_D marks quick-responding catchments; whether it makes Family 3 informative is an "
                                                            "author decision.")
    review_status = {}
    for resp in RESP_ORDER:
        r = f3[resp]
        if not r["tested"]:
            review_status[resp] = "descriptive only (%s)" % r["outcome"]
        elif r["lambda_nonpositive"]:
            review_status[resp] = "uninformative (reliability ratio %s, at most 0; bootstrap variance %s times the between-block variance)" % (
                fmt(r["lambda_rel"], 3), fmt(r["noise_to_signal"]))
        elif not informative(r):
            review_status[resp] = "uninformative (attenuated MDE %s, 1 or more)" % fmt(r["mde_att_a05"], 3)
        elif r["detected"]:
            review_status[resp] = "%s under the pre-registered rule; rotation q %s; substantive sensitivity changes: %s" % (
                "material" if r["material"] else "detected but small", fmt(r["q_rot"], 3), ", ".join(reading[resp]["substantive"]) or "none")
        else:
            review_status[resp] = "not detectable; attenuated MDE %s; substantive sensitivity changes: %s" % (
                fmt(r["mde_att_a05"], 3), ", ".join(reading[resp]["substantive"]) or "none")
    review_status["theta_Q"] = ("detected under the two-sided rule with the sign opposite to the pre-registered expectation (as in v1)" if
                                (ctrl_detected and ctrl["rho_p"] < 0) else ctrl["outcome"])
    log("review status %s" % review_status)
    if fam_rows[4] and fam_rows[4][0]["tested"]:
        for r in fam_rows[4]:
            wording["Family 4 f_dry %s" % r["response"]] = "Exploratory: partial Spearman rho = %s, q = %s, rotation p = %s, outcome %s." % (
                fmt(r["rho_p"]), fmt_p(r["q_BH"]), fmt_p(r["p_rot"]), r["outcome"])
    else:
        wording["Family 4 f_dry"] = ("Not tested: f_dry fails the testability gate on the blocks of the amplification-factor analysis (%d of %d blocks at a "
                                     "share of 0.05 or more, variance inflation factor %s); Family 4 is empty." % (gate["f_dry"]["n_ge"], des0.n,
                                                                                                                  fmt(gate["f_dry"]["vif"])))
    for k_, v in wording.items():
        assert "\u2013" not in v and "\u2014" not in v and "Turkey" not in v and "--" not in v, k_
        assert not re.search(r"\bP3\b", v), "wording %s names the pipeline stage P3 (the paper's P3 is a station pairing)" % k_
        log("wording %s: %s" % (k_, v))

    # ---------------------------------------------------------------------------------------------- write v2 = v1 rows unchanged + P3 rows
    T3 = pd.DataFrame(rows)
    lead = ["row_type", "analysis", "stage", "config_id", "mouth_set", "pair", "level", "sample", "family", "covariate", "response", "response_label",
            "sensitivity", "sea", "strata", "n_blocks", "k_controls", "rho_p", "delta_R2", "R2_reduced", "R2_full", "tested", "p_FL", "q_BH", "bh_flag",
            "bh_threshold", "p_rot", "n_rot", "q_rot", "fisher_lo", "fisher_hi", "band_lo", "band_hi", "band_excludes_0", "n_boot", "n_boot_dropped",
            "lambda_rel", "mde_a05", "mde_a025", "mde_att_a05", "mde_att_a025", "r_crit_a05", "r_crit_a025", "detected", "material", "detected_q_rot",
            "outcome"]
    cols3 = [c for c in lead if c in T3.columns] + [c for c in T3.columns if c not in lead]
    T3 = T3[cols3]
    t3text = T3.to_csv(index=False, float_format="%.10g", lineterminator="\n")
    T3s = pd.read_csv(io.StringIO(t3text), dtype=str, keep_default_na=False)
    cols_v2 = list(v1.columns) + [c for c in T3s.columns if c not in v1.columns]
    V2 = pd.concat([v1.reindex(columns=cols_v2, fill_value=""), T3s.reindex(columns=cols_v2, fill_value="")], ignore_index=True)
    text = V2.to_csv(index=False, lineterminator="\n")
    assert "\u2013" not in text and "\u2014" not in text
    back = pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)
    same_v1 = bool(back.iloc[:len(v1)][list(v1.columns)].equals(v1)) and bool((back.iloc[:len(v1)][[c for c in cols_v2 if c not in v1.columns]] == "").all().all())
    if not chk("v2 holds the %d rows of v1 unchanged in every v1 column (read back as text) and empty in the new columns" % len(v1), same_v1):
        log("STOPPED: a gate failed (nothing written)")
        return 1
    data = text.encode("utf-8")
    sha_out = hashlib.sha256(data).hexdigest()
    if args.meta_r2:
        with open(OUT, "rb") as f:
            same_bytes = f.read() == data
        if not chk("meta r2 mode: the recomputed table text equals %s byte for byte (the table is not written)" % OUT, same_bytes,
                   "SHA-256 recomputed %s, file %s" % (sha_out[:16], OUT_SHA256[:16])):
            log("STOPPED: a gate failed (nothing written)")
            return 1
    else:
        with open(out, "xb") as f:
            f.write(data)
    mods = {m: dict(path=p.replace("\\", "/"), sha256=sha256_file(p)) for m, p in (
        ("script 110 (imported read only)", T110_PATH), ("p2lib.jrp (imported read only)", J.__file__), ("p2lib.inference (via script 110)", T110.I.__file__),
        ("p2_config", C.__file__), ("script", os.path.abspath(__file__)))}
    meta = dict(
        created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, version=VERSION, design_note=DESIGN_NOTE, table=out, sha256=sha_out,
        n_rows=int(len(V2)), n_rows_v1=int(len(v1)), n_rows_p3=int(len(T3)),
        row_types_p3={k_: int(v) for k_, v in T3.row_type.value_counts().items()},
        status=("P3 extension (H6b) of the PROPOSED soil design (D22 to D26 not yet accepted or amended by the author). Section 12.7 was fixed on "
                "26 September 2026 before any P3 result existed; the P3 amplification factors were then read in Figures 8 to 11 and the Table 4 "
                "attempt of 26 September 2026 (11:11 to 11:12) before this script ran, but no soil statistic on a P3 response existed before this run. "
                "The review diagnostics (Fisher-z interval, attenuation, rotation BH, decomposition, within-sea models, substantive reading) were "
                "defined by script 113 after the P2 soil results were read and before any P3 soil statistic. Tests run before spec r12 (--before-r12)."),
        v1_rows=dict(path=ANALYSIS_V1, sha256=sha_v1, rule="rows of v1 unchanged in every v1 column (checked by reading back as text); new columns empty"),
        r12=dict(path=R12, state=r12_state, run_before_r12=bool(r12_state == "absent")),
        frozen_covariates=dict(path=COV_TABLE, sha256=sha_cov),
        inputs=dict(jrp=dict(path=JRP, sha256=sha_jrp, meta=JRP_META, meta_sha256=sha256_file(JRP_META), driver=jmeta.get("script"),
                             driver_version=jmeta.get("version"), created=jmeta.get("created")),
                    master=dict(path=MASTER, sha256=sha256_file(MASTER)), mouth=dict(path=MOUTH, sha256=sha256_file(MOUTH)),
                    p3_bootstrap_chunks=p3files, p2_bootstrap_chunks=[dict(path=b["path"], sha256=b["sha256"]) for b in p2files]),
        modules=mods,
        design=dict(responses="rows config S00, pair %s, level %s, sample %s of %s: ln A_null (Family 3 headline) and ln A_season" % (PAIR, LEVEL, SAMPLE, JRP),
                    drop_rule="mouths with extrapolation_flag 1 or a missing or non-positive A dropped before all block means (4.6)",
                    block_quantities="unweighted means over the remaining set A mouths of each P2 block: responses, covariates, ln upland (control), "
                                     "coastline position (rotation order)",
                    block_rule="at least %d blocks outside the Marmara and at least %d per sea" % (MIN_BLOCKS_TOTAL, MIN_BLOCKS_SEA),
                    controls="sea indicators (Black Sea the reference) and rank of the block mean ln(upland_km2)",
                    statistic="partial Spearman rho_p (average ranks); Delta R2 on the rank scale",
                    permutation="Freedman-Lane residual permutation within sea, B = %s, two-sided, p = (1 + #{|rho_b| >= |rho_obs|}) / (B + 1)" % sep(B_PERM),
                    rotation="exact coastline rotation within each sea with a common reversal or none",
                    band="90 % percentile band of rho_p over the P3 water-year bootstrap (1,000 replicates of driver 80, T_AND,null fixed at its observed "
                         "median), block means of ln A_b over the remaining mouths, soil and controls fixed; control band over the P2 S00 bootstrap",
                    families={"3": "confirmatory H6b: f_D x (ln A_null, ln A_season), BH q = 0.10",
                              "4": "exploratory: f_dry x the same, BH q = 0.10; empty when f_dry fails the testability gate on the P3 blocks"},
                    decision=dict(detected="q_BH <= 0.10 AND band excludes 0 AND p_rot <= 0.10", material="detected AND Delta R2 >= 0.05",
                                  control="positive control on the P3 block set detected when p_FL <= 0.10 and the band excludes 0"),
                    sensitivities={SENS[t][0]: SENS[t][1] for t in SENS},
                    seeds="numpy SeedSequence(%d, spawn_key=(covariate code, response code, configuration code)); codes %s, responses %s, control %d, "
                          "configurations %s" % (SEED_ENTROPY, COV_CODE, {k_: v["code"] for k_, v in RESP3.items()}, CTRL_CODE, CFG_CODE),
                    calibration="not rerun for P3 (12.7 lists no calibration); script 110 found the within-sea permutation liberal under along-coast "
                                "AR(1) (size 0.089 at 0.05 for a coefficient of 0.3 on the 39-block design), so the rotation p carries the spatial check"),
        drop=dict(n_set_a=59, n_dropped=int((~dm.keep).sum()), n_flagged=int(flag.sum()), n_missing_A=int((miss & ~flag).sum()), n_remaining=int(len(dk)),
                  dropped=[dict(hyriv=int(r.hyriv), river_basin_name=(r.river_basin_name if isinstance(r.river_basin_name, str) else ""), sea=r.sea,
                                block=int(r.block), lon_mouth=round(float(r.lon), 4), upland_km2=round(float(r.upland_master), 1), reason=r.drop_reason)
                           for r in dm[~dm.keep].itertuples()],
                  blocks_dropped_entirely=[int(b) for b in dropped_blocks], blocks_with_a_drop=drop_detail, geography=drop_geo),
        block_rule=dict(met=rule_ok, n_outside_marmara=n_tot, per_sea=n_sea, per_sea_before_drop=n_sea_all,
                        marmara_blocks_remaining=int((B_all.sea == "Marmara").sum())),
        testability_gate={k_: dict(v, testable=bool(v["testable"])) for k_, v in gate.items()},
        positive_control=dict(detected=ctrl_detected, rho_p=ctrl["rho_p"], p_FL=ctrl["p_FL"], p_rot=ctrl["p_rot"], band=[ctrl["band_lo"], ctrl["band_hi"]],
                              fisher=[ctrl["fisher_lo"], ctrl["fisher_hi"]], lambda_rel=ctrl["lambda_rel"], outcome=ctrl["outcome"]),
        family3={r["response"]: dict(rho_p=r["rho_p"], delta_R2=r["delta_R2"], p_FL=r.get("p_FL"), q_BH=r.get("q_BH"), p_rot=r.get("p_rot"),
                                     q_rot=r.get("q_rot"), band=[r["band_lo"], r["band_hi"]], n_boot=r["n_boot"], fisher=[r["fisher_lo"], r["fisher_hi"]],
                                     lambda_rel=r["lambda_rel"], mde_a05=r["mde_a05"], mde_att_a05=r["mde_att_a05"], detected=r.get("detected"),
                                     material=r.get("material"), outcome=r["outcome"]) for r in fam_rows[3]},
        family4=("empty: f_dry failed the testability gate on the P3 blocks" if not (fam_rows[4] and fam_rows[4][0]["tested"]) else
                 {r["response"]: dict(rho_p=r["rho_p"], p_FL=r["p_FL"], q_BH=r["q_BH"], p_rot=r["p_rot"], outcome=r["outcome"]) for r in fam_rows[4]}),
        family4_descriptive={r["response"]: dict(rho_p=r["rho_p"], band=[r["band_lo"], r["band_hi"]]) for r in fam_rows[4]},
        decomposition=decomp, within_sea=within,
        sensitivities={SENS[t][0]: {resp: dict(rho_p=v.get("rho_p"), p_FL=v.get("p_FL"), p_rot=v.get("p_rot"), q_BH=v.get("q_BH"), n=v.get("n_blocks"),
                                               meets_block_rule=v.get("meets_block_rule"), changes_reading=v.get("changes_reading"),
                                               substantive_change=v.get("substantive_change")) for resp, v in sens_out[t].items()} for t in sens_out},
        r3=n_r3, reading=reading, review_status=review_status,
        power=dict(n=des0.n, k=des0.k, mde_a05=T110.mde(des0.n, des0.k, 0.05), mde_a025=T110.mde(des0.n, des0.k, 0.025),
                   r_crit_a05=T110.r_crit(des0.n, des0.k, 0.05), r_crit_a025=T110.r_crit(des0.n, des0.k, 0.025)),
        wording=wording, wording_rule="templates of design note 12.6 with the review rules of script 113: 'uninformative' when the reliability ratio of "
                                      "the block responses is 0 or less (bootstrap variance at least the between-block variance, so that no attenuated MDE "
                                      "exists) or when the attenuated MDE is 1 or more; 'not detectable' otherwise when not detected, with the Fisher-z "
                                      "interval and the MDE; never 'no effect'; the soil share marks a catchment type; the wording avoids the pipeline "
                                      "stage name 'P3', which in the paper names the station pairing of spec 2.4; the author writes the text; Table 4 and "
                                      "Figure 10 are unchanged",
        label=dict(f_D=LABEL_FD, note="label of the review of 26 September 2026 (script 113); class D and the lookup unchanged"),
        checks=checks, runtime_s=None, python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__)
    if args.meta_r2:
        old = json.load(open(meta_v2_path, encoding="utf-8"))
        new_rt = json.loads(json.dumps(json_safe(meta), ensure_ascii=False))
        num_diff = [p for k_ in META_NUMERIC_KEYS for p in diff_paths(old.get(k_), new_rt.get(k_), k_)]
        drop_counts = ("n_set_a", "n_dropped", "n_flagged", "n_missing_A", "n_remaining", "blocks_dropped_entirely")
        num_diff += ["drop." + k_ for k_ in drop_counts if old["drop"].get(k_) != new_rt["drop"].get(k_)]
        num_diff += ["drop.dropped.%d.%s" % (i, k_) for i, (a_, b_) in enumerate(zip(old["drop"]["dropped"], new_rt["drop"]["dropped"]))
                     for k_ in a_ if a_[k_] != b_.get(k_)]
        if not chk("meta r2 mode: every result field of the v2 meta is unchanged (%s, drop counts and dropped mouths)" % ", ".join(META_NUMERIC_KEYS),
                   not num_diff and old["sha256"] == sha_out, "differences %s" % num_diff[:8]):
            log("STOPPED: a gate failed (nothing written)")
            return 1
        meta["checks"] = checks
        text_diff = [p for p in diff_paths(old, json.loads(json.dumps(json_safe(meta), ensure_ascii=False)))
                     if not p.startswith(("created", "runtime_s", "checks", "modules.script"))]
        sha_v1s = sha256_file(SCRIPT_V1) if os.path.exists(SCRIPT_V1) else None
        meta["review_r2"] = dict(
            created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, script_version=VERSION,
            reason="review of 26 September 2026 of the outputs of script 112 v1 (text items only): 'B = 9999' without a separator; the wording of "
                   "ln A_null said 'no correlation can be detected' and then \"not 'not detectable'\"; the wording rule named only the attenuated MDE "
                   "although ln A_null was labelled uninformative for a reliability ratio of 0 or less; review status strings with a hyphen for "
                   "negatives; the stage name 'P3' in the wording, where the paper uses P3 for the station pairing; the geography of the drop "
                   "was not recorded (a report sentence had placed the dropped Black Sea blocks in the east)",
            table=dict(path=OUT, sha256=sha_out, unchanged=True, check="the table text recomputed by v1.1 equals the file byte for byte; the table "
                                                                     "was not written"),
            meta_v2=dict(path=meta_v2_path, sha256=sha256_file(meta_v2_path), kept=True,
                         check="every result field (%s, drop counts, dropped mouths) equals the v2 meta" % ", ".join(META_NUMERIC_KEYS)),
            script_v1=dict(path=SCRIPT_V1, sha256=sha_v1s, equals_meta_v2_record=bool(sha_v1s == old["modules"]["script"]["sha256"])),
            changed_or_added_fields=text_diff,
            note="this file supersedes tables/p2_soil_analysis_v2_meta.json for the text fields listed in changed_or_added_fields and adds the "
                 "drop geography; every number is unchanged; the original meta is kept")
        assert meta["review_r2"]["script_v1"]["equals_meta_v2_record"], "code/_prev copy of v1 differs from the script hash of the v2 meta"
    meta["runtime_s"] = round(time.time() - t0, 1)
    mtext = json.dumps(json_safe(meta), indent=1, ensure_ascii=False)
    assert "\u2013" not in mtext and "\u2014" not in mtext
    mpath = meta_r2_path if args.meta_r2 else out.replace(".csv", "_meta.json")
    with open(mpath, "x", encoding="utf-8") as f:
        f.write(mtext)
    if args.meta_r2:
        log("meta r2 written %s (table %s unchanged, SHA-256 %s; changed or added fields: %s)" % (mpath, OUT, sha_out, meta["review_r2"]["changed_or_added_fields"]))
    else:
        log("written %s (%d rows: %d of v1 unchanged plus %d P3 rows; SHA-256 %s) and meta" % (out, len(V2), len(v1), len(T3), sha_out))
    log("=== done in %.1f s" % (time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
