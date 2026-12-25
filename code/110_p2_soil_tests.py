"""110_p2_soil_tests.py  this study (compound flood drivers at the river mouths of Türkiye), soil covariate step 2: the pre-registered tests
of RQ6, hypothesis H6a (catchment soil against the between-block differences of dependence and centroid lag, beyond sea and upland area).

Version
  v1 (26 September 2026). Implements review/soil_covariate_design_2026-09-25.md, sections 12.4 (collinearity, testability gate), 12.5
  (statistics), 12.6 (decision rule and wording) and product 4 of 12.8. All defaults are the PROPOSED D22 to D24 of the note.

Frozen covariates
  Reads ONLY the covariate table tables/p2_catchment_soil_v1.csv of script 109 and refuses any file whose SHA-256 differs from
  FROZEN_SHA256 below (recorded when script 109 ran on 26 September 2026). When the spec revision r12 exists, the hash must also be
  written in it; before r12 exists the run needs --before-r12 and the meta records that the tests ran before r12 was written.

Design (12.5)
  Unit: the spatial blocks of set A, configuration S00 (column block of the P2 mouth table): 43 blocks, 39 outside the Marmara (primary).
  Responses (block means over the mouths of the block, S00 rows): y1 mean ln E (E = (N_J + 0.5) / (N1_mean + 0.5)), y2 mean ln E_storm
  (N3), y3 mean tau_adj_lc, y4 mean lc_unrounded (gate: equals lc_block of the lag table to 1e-9). Controls: sea indicators (Black Sea
  the reference) and rank of the block mean ln(upland_km2) of the master table (gate: equals log_area_block of the lag table to 1e-9).
  Statistic: partial Spearman rho_p = corr(e_y, e_s), e the least-squares residuals of the ranks (average ranks over the analysed blocks)
  on Z = [1, sea indicators, rank(a)]; Delta R2 = R2(rank y on Z and rank s) - R2(rank y on Z) = rho_p^2 (1 - R2(rank y on Z)).
  Primary p: Freedman-Lane residual permutation within sea (y_b = f + P_b e, P_b within each sea), B = 9,999, two-sided,
  p = [1 + #{|rho_b| >= |rho_obs|}] / (B + 1); numpy SeedSequence(20260925) with spawn_key (covariate, response, configuration).
  Families (BH at q = 0.10, p2lib.inference.bh_fdr; BH-adjusted q written beside the flag): Family 1 confirmatory f_D x (y1 to y4);
  Family 2 exploratory f_dry x (y1 to y4), empty when f_dry fails the testability gate (at least 8 of the analysed blocks with a
  share of 0.05 or more and a variance inflation factor at most 5).
  Robustness: exact coastline rotation of the reduced-model residuals within each sea (blocks ordered by driver 79 coast_position; all
  cyclic shifts in every sea, with a common reversal or none; identity included; p_rot = #{|rho| >= |rho_obs|} / arrangements); 90 %
  band of rho_p over the cached S00 water-year bootstrap replicates (1,000 for y1 and y2 with the null means fixed; the first 199, the
  full-depth replicates, for y3 and y4); reliability ratio lambda_y = 1 - mean over blocks of the bootstrap variance of the block
  response / variance over blocks of the observed block response.
  Positive control: f_D against the block mean of theta_Q (same statistic, test, rotation and band; 1,000 replicates).
  Power: MDE = tanh[(z_(1-alpha/2) + z_0.80) / sqrt(n - 3 - k)] at alpha 0.05 and 0.025, attenuated MDE / sqrt(lambda_y); critical
  |rho_p| from the t distribution with n - 2 - k degrees of freedom.
  Calibration (response free): size of the Freedman-Lane and rotation tests at 0.05 under Gaussian AR(1) responses along the coastline
  order within each sea (coefficients 0, 0.3, 0.6; 2,000 series each; B = 999 inside), soil and controls at their observed values.
  Sensitivities R1 to R8 (f_D, one factor at a time; rho_p, Freedman-Lane p and p_rot, no band): R1 Marmara as a fourth stratum; R2
  set B, configuration S35 (rerun 1 rows, B_boot 1,000), its own blocks, Marmara excluded; R3 mouths of at least 1,000 km2 only; R4
  f_shallow in place of f_D; R5 uncleaned DSMW classes; R6 reach-midpoint sampling; R7 rank of the block mean catchment slope added to
  Z; R8 configurations S01 (MERRA-2, W2) and S02 (ERA5, W2).
  Decision (12.6): detected = q_BH <= 0.10 in its family AND the 90 % band excludes 0 AND p_rot <= 0.10; material = detected AND
  Delta R2 >= 0.05. A positive control that is not detected (Freedman-Lane p above 0.10 or a band including 0) makes the dependence
  tests of Family 1 "uninformative about soil control of the modelled discharge".

Inputs (read only)
  tables/p2_catchment_soil_v1.csv (frozen, SHA-256 checked), tables/p2_outlets_master_v4.csv, tables/p2_dependence_mouth_v1.csv,
  tables/p2_dependence_lag_v1.csv, cache/p2_p2_S00_BOOT_chunk000 to chunk009 (water-year bootstrap replicates of driver 79; the packed
  column layout is read from the SCALARS tuple of code/p2lib/events.py by parsing, without importing that module).
Outputs (never overwritten)
  tables/p2_soil_analysis_v1.csv with _meta.json   one table with a row_type column: gate, block, collinearity, control, test,
                                                   sensitivity, calibration rows
  logs/110_p2_soil_tests.log
Usage (from <P2_ROOT>, OMP, OpenBLAS and MKL threads 1)
  python -B code/110_p2_soil_tests.py --before-r12 [--scratch]
  Exit codes: 0 done; 1 a gate or check failed; 2 refused (wrong covariate file, r12 missing without --before-r12, output exists).

Needs Python 3.14, numpy, pandas, scipy; p2_config, p2lib.inference (bh_fdr, imported read only). Created 26 September 2026.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
import os
import sys

sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import ast             # noqa: E402
import json            # noqa: E402
import glob            # noqa: E402
import time            # noqa: E402
import hashlib         # noqa: E402
import argparse        # noqa: E402
import itertools       # noqa: E402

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
from p2lib import inference as I       # noqa: E402

SCRIPT = "code/110_p2_soil_tests.py"
VERSION = "v1 (26 September 2026)"
DESIGN_NOTE = "review/soil_covariate_design_2026-09-25.md"

# ------------------------------------------------------------------------------------------------ configuration (all settings live here)
COV_TABLE = C.TABLES + "/p2_catchment_soil_v1.csv"
FROZEN_SHA256 = "a21b683dda36ece1fea8184318979628c6605062da742e0e2126212123ca90d1"     # script 109, 26 September 2026
R12 = C.P2 + "/design_spec_paper2_2026-09-11_r12.md"
MASTER = C.TABLES + "/p2_outlets_master_v4.csv"
MOUTH = C.TABLES + "/p2_dependence_mouth_v1.csv"
LAG = C.TABLES + "/p2_dependence_lag_v1.csv"
BOOT_GLOB = C.CACHE + "/p2_p2_S00_BOOT_chunk%03d_*_v1.npz"
N_CHUNKS = 10
EVENTS_PY = CODE_DIR + "/p2lib/events.py"
OUT = C.TABLES + "/p2_soil_analysis_v1.csv"
LOGFILE = C.LOGS + "/110_p2_soil_tests.log"

PRIMARY_CFG = "S00"
SEAS3 = ("Black Sea", "Aegean", "Mediterranean")          # Black Sea is the reference level of the sea indicators
SEAS4 = ("Black Sea", "Aegean", "Mediterranean", "Marmara")
B_PERM = 9999
B_CAL = 999
N_CAL = 2000
PHI_CAL = (0.0, 0.3, 0.6)
SEED_ENTROPY = 20260925
ALPHA_FDR = 0.10
ALPHA_ROT = 0.10
ALPHA_CONTROL = 0.10
MATERIAL_DR2 = 0.05
BAND_LEVEL = 0.90
GATE_MIN_BLOCKS = 8
GATE_SHARE = 0.05
GATE_VIF_MAX = 5.0
B_SEC = 199                                                # full-depth bootstrap replicates (lever p2_secondary_b199)
LIBERAL_SIZE = 0.075
POWER = 0.80
R3_MIN_KM2 = 1000.0

RESPONSES = {  # key: (mouth-table column or rule, label, bootstrap source, replicate count)
    "logE": dict(label="log E (N1)", code=1, reps=1000),
    "logE_storm": dict(label="log E_storm (N3)", code=2, reps=1000),
    "tau_adj_lc": dict(label="adjusted Kendall tau at l_c", code=3, reps=B_SEC),
    "lc": dict(label="centroid lag l_c (lc_unrounded)", code=4, reps=B_SEC),
    "theta_Q": dict(label="discharge extremal index theta_Q (positive control)", code=5, reps=1000),
}
MAIN_RESPONSES = ("logE", "logE_storm", "tau_adj_lc", "lc")
COV_CODE = {"f_D": 1, "f_dry": 2, "f_shallow": 3, "f_D_uncleaned": 4, "f_D_reach": 5}
CFG_CODE = {"primary": 0, "R1": 1, "R2": 2, "R3": 3, "R4": 4, "R5": 5, "R6": 6, "R7": 7, "R8_S01": 8, "R8_S02": 9}
SENS = {
    "R1": "Marmara added as a fourth stratum (43 blocks; rotation includes the Marmara blocks, ordered west to east)",
    "R2": "set B, configuration S35 (rerun 1 rows, B_boot 1,000), its own block column; Marmara excluded",
    "R3": "only mouths of at least 1,000 km2 (DSMW legibility limit) before the block means; Marmara excluded",
    "R4": "f_shallow (Lithosols, Rendzinas, Rankers, rock debris) in place of f_D",
    "R5": "uncleaned DSMW classes (f_D_uncleaned)",
    "R6": "reach-midpoint sampling (f_D_reach)",
    "R7": "terrain: rank of the block mean GEBCO catchment slope added to Z (k = 4)",
    "R8_S01": "member S01 (MERRA-2, W2)",
    "R8_S02": "member S02 (ERA5, W2)",
}
WORDING = {
    "material": ("Within seas and at equal upland area, blocks with a larger high-runoff soil share had {dirn} {resp} (partial Spearman "
                 "rho = {rho}, 90 % band {lo} to {hi}, q = {q}). The soil share marks a catchment type; the association is not a soil mechanism."),
    "detected_small": ("Within seas and at equal upland area, the association of the high-runoff soil share with {resp} was detectable but "
                       "small (partial Spearman rho = {rho}, 90 % band {lo} to {hi}, q = {q}; rank R2 gain {dr2})."),
    "not_detectable": ("No association of the high-runoff soil share with {resp} was detectable with {n} blocks (partial Spearman rho = "
                       "{rho}; minimum detectable effect about {mde} at 80 % power)."),
    "uninformative": ("The soil tests on dependence are uninformative about soil control of the modelled discharge (the positive control "
                      "on theta_Q was not detected)."),
}


# ------------------------------------------------------------------------------------------------ helpers
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def json_safe(o):
    if isinstance(o, dict):
        return {str(k): json_safe(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [json_safe(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.ndarray):
        return json_safe(o.tolist())
    return o


def coast_position(sea, lon, lat):
    """Coastline order of driver 79 (code/79_p2_run_dependence.py, coast_position): Black Sea east to west, Aegean north to south,
    Mediterranean west to east, Marmara west to east."""
    rank = {"Black Sea": 0, "Aegean": 1, "Mediterranean": 2, "Marmara": 3}.get(sea, 4)
    within = -lon if sea == "Black Sea" else (-lat if sea == "Aegean" else lon)
    return rank * 1000.0 + within


def rng_for(cov, resp, cfg):
    return np.random.default_rng(np.random.SeedSequence(SEED_ENTROPY, spawn_key=(COV_CODE.get(cov, 0), RESPONSES[resp]["code"] if resp in RESPONSES else 0,
                                                                             CFG_CODE.get(cfg, 0))))


def bh_q(p):
    """Benjamini-Hochberg adjusted p (q) of the finite entries."""
    p = np.asarray(p, float)
    q = np.full(p.size, np.nan)
    ok = np.isfinite(p)
    ps = p[ok]
    m = ps.size
    if m == 0:
        return q
    o = np.argsort(ps)
    adj = ps[o] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.minimum(adj, 1.0)
    q[ok] = out
    return q


def mde(n, k, alpha, power=POWER):
    d = n - 3 - k
    if d <= 0:
        return np.nan
    return float(np.tanh((stats.norm.ppf(1 - alpha / 2) + stats.norm.ppf(power)) / np.sqrt(d)))


def r_crit(n, k, alpha):
    df = n - 2 - k
    if df <= 0:
        return np.nan
    t = stats.t.ppf(1 - alpha / 2, df)
    return float(t / np.sqrt(t * t + df))


class Design:
    """Controls, residual projector and permutation machinery for one set of analysed blocks."""

    def __init__(self, sea, log_area, coast_pos, strata, extra=None):
        self.sea = np.asarray(sea)
        self.n = len(self.sea)
        self.strata = tuple(s for s in strata if (self.sea == s).any())
        cols = [np.ones(self.n)]
        for s in self.strata[1:]:
            cols.append((self.sea == s).astype(float))
        cols.append(stats.rankdata(log_area))
        for x in (extra or []):
            cols.append(stats.rankdata(x))
        self.Z = np.column_stack(cols)
        self.k = self.Z.shape[1] - 1
        self.Q, _ = np.linalg.qr(self.Z)
        self.groups = [np.flatnonzero(self.sea == s) for s in self.strata]
        order = np.argsort(np.asarray(coast_pos), kind="stable")
        self.coast_groups = [order[np.isin(order, g)] for g in self.groups]      # block indices in coastline order, per sea

    def resid(self, v):
        v = np.asarray(v, float)
        return v - self.Q @ (self.Q.T @ v)

    def rho_rows(self, V, e_s):
        """rho of each row of V (values on the rank scale whose residuals are taken) with the covariate residual e_s."""
        V = np.atleast_2d(V)
        num = V @ e_s
        hv = V @ self.Q
        ss = (V * V).sum(1) - (hv * hv).sum(1)
        return num / (np.sqrt(np.maximum(ss, 0)) * np.sqrt(e_s @ e_s))

    def perm_index(self, rng, B):
        idx = np.tile(np.arange(self.n), (B, 1))
        for g in self.groups:
            if len(g) > 1:
                P = np.argsort(rng.random((B, len(g))), axis=1)
                idx[:, g] = g[P]
        return idx

    def rotation_index(self):
        gs = self.coast_groups
        rows = []
        for rev in (0, 1):
            for shifts in itertools.product(*[range(len(g)) for g in gs]):
                idx = np.arange(self.n)
                for g, s in zip(gs, shifts):
                    n_ = len(g)
                    m = np.arange(n_)
                    src = (m + s) % n_
                    if rev:
                        src = n_ - 1 - src
                    idx[g] = g[src]
                rows.append(idx)
        return np.array(rows)


def partial_spearman(des, y, s):
    ry = stats.rankdata(y)
    rs = stats.rankdata(s)
    e_y = des.resid(ry)
    e_s = des.resid(rs)
    if e_s @ e_s <= 1e-12 or e_y @ e_y <= 1e-12:
        return None
    rho = float(e_y @ e_s / np.sqrt((e_y @ e_y) * (e_s @ e_s)))
    sst = float(((ry - ry.mean()) ** 2).sum())
    r2_red = 1 - float(e_y @ e_y) / sst
    X = np.column_stack([des.Z, rs])
    bfull, *_ = np.linalg.lstsq(X, ry, rcond=None)
    rf = ry - X @ bfull
    r2_full = 1 - float(rf @ rf) / sst
    dr2 = r2_full - r2_red
    assert abs(dr2 - rho * rho * (1 - r2_red)) < 1e-9, "Delta R2 identity"
    return dict(rho=rho, e_y=e_y, e_s=e_s, ry=ry, rs=rs, r2_red=r2_red, r2_full=r2_full, dr2=dr2)


def fl_test(des, ps, rng, B):
    idx = des.perm_index(rng, B)
    V = ps["e_y"][idx]
    rb = des.rho_rows(V, ps["e_s"])
    return float((1 + (np.abs(rb) >= abs(ps["rho"]) - 1e-12).sum()) / (B + 1)), rb


def rot_test(des, ps, idx=None):
    idx = des.rotation_index() if idx is None else idx
    V = ps["e_y"][idx]
    rr = des.rho_rows(V, ps["e_s"])
    assert abs(rr[0] - ps["rho"]) < 1e-10, "identity arrangement must reproduce rho"
    return float((np.abs(rr) >= abs(ps["rho"]) - 1e-12).sum() / len(rr)), int(len(rr))


def band_rho(des, Yb, rs, level=BAND_LEVEL):
    """rho_p in each bootstrap replicate: Yb (replicates x analysed blocks) of block responses; replicates with a missing block dropped."""
    ok = np.isfinite(Yb).all(1)
    Yk = Yb[ok]
    if Yk.shape[0] == 0:
        return np.nan, np.nan, 0, int((~ok).sum()), np.array([])
    R = np.apply_along_axis(stats.rankdata, 1, Yk)
    e_s = des.resid(rs)
    rb = des.rho_rows(R, e_s)
    lo, hi = I._percentiles(rb, level)
    return lo, hi, int(ok.sum()), int((~ok).sum()), rb


def reliability(Yb, y_obs):
    ok = np.isfinite(Yb).all(1)
    Yk = Yb[ok]
    if Yk.shape[0] < 2:
        return np.nan
    vb = Yk.var(axis=0, ddof=1).mean()
    vo = np.var(y_obs, ddof=1)
    return float(1 - vb / vo) if vo > 0 else np.nan


class Refused(Exception):
    pass


# ------------------------------------------------------------------------------------------------ data
def parse_scalars():
    tree = ast.parse(open(EVENTS_PY, encoding="utf-8").read())
    for n in tree.body:
        if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "SCALARS":
            return list(ast.literal_eval(n.value))
    raise AssertionError("SCALARS not found in %s" % EVENTS_PY)


def load_boot(log, n_mouths):
    sc = parse_scalars()
    width = len(sc) + 3 * (10 - (-3) + 1) + 4 * 3 + 12 + 43
    files, datas, deps = [], [], []
    b_next = 0
    for k in range(N_CHUNKS):
        fs = sorted(glob.glob(BOOT_GLOB % k))
        assert len(fs) == 1, "chunk %d: %s" % (k, fs)
        z = np.load(fs[0])
        assert int(z["b0"]) == b_next, "chunks not contiguous at %s" % fs[0]
        b_next = int(z["b1"])
        d = z["data"]
        assert d.shape[1] == n_mouths and d.shape[2] == width, "chunk layout %s, expected (*, %d, %d)" % (d.shape, n_mouths, width)
        datas.append(d)
        deps.append(z["depth"])
        files.append(dict(path=fs[0].replace("\\", "/"), sha256=sha256_file(fs[0]), b0=int(z["b0"]), b1=int(z["b1"]),
                          config_int=int(z["config_int"]), kind_code=int(z["kind_code"]), spec_hash=str(z["spec_hash"])))
    D = np.concatenate(datas)
    dep = np.concatenate(deps)
    ix = {c: j for j, c in enumerate(sc)}
    log("bootstrap: %d replicates x %d mouths x %d columns from %d chunks; full depth in %d replicates" % (D.shape[0], D.shape[1], D.shape[2], len(files), int((dep == 1).sum())))
    return D, dep, ix, files


def mouth_frame(M, cfg, soil, master, rerun=None):
    d = M[M.config_id.astype(str) == cfg].copy()
    if rerun is not None:
        d = d[d.rerun == rerun]
    d = d.reset_index(drop=True)
    dr = d["dropped_reason"].fillna("").astype(str).str.strip()
    assert (dr == "").all(), "dropped mouths in %s: %s" % (cfg, list(d.hyriv[dr != ""]))
    ms = master.set_index("hyriv")
    so = soil.set_index("hyriv")
    d["upland_master"] = ms.loc[d.hyriv, "upland_km2"].to_numpy()
    assert np.allclose(d.upland_master, d.upland_km2, rtol=1e-9, atol=1e-6), "upland of %s differs from the master" % cfg
    d["lon"] = ms.loc[d.hyriv, "lon_mouth"].to_numpy()
    d["lat"] = ms.loc[d.hyriv, "lat_mouth"].to_numpy()
    for c in ("f_D", "f_dry", "f_shallow", "f_D_uncleaned", "f_D_reach", "slope_mean_deg", "c_d_shallow", "c_d_impeded", "c_dry",
              "c_other_soil", "c_lake", "c_non_soil"):
        d[c] = so.loc[d.hyriv, c].to_numpy()
    d["ln_up"] = np.log(d.upland_master)
    d["logE"] = np.log(d.E)
    d["logE_storm"] = np.log(d.E_storm)
    d["lc"] = d.lc_unrounded
    return d


def block_frame(d):
    rows = []
    for bl, g in d.groupby("block", sort=True):
        seas = g.sea.astype(str).unique()
        assert len(seas) == 1, "block %s spans seas %s" % (bl, seas)
        r = dict(block=int(bl), sea=seas[0], n_mouths=int(len(g)), hyriv_list=" ".join(str(h) for h in g.hyriv),
                 lon_block=float(g.lon.mean()), lat_block=float(g.lat.mean()), log_area_block=float(g.ln_up.mean()))
        r["coast_position"] = coast_position(r["sea"], r["lon_block"], r["lat_block"])
        for c in ("f_D", "f_dry", "f_shallow", "f_D_uncleaned", "f_D_reach", "slope_mean_deg", "c_d_shallow", "c_d_impeded", "c_dry",
                  "c_other_soil", "c_lake", "c_non_soil"):
            r[c] = float(g[c].mean())
        for c in MAIN_RESPONSES + ("theta_Q",):
            v = g[c].to_numpy(float)
            r["y_" + c] = float(np.nanmean(v)) if np.isfinite(v).any() else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def boot_blocks(d_s00, D, ix, blocks, resp, n1, n3):
    """Replicates x blocks of the block response from the bootstrap array D (replicates x mouths x columns), mouth order of d_s00."""
    bl = d_s00.block.to_numpy()
    if resp == "logE":
        V = np.log((D[:, :, ix["T"]] + 0.5) / (n1 + 0.5))
    elif resp == "logE_storm":
        V = np.log((D[:, :, ix["T"]] + 0.5) / (n3 + 0.5))
    elif resp == "tau_adj_lc":
        V = D[:B_SEC, :, ix["tau_adj_lc"]]
    elif resp == "lc":
        V = D[:B_SEC, :, ix["lc_unrounded"]]
    elif resp == "theta_Q":
        V = D[:, :, ix["theta_Q"]]
    out = np.full((V.shape[0], len(blocks)), np.nan)
    with np.errstate(invalid="ignore"):
        for j, b in enumerate(blocks):
            mk = bl == b
            sub = V[:, mk]
            cnt = np.isfinite(sub).sum(1)
            s = np.nansum(sub, axis=1)
            out[:, j] = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan)
    return out


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description="this study soil covariate step 2: pre-registered tests of H6a")
    ap.add_argument("--before-r12", action="store_true", help="allow the run before the spec revision r12 records the covariate hash")
    ap.add_argument("--scratch", action="store_true", help="write the outputs to <scratch>/soil_impl/ (test run)")
    ap.add_argument("--cal-series", type=int, default=N_CAL, help="calibration series per AR(1) coefficient (default 2,000)")
    args = ap.parse_args(argv)
    # frozen covariate file
    sha_cov = sha256_file(COV_TABLE)
    if sha_cov != FROZEN_SHA256:
        print("REFUSED: covariate table %s has SHA-256 %s, not the frozen %s" % (COV_TABLE, sha_cov, FROZEN_SHA256), file=sys.stderr)
        return 2
    r12_state = "absent"
    if os.path.exists(R12):
        txt = open(R12, encoding="utf-8").read()
        if FROZEN_SHA256 not in txt:
            print("REFUSED: %s exists but does not record the covariate hash %s" % (R12, FROZEN_SHA256), file=sys.stderr)
            return 2
        r12_state = "present, hash recorded"
    elif not args.before_r12:
        print("REFUSED: spec r12 (%s) is not written yet; run with --before-r12 to test before r12 (recorded in the meta)" % R12, file=sys.stderr)
        return 2
    if args.scratch:
        out = C.fresh(C.SCRATCH + "/soil_impl/p2_soil_analysis_v1.csv")
        logfile = C.SCRATCH + "/soil_impl/110_p2_soil_tests_scratch.log"
    else:
        out, logfile = OUT, LOGFILE
        if os.path.exists(out) or os.path.exists(out.replace(".csv", "_meta.json")):
            print("REFUSED: output exists (never overwritten): %s" % out, file=sys.stderr)
            return 2
    log = C.logger(logfile)
    t0 = time.time()
    log("=== %s %s%s; covariate table SHA-256 verified (%s); r12 %s" % (SCRIPT, VERSION, " (scratch)" if args.scratch else "", sha_cov[:16], r12_state))

    soil = pd.read_csv(COV_TABLE)
    master = pd.read_csv(MASTER)
    M = pd.read_csv(MOUTH, low_memory=False, dtype={"dropped_reason": str, "null_primary_kind": str, "null_storm_kind": str})
    L = pd.read_csv(LAG)
    rows = []
    checks = []

    def chk(name, ok, detail=""):
        checks.append(dict(check=name, ok=bool(ok), detail=str(detail)))
        log("check %-4s %s%s" % ("ok" if ok else "FAIL", name, (": " + str(detail)[:300]) if detail != "" else ""))
        rows.append(dict(row_type="gate", analysis="primary", config_id=PRIMARY_CFG, check=name, ok=int(bool(ok)), detail=str(detail)[:500]))
        return ok

    # ---------------------------------------------------------------------------------------------- primary blocks and gates
    d0 = mouth_frame(M, PRIMARY_CFG, soil, master)
    chk("S00 holds the 59 set A mouths of the master table", len(d0) == 59 and set(d0.hyriv) == set(master.hyriv[master.set_a_pre_g1 == 1]),
        "%d mouths" % len(d0))
    B0 = block_frame(d0)
    chk("43 blocks in set A (Black Sea 18, Aegean 8, Mediterranean 13, Marmara 4)", len(B0) == 43 and B0.sea.value_counts().to_dict() ==
        {"Black Sea": 18, "Mediterranean": 13, "Aegean": 8, "Marmara": 4}, B0.sea.value_counts().to_dict())
    lb = L[(L.config_id.astype(str) == PRIMARY_CFG) & (L.row_type == "block")].set_index("block")
    b0i = B0.set_index("block")
    dlc = np.abs(b0i.y_lc - lb.loc[b0i.index, "lc_block"])
    dla = np.abs(b0i.log_area_block - lb.loc[b0i.index, "log_area_block"])
    ok_lc = chk("y4 (block mean lc_unrounded) reproduces lc_block of the lag table to 1e-9", bool((dlc <= 1e-9).all()), "max %.3g" % dlc.max())
    ok_la = chk("block mean ln(upland_km2) of the master table reproduces log_area_block of the lag table to 1e-9", bool((dla <= 1e-9).all()),
                "max %.3g" % dla.max())
    D, dep, ix, bfiles = load_boot(log, len(d0))
    e_b = (D[:, :, ix["T"]] + 0.5) / (d0.N1_mean.to_numpy() + 0.5)
    t_lo = np.percentile(D[:B_SEC, :, ix["tau_adj_lc"]], 5, axis=0)
    th_lo = np.percentile(D[:, :, ix["theta_Q"]], 5, axis=0)
    ok_ord = chk("bootstrap mouth order equals the S00 rows of the mouth table (tau_adj_lc_lo and theta_Q_lo reproduced to 1e-9; E_lo to 1e-4)",
                 bool(np.max(np.abs(t_lo - d0.tau_adj_lc_lo)) < 1e-9 and np.max(np.abs(th_lo - d0.theta_Q_lo)) < 1e-9 and
                      np.max(np.abs(np.percentile(e_b, 5, axis=0) - d0.E_lo)) < 1e-4),
                 "tau %.2g, theta %.2g, E %.2g" % (np.max(np.abs(t_lo - d0.tau_adj_lc_lo)), np.max(np.abs(th_lo - d0.theta_Q_lo)),
                                                    np.max(np.abs(np.percentile(e_b, 5, axis=0) - d0.E_lo))))
    chk("full depth (depth 1) exactly in the first 199 replicates", bool((np.flatnonzero(dep == 1) == np.arange(B_SEC)).all()))
    if not (ok_lc and ok_la and ok_ord):
        log("STOPPED: a gate failed")
        return 1
    A0 = B0[B0.sea.isin(SEAS3)].reset_index(drop=True)          # 39 analysed blocks
    n1 = d0.N1_mean.to_numpy()
    n3 = d0.N3_mean.to_numpy()
    blocks0 = A0.block.to_numpy()
    Yboot = {r: boot_blocks(d0, D, ix, blocks0, r, n1, n3) for r in RESPONSES}
    des0 = Design(A0.sea, A0.log_area_block, A0.coast_position, SEAS3)
    rot_idx0 = des0.rotation_index()
    log("primary design: %d blocks, strata %s, k = %d controls, %d rotation arrangements" % (des0.n, des0.strata, des0.k, len(rot_idx0)))

    # ---------------------------------------------------------------------------------------------- collinearity and gate
    gate = {}
    for cov in ("f_D", "f_dry", "f_shallow", "f_D_uncleaned", "f_D_reach"):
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
        rows.append(dict(row_type="collinearity", analysis="primary", config_id=PRIMARY_CFG, covariate=cov, n_blocks=des0.n,
                         spearman_log_area=rho_a, R2_s=r2s, vif=vif, n_ge_share=n_ge, gate_share=GATE_SHARE, gate_min_blocks=GATE_MIN_BLOCKS,
                         gate_vif_max=GATE_VIF_MAX, testable=int(testable),
                         role={"f_D": "SOIL-1 confirmatory (Family 1)", "f_dry": "SOIL-2 exploratory (Family 2)", "f_shallow": "SOIL-3 sensitivity R4",
                               "f_D_uncleaned": "sensitivity R5", "f_D_reach": "sensitivity R6"}[cov]))
        log("collinearity %-14s Spearman with log area %.3f, R2_s %.3f, VIF %.2f, blocks >= 0.05: %d of %d -> %s" % (
            cov, rho_a, r2s, vif, n_ge, des0.n, "testable" if testable else "NOT testable"))

    # ---------------------------------------------------------------------------------------------- primary tests
    def run_primary(cov, resp, family, row_type, tested=True):
        s = A0[cov].to_numpy()
        y = A0["y_" + resp].to_numpy()
        ok = np.isfinite(y) & np.isfinite(s)
        assert ok.all(), "missing block values for %s %s" % (cov, resp)
        ps = partial_spearman(des0, y, s)
        r = dict(row_type=row_type, analysis="primary", config_id=PRIMARY_CFG, mouth_set="set_a", family=family, covariate=cov, response=resp,
                 response_label=RESPONSES[resp]["label"], strata="+".join(des0.strata), n_blocks=des0.n, k_controls=des0.k,
                 rho_p=ps["rho"], delta_R2=ps["dr2"], R2_reduced=ps["r2_red"], R2_full=ps["r2_full"], tested=int(tested))
        if tested:
            rng = rng_for(cov, resp, "primary")
            r["p_FL"], _ = fl_test(des0, ps, rng, B_PERM)
            r["B"] = B_PERM
            r["p_rot"], r["n_rot"] = rot_test(des0, ps, rot_idx0)
            r["seed_entropy"] = SEED_ENTROPY
            r["seed_spawn_key"] = "%d,%d,%d" % (COV_CODE[cov], RESPONSES[resp]["code"], CFG_CODE["primary"])
        lo, hi, nb, ndrop, _ = band_rho(des0, Yboot[resp], ps["rs"])
        r.update(band_lo=lo, band_hi=hi, band_excludes_0=int(np.isfinite(lo) and (lo > 0 or hi < 0)), n_boot=nb, n_boot_dropped=ndrop,
                 lambda_rel=reliability(Yboot[resp], y))
        for a, tag in ((0.05, "a05"), (0.025, "a025")):
            r["mde_" + tag] = mde(des0.n, des0.k, a)
            r["r_crit_" + tag] = r_crit(des0.n, des0.k, a)
            lam = r["lambda_rel"]
            r["mde_att_" + tag] = r["mde_" + tag] / np.sqrt(lam) if np.isfinite(lam) and lam > 0 else np.nan
        return r, ps

    resid_cols = {}
    ctrl, ps_c = run_primary("f_D", "theta_Q", "control", "control")
    ctrl_detected = bool(ctrl["p_FL"] <= ALPHA_CONTROL and ctrl["band_excludes_0"] == 1)
    ctrl.update(detected=int(ctrl_detected), detected_rule="positive control detected when p_FL <= 0.10 and the 90 % band excludes 0",
                expected_sign="positive (design note 12.5: quick-responding catchments, less clustered discharge extremes, higher theta_Q)",
                outcome=("%s (two-sided rule); observed sign %s, %s the sign expected in design note 12.5" % (
                    "detected" if ctrl_detected else "not detected", "negative" if ctrl["rho_p"] < 0 else "positive",
                    "opposite to" if ctrl["rho_p"] < 0 else "as")))
    rows.append(ctrl)
    resid_cols["res_theta_Q"] = ps_c["e_y"]
    log("positive control f_D vs theta_Q: rho_p %.3f, p_FL %.4f, p_rot %.4f, band %.3f to %.3f (%d replicates), lambda %.3f -> %s" % (
        ctrl["rho_p"], ctrl["p_FL"], ctrl["p_rot"], ctrl["band_lo"], ctrl["band_hi"], ctrl["n_boot"], ctrl["lambda_rel"],
        "detected" if ctrl_detected else "NOT detected"))
    fam_rows = {1: [], 2: []}
    for fam, cov in ((1, "f_D"), (2, "f_dry")):
        tested = gate[cov]["testable"]
        for resp in MAIN_RESPONSES:
            r, ps = run_primary(cov, resp, fam, "test", tested=tested)
            if not tested:
                r["outcome"] = "not tested (testability gate not met: %d of %d blocks >= %.2f, VIF %.2f); rho_p and band descriptive only" % (
                    gate[cov]["n_ge"], des0.n, GATE_SHARE, gate[cov]["vif"])
            fam_rows[fam].append(r)
            resid_cols["res_" + resp] = ps["e_y"]
            resid_cols["res_" + cov] = ps["e_s"]
    for fam in (1, 2):
        fr = fam_rows[fam]
        if fr and fr[0]["tested"]:
            p = np.array([r["p_FL"] for r in fr])
            q = bh_q(p)
            flag, thr = I.bh_fdr(p, np.ones(len(p), bool), ALPHA_FDR)
            assert all((f == 1) == (qq <= ALPHA_FDR + 1e-12) for f, qq in zip(flag, q)), "BH flags and q disagree"
            for r, qq, f in zip(fr, q, flag):
                r.update(q_BH=qq, bh_flag=int(f), bh_threshold=thr)
                r["detected"] = int(qq <= ALPHA_FDR and r["band_excludes_0"] == 1 and r["p_rot"] <= ALPHA_ROT)
                r["material"] = int(r["detected"] == 1 and r["delta_R2"] >= MATERIAL_DR2)
                r["detected_q_rot"] = int(qq <= ALPHA_FDR and r["p_rot"] <= ALPHA_ROT)
                r["outcome"] = "material" if r["material"] else ("detected_small" if r["detected"] else "not_detectable")
                if fam == 1 and not ctrl_detected:
                    r["outcome"] += "; uninformative (positive control not detected)"
        rows.extend(fr)
    for fam in (1, 2):
        for r in fam_rows[fam]:
            log("Family %d %-6s %-11s rho_p %+.3f  dR2 %.3f  p_FL %s  q %s  p_rot %s  band %.3f to %.3f (%d)  lambda %.3f  MDE %.3f / att %.3f  -> %s" % (
                fam, r["covariate"], r["response"], r["rho_p"], r["delta_R2"], ("%.4f" % r["p_FL"]) if "p_FL" in r else "n/a",
                ("%.4f" % r["q_BH"]) if "q_BH" in r else "n/a", ("%.4f" % r["p_rot"]) if "p_rot" in r else "n/a", r["band_lo"], r["band_hi"],
                r["n_boot"], r["lambda_rel"], r["mde_a05"], r["mde_att_a05"], r.get("outcome")))

    # ---------------------------------------------------------------------------------------------- block rows
    for _, b in B0.iterrows():
        r = dict(row_type="block", analysis="primary", config_id=PRIMARY_CFG, mouth_set="set_a", analysed=int(b.sea in SEAS3))
        r.update({k: b[k] for k in B0.columns})
        if b.sea in SEAS3:
            j = int(np.flatnonzero(A0.block.to_numpy() == b.block)[0])
            for k, v in resid_cols.items():
                r[k] = float(v[j])
        rows.append(r)

    # ---------------------------------------------------------------------------------------------- sensitivities (f_D, one factor at a time)
    prim = {r["response"]: r for r in fam_rows[1]}

    def run_sens(tag, blocks_df, cov, strata, extra=None, cfg=PRIMARY_CFG, mouth_set="set_a"):
        A = blocks_df[blocks_df.sea.isin(strata)].reset_index(drop=True)
        des = Design(A.sea, A.log_area_block, A.coast_position, strata, extra=[A[x].to_numpy() for x in (extra or [])])
        ridx = des.rotation_index()
        out = []
        for resp in MAIN_RESPONSES:
            s = A[cov].to_numpy()
            y = A["y_" + resp].to_numpy()
            ok = np.isfinite(y) & np.isfinite(s)
            if not ok.all():
                A2 = A[ok].reset_index(drop=True)
                des2 = Design(A2.sea, A2.log_area_block, A2.coast_position, strata, extra=[A2[x].to_numpy() for x in (extra or [])])
                ridx2 = des2.rotation_index()
                s, y = s[ok], y[ok]
            else:
                des2, ridx2 = des, ridx
            ps = partial_spearman(des2, y, s)
            r = dict(row_type="sensitivity", analysis=tag, sensitivity=SENS[tag], config_id=cfg, mouth_set=mouth_set, family=1, covariate=cov,
                     response=resp, response_label=RESPONSES[resp]["label"], strata="+".join(des2.strata), n_blocks=des2.n, k_controls=des2.k)
            if ps is None:
                r["outcome"] = "not estimable (no residual variation)"
                out.append(r)
                continue
            rng = rng_for(cov, resp, tag)
            p_fl, _ = fl_test(des2, ps, rng, B_PERM)
            p_rot, n_rot = rot_test(des2, ps, ridx2)
            r.update(rho_p=ps["rho"], delta_R2=ps["dr2"], R2_reduced=ps["r2_red"], R2_full=ps["r2_full"], p_FL=p_fl, B=B_PERM, p_rot=p_rot,
                     n_rot=n_rot, seed_entropy=SEED_ENTROPY, seed_spawn_key="%d,%d,%d" % (COV_CODE[cov], RESPONSES[resp]["code"], CFG_CODE[tag]),
                     mde_a05=mde(des2.n, des2.k, 0.05), mde_a025=mde(des2.n, des2.k, 0.025), r_crit_a05=r_crit(des2.n, des2.k, 0.05),
                     r_crit_a025=r_crit(des2.n, des2.k, 0.025), tested=1)
            out.append(r)
        good = [r for r in out if "p_FL" in r]
        if good:
            q = bh_q(np.array([r["p_FL"] for r in good]))
            for r, qq in zip(good, q):
                pr = prim[r["response"]]
                r["q_BH"] = qq
                r["detected_q_rot"] = int(qq <= ALPHA_FDR and r["p_rot"] <= ALPHA_ROT)
                r["sign_change"] = int(np.sign(r["rho_p"]) != np.sign(pr["rho_p"]))
                r["changes_reading"] = int(r["sign_change"] == 1 or r["detected_q_rot"] != pr.get("detected_q_rot", 0))
                r["outcome"] = ("changes the reading" if r["changes_reading"] else "same reading") + " (sign %s; q and rotation verdict %s vs primary %s)" % (
                    "changed" if r["sign_change"] else "kept", "detected" if r["detected_q_rot"] else "not detected",
                    "detected" if pr.get("detected_q_rot", 0) else "not detected")
        for r in out:
            log("%-7s %-11s n %2d  rho_p %s  p_FL %s  p_rot %s  q %s  %s" % (tag, r["response"], r["n_blocks"],
                ("%+.3f" % r["rho_p"]) if "rho_p" in r else "n/a", ("%.4f" % r["p_FL"]) if "p_FL" in r else "n/a",
                ("%.4f" % r["p_rot"]) if "p_rot" in r else "n/a", ("%.4f" % r["q_BH"]) if "q_BH" in r else "n/a", r.get("outcome", "")))
        rows.extend(out)
        return out

    run_sens("R1", B0, "f_D", SEAS4)
    dB = mouth_frame(M, "S35", soil, master, rerun=1)
    chk("S35 rerun 1 holds the 63 set B mouths with B_boot 1,000", len(dB) == 63 and set(dB.hyriv) == set(master.hyriv[master.set_b == 1])
        and set(dB.B_boot) == {1000}, "%d mouths, B_boot %s" % (len(dB), sorted(set(dB.B_boot))))
    run_sens("R2", block_frame(dB), "f_D", SEAS3, cfg="S35", mouth_set="set_b")
    d3 = d0[d0.upland_master >= R3_MIN_KM2]
    B3 = block_frame(d3)
    run_sens("R3", B3, "f_D", SEAS3)
    run_sens("R4", B0, "f_shallow", SEAS3)
    run_sens("R5", B0, "f_D_uncleaned", SEAS3)
    run_sens("R6", B0, "f_D_reach", SEAS3)
    run_sens("R7", B0, "f_D", SEAS3, extra=["slope_mean_deg"])
    for cfg, tag in (("S01", "R8_S01"), ("S02", "R8_S02")):
        dm = mouth_frame(M, cfg, soil, master)
        chk("%s holds the 59 set A mouths with the S00 blocks" % cfg, len(dm) == 59 and (dm.block.to_numpy() == d0.block.to_numpy()).all()
            and (dm.hyriv.to_numpy() == d0.hyriv.to_numpy()).all())
        run_sens(tag, block_frame(dm), "f_D", SEAS3, cfg=cfg)
    n_r3 = int(B3.sea.isin(SEAS3).sum())
    log("R3 kept %d of 59 mouths in %d blocks outside the Marmara" % (len(d3), n_r3))

    # ---------------------------------------------------------------------------------------------- calibration (response free)
    s_obs = A0["f_D"].to_numpy()
    rs_obs = stats.rankdata(s_obs)
    e_s0 = des0.resid(rs_obs)
    cal = []
    tcal = time.time()
    for ip, phi in enumerate(PHI_CAL):
        rng = np.random.default_rng(np.random.SeedSequence(SEED_ENTROPY, spawn_key=(90, ip)))
        p_fl = np.empty(args.cal_series)
        p_ro = np.empty(args.cal_series)
        for it in range(args.cal_series):
            y = np.empty(des0.n)
            for g in des0.coast_groups:
                x = np.empty(len(g))
                x[0] = rng.standard_normal()
                for t in range(1, len(g)):
                    x[t] = phi * x[t - 1] + np.sqrt(1 - phi * phi) * rng.standard_normal()
                y[g] = x
            ry = stats.rankdata(y)
            e_y = des0.resid(ry)
            ps = dict(rho=float(e_y @ e_s0 / np.sqrt((e_y @ e_y) * (e_s0 @ e_s0))), e_y=e_y, e_s=e_s0)
            p_fl[it], _ = fl_test(des0, ps, rng, B_CAL)
            V = e_y[rot_idx0]
            rr = des0.rho_rows(V, e_s0)
            p_ro[it] = (np.abs(rr) >= abs(ps["rho"]) - 1e-12).sum() / len(rr)
        r = dict(row_type="calibration", analysis="calibration", config_id="synthetic", covariate="f_D", phi=phi, n_series=args.cal_series,
                 B=B_CAL, n_rot=len(rot_idx0), n_blocks=des0.n, size_FL_05=float((p_fl <= 0.05).mean()), size_FL_10=float((p_fl <= 0.10).mean()),
                 size_rot_05=float((p_ro <= 0.05).mean()), size_rot_10=float((p_ro <= 0.10).mean()), seed_entropy=SEED_ENTROPY,
                 seed_spawn_key="90,%d" % ip)
        r["liberal_flag"] = int(phi == 0.3 and r["size_FL_05"] > LIBERAL_SIZE)
        cal.append(r)
        rows.append(r)
        log("calibration phi %.1f: size at 0.05 Freedman-Lane %.4f, rotation %.4f; at 0.10 %.4f and %.4f (%d series, B %d)" % (
            phi, r["size_FL_05"], r["size_rot_05"], r["size_FL_10"], r["size_rot_10"], args.cal_series, B_CAL))
    log("calibration took %.1f s" % (time.time() - tcal))
    liberal = any(r["liberal_flag"] for r in cal)

    # ---------------------------------------------------------------------------------------------- wording
    def fmt(v, nd=2):
        return ("%.*f" % (nd, v)).replace("-", "\u2212") if np.isfinite(v) else "n/a"
    wording = {}
    for r in fam_rows[1] + fam_rows[2]:
        if not r.get("tested"):
            wording["Family %d %s %s" % (r["family"], r["covariate"], r["response"])] = r["outcome"]
            continue
        key = r["outcome"].split(";")[0]
        tpl = WORDING[key]
        txt = tpl.format(dirn="higher" if r["rho_p"] > 0 else "lower", resp=RESPONSES[r["response"]]["label"], rho=fmt(r["rho_p"]),
                         lo=fmt(r["band_lo"]), hi=fmt(r["band_hi"]), q=fmt(r["q_BH"], 3), dr2=fmt(r["delta_R2"], 3), n=r["n_blocks"],
                         mde=fmt(r["mde_a05"]))
        if r["family"] == 1 and not ctrl_detected:
            txt += " " + WORDING["uninformative"]
        if r["family"] == 2:
            txt = "Exploratory: " + txt
        wording["Family %d %s %s" % (r["family"], r["covariate"], r["response"])] = txt
    for k, v in wording.items():
        assert "\u2013" not in v and "\u2014" not in v

    # ---------------------------------------------------------------------------------------------- write
    T = pd.DataFrame(rows)
    lead = ["row_type", "analysis", "config_id", "mouth_set", "family", "covariate", "response", "response_label", "strata", "n_blocks",
            "k_controls", "rho_p", "delta_R2", "R2_reduced", "R2_full", "tested", "p_FL", "q_BH", "bh_flag", "bh_threshold", "p_rot", "n_rot",
            "band_lo", "band_hi", "band_excludes_0", "n_boot", "n_boot_dropped", "lambda_rel", "mde_a05", "mde_a025", "mde_att_a05",
            "mde_att_a025", "r_crit_a05", "r_crit_a025", "detected", "material", "detected_q_rot", "outcome", "sign_change", "changes_reading",
            "sensitivity", "B", "seed_entropy", "seed_spawn_key"]
    cols = [c for c in lead if c in T.columns] + [c for c in T.columns if c not in lead]
    T = T[cols]
    text = T.to_csv(index=False, float_format="%.10g", lineterminator="\n")
    assert "\u2013" not in text and "\u2014" not in text
    data = text.encode("utf-8")
    with open(out, "xb") as f:
        f.write(data)
    sha_out = hashlib.sha256(data).hexdigest()
    mods = {m: dict(path=p.replace("\\", "/"), sha256=sha256_file(p)) for m, p in (
        ("p2lib.inference", I.__file__), ("p2lib.events (parsed for SCALARS, not imported)", EVENTS_PY), ("p2_config", C.__file__),
        ("script", os.path.abspath(__file__)))}
    f1 = fam_rows[1]
    meta = dict(
        created=time.strftime("%Y-%m-%d %H:%M:%S"), script=SCRIPT, version=VERSION, design_note=DESIGN_NOTE, table=out, sha256=sha_out,
        n_rows=int(len(T)), row_types={k: int(v) for k, v in T.row_type.value_counts().items()},
        status=("Tests of the PROPOSED design (D22 to D24 not yet accepted or amended by the author). Designed after the P2 results were read "
                "at gate G2 (25 September 2026); the covariate table was built blind to the responses (script 109) and hashed before this run."),
        r12=dict(path=R12, state=r12_state, run_before_r12=bool(r12_state == "absent"),
                 note="the design order is: r12 records the covariate hash, then script 110 runs; this run used --before-r12" if r12_state == "absent" else ""),
        frozen_covariates=dict(path=COV_TABLE, sha256=sha_cov, expected=FROZEN_SHA256),
        inputs={k: dict(path=p, sha256=sha256_file(p)) for k, p in (("master", MASTER), ("mouth", MOUTH), ("lag", LAG))},
        bootstrap_chunks=bfiles, modules=mods,
        design=dict(unit="spatial blocks of set A, S00; 39 outside the Marmara (primary)", strata=list(SEAS3), reference_sea="Black Sea",
                    controls="sea indicators and rank of the block mean ln(upland_km2)", statistic="partial Spearman rho_p (average ranks)",
                    permutation="Freedman-Lane residual permutation within sea, B = %d, two-sided, p = (1 + #{|rho_b| >= |rho_obs|}) / (B + 1)" % B_PERM,
                    rotation="exact coastline rotation within each sea with a common reversal or none; p_rot = #{|rho| >= |rho_obs|} / arrangements",
                    band="90 %% percentile band over the S00 water-year bootstrap replicates (1,000 for log E, log E_storm and theta_Q with the "
                         "null means fixed; the first %d full-depth replicates for tau and l_c)" % B_SEC,
                    families={"1": "confirmatory H6a: f_D x (log E, log E_storm, tau_adj_lc, l_c), BH q = 0.10",
                              "2": "exploratory: f_dry x the same, BH q = 0.10; empty when f_dry fails the testability gate"},
                    decision=dict(detected="q_BH <= 0.10 AND band excludes 0 AND p_rot <= 0.10", material="detected AND Delta R2 >= 0.05",
                                  control="positive control detected when p_FL <= 0.10 and the band excludes 0"),
                    seeds="numpy SeedSequence(%d, spawn_key=(covariate code, response code, configuration code)); codes %s %s %s; calibration "
                          "spawn_key (90, phi index)" % (SEED_ENTROPY, COV_CODE, {k: v["code"] for k, v in RESPONSES.items()}, CFG_CODE)),
        testability_gate={k: dict(v, testable=bool(v["testable"])) for k, v in gate.items()},
        positive_control=dict(detected=ctrl_detected, rho_p=ctrl["rho_p"], p_FL=ctrl["p_FL"], p_rot=ctrl["p_rot"], band=[ctrl["band_lo"], ctrl["band_hi"]],
                              lambda_rel=ctrl["lambda_rel"], expected_sign=ctrl["expected_sign"], outcome=ctrl["outcome"]),
        family1={r["response"]: dict(rho_p=r["rho_p"], delta_R2=r["delta_R2"], p_FL=r["p_FL"], q_BH=r["q_BH"], p_rot=r["p_rot"],
                                     band=[r["band_lo"], r["band_hi"]], lambda_rel=r["lambda_rel"], outcome=r["outcome"]) for r in f1},
        family2=("empty: f_dry failed the testability gate" if not gate["f_dry"]["testable"] else
                 {r["response"]: dict(rho_p=r["rho_p"], p_FL=r["p_FL"], q_BH=r["q_BH"], outcome=r["outcome"]) for r in fam_rows[2]}),
        calibration=dict(rows=cal, liberal_under_ar03=liberal,
                         statement=("the within-sea permutation is liberal under along-coast autocorrelation; the rotation p carries the spatial check"
                                    if liberal else "Freedman-Lane size at most 0.075 at an AR(1) coefficient of 0.3")),
        power=dict(n=des0.n, k=des0.k, mde_a05=mde(des0.n, des0.k, 0.05), mde_a025=mde(des0.n, des0.k, 0.025),
                   r_crit_a05=r_crit(des0.n, des0.k, 0.05), r_crit_a025=r_crit(des0.n, des0.k, 0.025),
                   mde_R3_a05=mde(n_r3, 3, 0.05), n_R3=n_r3),
        wording=wording, wording_rule="templates of design note 12.6 filled with the numbers; the author writes the text; never 'no effect'; the "
                                      "H2 sea contrast is never attributed to soil",
        checks=checks, runtime_s=round(time.time() - t0, 1), python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__)
    mtext = json.dumps(json_safe(meta), indent=1, ensure_ascii=False)
    assert "\u2013" not in mtext and "\u2014" not in mtext
    with open(out.replace(".csv", "_meta.json"), "x", encoding="utf-8") as f:
        f.write(mtext)
    log("written %s (%d rows, SHA-256 %s) and meta" % (out, len(T), sha_out))
    for k, v in wording.items():
        log("wording %s: %s" % (k, v))
    log("=== done in %.1f s" % (time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
