"""scale_rules.py - rules of the WaterGAP-anchored bias correction that are not part of the routing engine (route.py).

Importable, pure numpy, no I/O.  Used by 13_scale_factors.py (level-6 factors), route.py / 10_run_routing.py (f = 1
warning) and the reports (low-flow floor).  Tests: test_scale_rules.py.

1. Edge rule of the level-6 scale factors (fix of the Phase 1b review finding 1, 8 Sep 2026)
   At the box edge the WaterGAP mean DIS_AV_CMS of a reach carries the flow of the upstream area that is outside the
   file, while the routed member does not, so the local yield ratio Y_wg / Y_m of a border basin is biased high.  The
   v1 rule handed every basin whose out-of-box upstream area exceeded 3 % of its area the area-weighted median of its
   MAIN_RIV system, which put a factor of 5.5 on the Sanliurfa plain (own ratio 0.4) and 2.05 on the Kars-Igdir Aras
   basins (own ratios 5.6 to 5.9).  The v1b rule instead
     (a) estimates the external WaterGAP inflow explicitly at every reach whose upland exceeds its own catchment plus the
         upland of its children in the file ("cut" reach, missing area > min_miss_km2):
             ext_dis_i = dis_i x miss_i / upland_i          (uniform specific discharge over the upstream area of i)
         and subtracts the basin sum from the WaterGAP yield:  Y_wg_corr = Y_wg - sum_b ext_dis_i;
     (b) keeps the basin's own factor s = clip(Y_wg_corr / Y_m, smin, smax) when the out-of-box upstream area is at
         most edge_frac (default 0.15) of the basin area AND the estimated external inflow is at most ext_dis_frac
         (default 0.5) of Y_wg AND Y_wg_corr > 0 (plus the unchanged few_reaches / ym_small conditions);
     (c) inherits the system (else national) area-weighted median otherwise, as before.
   With ext_correction=False and edge_frac=0.03 the function reproduces the v1 decisions bitwise.

2. Low-flow floor for the reports (review finding 2)
   While the fast fraction f = 1 (no GloFAS shape calibration yet) the correction is purely multiplicative: the mean is
   anchored to WaterGAP but the MERRA-2 baseflow deficit passes through, so perennial rivers have 20 to 40 % of days
   below 1 % of their mean and calendar-month percentiles of summer days are inflated (a modest flow ranks p99 in August
   because most August days are near zero).  percentile_floored() ranks a value only among the days above a floor
   (default 1 % of the long-term mean); the reports give both percentiles until f is calibrated.

3. Flow-duration objective of the fast-fraction calibration (calibration review of 9 Sep 2026, findings 1 and 2)
   fdc_quantiles / fdc_log_ratios give the floored exceedance quantiles Q5, Q50, Q95 and the two log ratios
   log(Q5/Q50), log(Q50/Q95).  joint_objective evaluates  J(f, k_gw) = sum of squared log-ratio errors  of the
   corrected series  s [ f X + (1 - f) R_kgw(X) ] + U  on a grid of f and k_gw (the slow responses R_kgw(X) are passed
   in, one per k_gw), where X is the basin's own raw contribution and U the fixed corrected inflow of the upstream basins
   (sequential calibration, U = 0 for the earlier global approximation).  Where the GloFAS Q95 sits at the floor
   ("ephemeral" target: the Q50/Q95 ratio compares two floors) only the Q5/Q50 term is fitted and k_gw stays at the
   default (pick_best_joint); f and k_gw are otherwise fitted jointly, with the tie-break closest to the default k_gw.
"""
import numpy as np

EDGE_FRAC_V1 = 0.03          # v1 rule (inherit above this out-of-box area share; no explicit subtraction)
EDGE_FRAC_DEFAULT = 0.15     # v1b rule
EXT_DIS_FRAC_DEFAULT = 0.5   # inherit when the estimated external inflow exceeds this share of Y_wg
MIN_MISS_KM2 = 1.0           # a reach is "cut" when its missing upstream area exceeds this (attribute rounding below)
DRY_FLOOR_FRAC = 0.01        # low-flow floor of the reports: 1 % of the long-term mean


# ----------------------------------------------------------------------------------------------- weighted median
def wmedian(v, w):
    """area-weighted median: smallest v at which the cumulative weight reaches half of the total (as in 13_scale_factors v1)."""
    v = np.asarray(v, dtype=np.float64); w = np.asarray(w, dtype=np.float64)
    if v.size == 0:
        return np.nan
    o = np.argsort(v); v = v[o]; w = w[o]
    cw = np.cumsum(w)
    return float(v[min(int(np.searchsorted(cw, 0.5 * cw[-1])), len(v) - 1)])


# ----------------------------------------------------------------------------------------------- external inflow
def missing_upstream_area(net):
    """per reach: upland - catch - sum(upland of the children in the file), km2.  Positive = upstream area that is not
    in the file (out-of-box tributaries, cut headwaters); small negative values are rounding of the HydroRIVERS
    attributes (UPLAND_SKM to 0.1 km2)."""
    n = net.n
    has = net.idx_down >= 0
    child_up = np.bincount(net.idx_down[has], weights=net.upland[has], minlength=n)
    return net.upland - net.catch - child_up


def external_inflow_estimate(net, dis=None, min_miss_km2=MIN_MISS_KM2):
    """proportional estimate of the WaterGAP mean flow entering each reach from outside the file:
        ext_dis_i = dis_i x miss_i / upland_i   at cut reaches (miss_i > min_miss_km2), 0 elsewhere.
    Returns (ext_dis [n] m3/s, cut [n] bool, miss [n] km2).  dis defaults to net.dis."""
    dis = np.asarray(net.dis if dis is None else dis, dtype=np.float64)
    miss = missing_upstream_area(net)
    cut = miss > float(min_miss_km2)
    up = np.where(net.upland > 0, net.upland, 1.0)
    est = np.where(cut, dis * np.clip(miss, 0.0, None) / up, 0.0)
    return est, cut, miss


# ----------------------------------------------------------------------------------------------- basin decisions
REASONS = ("few_reaches", "ym_small", "ywg_nonpos", "edge", "ext_flow")


def basin_factors(Y_wg, Y_m, area, ext_area, ext_dis, n_reach, b_main, smin=0.5, smax=12.0, ym_min=0.05, min_reaches=5,
                  edge_frac=EDGE_FRAC_DEFAULT, ext_dis_frac=EXT_DIS_FRAC_DEFAULT, ext_correction=True):
    """scale-factor decision per level-6 basin (all inputs 1-d arrays over the basins; b_main = dominant MAIN_RIV id).
    Returns a dict of arrays / scalars:
      Y_wg_corr   Y_wg - ext_dis (ext_correction) or Y_wg
      s_raw       uncorrected Y_wg / Y_m on the valid basins, NaN elsewhere (the v1 column)
      s_own       corrected Y_wg_corr / Y_m before clipping wherever Y_m > 0 (what the basin gets on its own), NaN else
      s           final factor: clip(s_own, smin, smax) on the valid basins, inherited system / national median else
      valid, inherited, few, small, nonpos, edge, extflow, clip_lo, clip_hi, corrected (valid and ext_dis > 0 and
      ext_correction), reason (comma list of the failed conditions), inherited_from ('system' / 'national' / ''),
      sys_med (dict MAIN_RIV -> median), s_nat (national area-weighted median of the valid basins)."""
    Y_wg = np.asarray(Y_wg, dtype=np.float64); Y_m = np.asarray(Y_m, dtype=np.float64)
    area = np.asarray(area, dtype=np.float64); ext_area = np.asarray(ext_area, dtype=np.float64)
    ext_dis = np.asarray(ext_dis, dtype=np.float64); n_reach = np.asarray(n_reach); b_main = np.asarray(b_main)
    nb = len(Y_wg)
    Y_wg_corr = Y_wg - ext_dis if ext_correction else Y_wg.copy()
    few = n_reach < min_reaches
    small = Y_m < ym_min
    nonpos = Y_wg_corr <= 0
    edge = ext_area > edge_frac * area
    if ext_correction:
        extflow = (Y_wg > 0) & (ext_dis > ext_dis_frac * Y_wg)
    else:
        extflow = np.zeros(nb, dtype=bool)
    valid = ~(few | small | nonpos | edge | extflow)
    Ym_pos = np.where(Y_m > 0, Y_m, np.nan)
    s_raw = np.where(valid, Y_wg / Ym_pos, np.nan)
    s_own = np.where(Y_m > 0, Y_wg_corr / Ym_pos, np.nan)
    s = np.where(valid, np.clip(s_own, smin, smax), np.nan)
    clip_lo = valid & (s_own < smin); clip_hi = valid & (s_own > smax)
    s_nat = wmedian(s[valid], area[valid]) if valid.any() else np.nan
    sys_med = {}
    for m in np.unique(b_main[valid]):
        k = valid & (b_main == m)
        sys_med[int(m)] = wmedian(s[k], area[k])
    inherited = ~valid
    inherited_from = np.array(["" for _ in range(nb)], dtype="U8")
    for k in np.flatnonzero(inherited):
        m = int(b_main[k])
        if m in sys_med:
            s[k] = sys_med[m]; inherited_from[k] = "system"
        else:
            s[k] = s_nat; inherited_from[k] = "national"
    flags = (few, small, nonpos, edge, extflow)
    reason = np.array([",".join(r for r, f in zip(REASONS, flags) if f[k]) for k in range(nb)], dtype="U60")
    corrected = valid & (ext_dis > 0) & bool(ext_correction)
    return dict(Y_wg_corr=Y_wg_corr, s_raw=s_raw, s_own=s_own, s=s, valid=valid, inherited=inherited, few=few, small=small,
                nonpos=nonpos, edge=edge, extflow=extflow, clip_lo=clip_lo, clip_hi=clip_hi, corrected=corrected, reason=reason,
                inherited_from=inherited_from, sys_med=sys_med, s_nat=s_nat,
                params=dict(smin=smin, smax=smax, ym_min=ym_min, min_reaches=min_reaches, edge_frac=edge_frac,
                            ext_dis_frac=ext_dis_frac, ext_correction=bool(ext_correction)))


# ----------------------------------------------------------------------------------------------- flow-duration objective
KGW_GRID_DEFAULT = (20.0, 30.0, 45.0, 60.0, 90.0, 120.0)   # joint calibration grid of the slow residence time, days
KGW_DEFAULT = 45.0                                          # tie-break / ephemeral-basin value and the engine default


def fdc_quantiles(x, floor_frac=1e-3):
    """(Q5, Q50, Q95, mean, q95_at_floor, q50_at_floor): flow exceeded on 5 / 50 / 95 % of the days, each floored at
    floor_frac x mean; the flags say whether the unfloored Q95 / Q50 lay below the floor."""
    x = np.asarray(x, dtype=np.float64)
    m = float(x.mean()); fl = floor_frac * m
    q5, q50, q95 = np.percentile(x, [95.0, 50.0, 5.0])
    return max(float(q5), fl), max(float(q50), fl), max(float(q95), fl), m, bool(q95 < fl), bool(q50 < fl)


def fdc_log_ratios(x, floor_frac=1e-3):
    """(log Q5/Q50, log Q50/Q95) of the floored quantiles."""
    q5, q50, q95, _, _, _ = fdc_quantiles(x, floor_frac)
    return float(np.log(q5 / q50)), float(np.log(q50 / q95))


def joint_objective(X, slow_by_kgw, U, s, f_grid, kgw_grid, r1g, r2g, floor_frac=1e-3, use_q50q95=True):
    """objective of the corrected series  s [ f X + (1 - f) R_kgw(X) ] + U  against the target log ratios (r1g, r2g):
    J[k, j] = (r1 - r1g)^2 + (r2 - r2g)^2 (the second term only when use_q50q95) for kgw_grid[k], f_grid[j].
    slow_by_kgw: sequence of R_kgw(X) arrays aligned with kgw_grid.  Returns (J, R1, R2) with the log ratios per node."""
    X = np.asarray(X, dtype=np.float64); U = 0.0 if U is None else np.asarray(U, dtype=np.float64)
    nk, nf = len(kgw_grid), len(f_grid)
    J = np.full((nk, nf), np.nan); R1 = np.full((nk, nf), np.nan); R2 = np.full((nk, nf), np.nan)
    for k in range(nk):
        sw = np.asarray(slow_by_kgw[k], dtype=np.float64)
        for j, fv in enumerate(f_grid):
            c = s * (fv * X + (1.0 - fv) * sw) + U
            r1, r2 = fdc_log_ratios(c, floor_frac)
            R1[k, j] = r1; R2[k, j] = r2
            J[k, j] = (r1 - r1g) ** 2 + ((r2 - r2g) ** 2 if use_q50q95 else 0.0)
    return J, R1, R2


def pick_best_joint(J, f_grid, kgw_grid, kgw_default=KGW_DEFAULT, ephemeral=False):
    """(k, j) of the minimum of J.  Ephemeral target (only the Q5/Q50 term is fitted): k_gw is held at the grid node
    nearest kgw_default and f is fitted along that row (the two parameters cannot both be identified from one ratio).
    Otherwise the global minimum; ties (within 1e-12) go to the node with k_gw closest to kgw_default, then the larger f."""
    J = np.asarray(J, dtype=np.float64); kgw_grid = np.asarray(kgw_grid, dtype=np.float64); f_grid = np.asarray(f_grid, dtype=np.float64)
    k_def = int(np.argmin(np.abs(kgw_grid - kgw_default)))
    if ephemeral or J.shape[0] == 1:
        row = J[k_def]
        return k_def, int(np.flatnonzero(row <= np.nanmin(row) + 1e-12)[-1])
    jmin = np.nanmin(J)
    cand = np.argwhere(J <= jmin + 1e-12)
    dist = np.abs(kgw_grid[cand[:, 0]] - kgw_default)
    order = np.lexsort((-f_grid[cand[:, 1]], dist))
    k, j = cand[order[0]]
    return int(k), int(j)


# ----------------------------------------------------------------------------------------------- low-flow floor
def percentile_floored(v, q, floor=None):
    """mid-rank percentile (0..100) of the value q within the sample v.  With a floor only the sample values above the
    floor count (percentile among the days that are not dry) and a q at or below the floor returns 0.  Without a
    floor this is the plain mid-rank percentile of the reports."""
    v = np.asarray(v, dtype=np.float64); q = float(q)
    if floor is not None:
        v = v[v > floor]
        if q <= floor:
            return 0.0
    if v.size == 0:
        return np.nan
    return 100.0 * (np.sum(v < q) + 0.5 * np.sum(v == q)) / v.size


def dry_floor(mean, frac=DRY_FLOOR_FRAC):
    """floor of the low-flow statistics: frac x long-term mean (scalar or array)."""
    return frac * np.asarray(mean, dtype=np.float64)


def low_flow_stats(X, floor_frac=DRY_FLOOR_FRAC):
    """per row of X [rows, days]: mean, dry_frac (share of days at or below floor_frac x mean), q90_over_mean and
    q95_over_mean (daily flow exceeded on 90 % / 95 % of the days, divided by the mean).  Rows with mean <= 0 get NaN."""
    X = np.asarray(X, dtype=np.float64)
    mean = X.mean(1)
    ok = mean > 0
    floor = floor_frac * mean
    dry = (X <= floor[:, None]).mean(1)
    p = np.percentile(X, [10.0, 5.0], axis=1)
    md = np.where(ok, mean, np.nan)
    return dict(mean=mean, dry_frac=np.where(ok, dry, np.nan), q90_over_mean=p[0] / md, q95_over_mean=p[1] / md)
