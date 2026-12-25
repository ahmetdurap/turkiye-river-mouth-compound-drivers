"""test_scale_rules.py - regression tests of the Phase 1b review fixes (scale_rules.py).

Run:  python "<P1_ROOT>/code/test_scale_rules.py"
 1. external_inflow_estimate: missing upstream area and the proportional WaterGAP inflow at cut reaches
 2. edge rule: a border basin with a small out-of-box share keeps its own (corrected) factor under the v1b rule, the v1
    rule handed it the system median (the Sanliurfa / Aras finding); large shares, large external-flow shares and
    non-positive corrected yields still inherit; v1 mode reproduces the v1 decisions bitwise
 3. the v1b function in v1 mode reproduces tables/scale_factors_lev6_v1.csv (150 real basins) when the table exists
 4. percentile_floored / low_flow_stats: dry months no longer inflate the percentile of a modest flow
 5. joint (f, k_gw) flow-duration objective and the ephemeral rule (calibration review of 9 Sep 2026, finding 1)
"""
import os, sys, csv, time
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import route as R
import scale_rules as SR

BASE = R.BASE


def test_external_inflow_estimate():
    """chain H -> M -> O; H is a cut headwater (upland 165 km2 in the attributes, own catchment 10 km2, nothing upstream
    in the file), M and O consistent.  miss[H] = 155, ext_dis[H] = dis_H x 155 / 165, zero elsewhere; a small negative
    rounding residual (-0.2 km2) and a tiny positive one (0.4 km2 < 1 km2) are not cut."""
    hy = np.array([1, 2, 3, 4, 5], dtype=np.int64); nd = np.array([2, 3, 0, 5, 0], dtype=np.int64)
    catch = np.array([10.0, 20.0, 30.0, 8.0, 12.0]); upland = np.array([165.0, 185.0, 215.0, 7.8, 20.2])
    dis = np.array([2.562, 3.0, 3.5, 0.1, 0.2])
    net = R.Network(hyriv=hy, next_down=nd, catch=catch, upland=upland, length=np.full(5, 5.0), dis=dis)
    est, cut, miss = SR.external_inflow_estimate(net)
    assert np.allclose(miss, [155.0, 0.0, 0.0, -0.2, 0.4]), miss
    assert cut.tolist() == [True, False, False, False, False]
    assert abs(est[0] - 2.562 * 155.0 / 165.0) < 1e-12 and np.all(est[1:] == 0)
    est2, cut2, _ = SR.external_inflow_estimate(net, dis=np.ones(5), min_miss_km2=0.3)
    assert cut2.tolist() == [True, False, False, False, True] and abs(est2[4] - 0.4 / 20.2) < 1e-12
    print("  external inflow estimate (cut headwater 155 of 165 km2 -> %.3f of %.3f m3/s) ok" % (est[0], dis[0]))


def _basins():
    # name, main, area, ext_area, Y_wg, Y_m, ext_dis, n_reach
    rows = [("A_sanliurfa_like", 1, 14035.0, 751.6, 8.262, 20.4755, 0.0, 690),
            ("B_interior", 1, 10000.0, 0.0, 55.0, 10.0, 0.0, 400),
            ("C_interior", 1, 20000.0, -0.1, 110.0, 20.0, 0.0, 900),
            ("D_aras_like", 2, 16568.9, 1884.8, 21.779, 3.6635, 7.28, 820),
            ("E_mostly_outside", 2, 10277.0, 14937.5, 210.2, 29.78, 95.8, 573),
            ("F_flow_guard", 2, 1000.0, 100.0, 10.0, 2.0, 6.0, 60),
            ("G_corr_nonpos", 2, 1000.0, 50.0, 1.0, 0.5, 1.2, 60),
            ("H_few", 3, 300.0, 0.0, 3.0, 1.0, 0.0, 3)]
    cols = list(zip(*rows))
    return ([str(c) for c in cols[0]], np.array(cols[1]), np.array(cols[2], float), np.array(cols[3], float), np.array(cols[4], float),
            np.array(cols[5], float), np.array(cols[6], float), np.array(cols[7]))


def test_edge_rule_v1b_vs_v1():
    names, main, area, ext, Ywg, Ym, edis, nr = _basins()
    v1 = SR.basin_factors(Ywg, Ym, area, ext, edis, nr, main, edge_frac=0.03, ext_correction=False)
    # v1: A, D, E, F, G inherit as 'edge' (share 5.4 %, 11.4 %, 145 %, 10 %, 5 %), H few; B, C valid -> system 1 median 5.5
    assert v1["reason"].tolist() == ["edge", "", "", "edge", "edge", "edge", "edge", "few_reaches"], v1["reason"]
    assert abs(v1["s"][0] - 5.5) < 1e-12 and v1["inherited_from"][0] == "system", (v1["s"][0], v1["inherited_from"][0])
    assert np.isnan(v1["s_raw"][0]) and abs(v1["s_raw"][1] - 5.5) < 1e-12
    assert all(v1["inherited_from"][k] == "national" for k in (3, 4, 5, 6)) and abs(v1["s_nat"] - 5.5) < 1e-12
    assert not v1["corrected"].any() and not v1["extflow"].any() and np.allclose(v1["Y_wg_corr"], Ywg)
    # v1b (defaults edge_frac 0.15, ext_dis_frac 0.5, explicit subtraction)
    v1b = SR.basin_factors(Ywg, Ym, area, ext, edis, nr, main)
    # E: 145 % out of box -> edge (its external-flow share 0.456 is below the 0.5 guard, so 'edge' alone)
    assert v1b["reason"].tolist() == ["", "", "", "", "edge", "ext_flow", "ywg_nonpos,ext_flow", "few_reaches"], v1b["reason"]
    # A keeps its own ratio 0.403, clipped to smin 0.5 (13.6x lower than the inherited 5.5 of v1); not 'corrected' (no cut reach)
    assert abs(v1b["s_own"][0] - 8.262 / 20.4755) < 1e-12 and v1b["s"][0] == 0.5 and v1b["clip_lo"][0] and not v1b["corrected"][0]
    assert v1["s"][0] / v1b["s"][0] > 10.0
    # D: external inflow subtracted, own corrected factor 3.96 (v1 inherited the national 5.5; the Aras case inherited 2.05)
    exp_d = (21.779 - 7.28) / 3.6635
    assert abs(v1b["s_own"][3] - exp_d) < 1e-12 and abs(v1b["s"][3] - exp_d) < 1e-12 and v1b["corrected"][3] and v1b["valid"][3]
    assert abs(v1b["Y_wg_corr"][3] - (21.779 - 7.28)) < 1e-12 and abs(v1b["s_raw"][3] - 21.779 / 3.6635) < 1e-12
    # E (145 % out of box) inherits the system-2 median, which is now D's factor; F fails the flow guard; G corrected yield < 0
    assert v1b["inherited_from"][4] == "system" and abs(v1b["s"][4] - v1b["s"][3]) < 1e-12
    assert v1b["inherited"][5] and v1b["inherited"][6] and v1b["inherited"][7] and v1b["inherited_from"][7] == "national"
    assert np.isnan(v1b["s_raw"][5]) and abs(v1b["s_own"][5] - (10.0 - 6.0) / 2.0) < 1e-12
    assert np.isfinite(v1b["s"]).all() and (v1b["s"] >= 0.5).all() and (v1b["s"] <= 12.0).all()
    # monotone in the threshold: a stricter share (0.10) sends D back to inheritance, a laxer one (0.25) does not change A / D
    s10 = SR.basin_factors(Ywg, Ym, area, ext, edis, nr, main, edge_frac=0.10)
    assert s10["reason"][3] == "edge" and s10["valid"][0]
    s25 = SR.basin_factors(Ywg, Ym, area, ext, edis, nr, main, edge_frac=0.25)
    assert abs(s25["s"][0] - v1b["s"][0]) < 1e-12 and abs(s25["s"][3] - v1b["s"][3]) < 1e-12
    # the explicit subtraction is what changes D; without it (share rule alone at 0.15) D would take its uncorrected ratio 5.94
    nosub = SR.basin_factors(Ywg, Ym, area, ext, edis, nr, main, edge_frac=0.15, ext_correction=False)
    assert abs(nosub["s"][3] - 21.779 / 3.6635) < 1e-12 and nosub["s"][3] > v1b["s"][3]
    print("  edge rule: v1 gave A s %.2f (own %.3f), D %.2f (own %.2f); v1b gives A %.2f, D %.2f (external inflow subtracted) ok" % (
        v1["s"][0], v1b["s_own"][0], v1["s"][3], 21.779 / 3.6635, v1b["s"][0], v1b["s"][3]))


def test_v1_table_reproduced_in_v1_mode():
    """the real level-6 table of v1 (150 basins): basin_factors in v1 mode (edge_frac 0.03, no subtraction) reproduces
    s, inherited, reason and inherited_from of tables/scale_factors_lev6_v1.csv (s to the 4 decimals of the CSV)."""
    p = BASE + "/tables/scale_factors_lev6_v1.csv"
    if not os.path.exists(p):
        print("  (v1 table not found, skipped)"); return
    with open(p, newline="") as f:
        rows = list(csv.DictReader(f))
    g = lambda k, t=float: np.array([t(r[k]) for r in rows])
    d = SR.basin_factors(g("Y_wg_m3s"), g("Y_m_m3s"), g("area_km2"), g("ext_area_km2"), np.zeros(len(rows)), g("n_reaches", int),
                         g("main_riv", int), smin=0.5, smax=12.0, ym_min=0.05, min_reaches=5, edge_frac=0.03, ext_correction=False)
    s_csv = g("s"); inh = g("inherited", int).astype(bool)
    # Y_wg / Y_m are printed with 4 decimals, so s from the table carries a relative rounding error of order 1e-4
    assert np.abs(d["s"] / s_csv - 1.0).max() < 5e-4, np.abs(d["s"] / s_csv - 1.0).max()
    assert np.array_equal(d["inherited"], inh) and d["reason"].tolist() == [r["reason"] for r in rows]
    assert d["inherited_from"].tolist() == [r["inherited_from"] for r in rows]
    assert int(d["inherited"].sum()) == 38 and int(d["edge"].sum()) == 26 and abs(d["s_nat"] - 3.5009) < 1e-4
    print("  v1 table (150 basins) reproduced in v1 mode: max |s rel diff| %.1e (4-decimal table), 38 inherited, 26 edge ok" % np.abs(d["s"] / s_csv - 1.0).max())


def test_percentile_floored_and_low_flow():
    rng = np.random.default_rng(3)
    # 40 % dry days: the day with value 500 among 600 wet days 1..600 is p89.95 plainly (mid-rank of its own tie),
    # p83.25 among the wet days
    v = np.r_[np.zeros(400), np.arange(1, 601, dtype=float)]
    rng.shuffle(v)
    p_plain = SR.percentile_floored(v, 500.0); p_floor = SR.percentile_floored(v, 500.0, floor=0.5)
    assert abs(p_plain - 89.95) < 1e-9 and abs(p_floor - 100.0 * 499.5 / 600) < 1e-9, (p_plain, p_floor)
    # dry August (95 % of days at zero): a modest flow ranks p96.5 plainly and p30 among the 15 wet days
    aug = np.r_[np.zeros(285), np.arange(1, 16, dtype=float)]
    assert abs(SR.percentile_floored(aug, 5.0) - 100.0 * 289.5 / 300) < 1e-9
    assert abs(SR.percentile_floored(aug, 5.0, floor=0.1) - 100.0 * 4.5 / 15) < 1e-9
    # at or below the floor -> 0; no dry days -> floored equals plain; ties mid-ranked; floor above every value -> NaN
    assert SR.percentile_floored(aug, 0.0, floor=0.1) == 0.0 and SR.percentile_floored(aug, 0.1, floor=0.1) == 0.0
    w = rng.gamma(2.0, 1.0, 1000) + 1.0
    assert SR.percentile_floored(w, 2.5) == SR.percentile_floored(w, 2.5, floor=0.5)
    assert abs(SR.percentile_floored(np.array([1.0, 2.0, 2.0, 3.0]), 2.0) - 50.0) < 1e-12
    assert SR.percentile_floored(np.zeros(10), 1.0, floor=5.0) == 0.0 and np.isnan(SR.percentile_floored(np.zeros(10), 6.0, floor=5.0))
    # low_flow_stats: constant row, 40 % dry row, zero-mean row
    X = np.vstack([np.full(1000, 3.0), np.r_[np.zeros(400), np.full(600, 2.0)], np.zeros(1000)])
    st = SR.low_flow_stats(X)
    assert st["dry_frac"][0] == 0.0 and abs(st["q90_over_mean"][0] - 1.0) < 1e-12 and abs(st["q95_over_mean"][0] - 1.0) < 1e-12
    assert abs(st["dry_frac"][1] - 0.4) < 1e-12 and st["q90_over_mean"][1] == 0.0 and abs(st["mean"][1] - 1.2) < 1e-12
    assert np.isnan(st["dry_frac"][2]) and np.isnan(st["q90_over_mean"][2])
    assert abs(SR.dry_floor(120.0) - 1.2) < 1e-12
    print("  percentile with a low-flow floor: p%.1f -> p%.1f (40 %% dry), dry August p%.1f -> p%.1f; low_flow_stats ok" % (
        p_plain, p_floor, 100.0 * 289.5 / 300, 100.0 * 4.5 / 15))


def test_joint_objective_recovers_f_and_kgw():
    """calibration review fix 1 (9 Sep 2026): f and k_gw were confounded at the fixed k_gw = 45 d (51 of 126 MERRA-2 basins
    at the lower bound 0.20).  With a synthetic raw series X and a target made from X with a known (f*, k_gw*) on the
    grid, the joint grid search recovers (f*, k_gw*) exactly (J = 0) for interior and for bound values, where the f-only
    search at k_gw = 45 d ends at the bound with a non-zero objective; the fixed inflow U shifts the optimum when it is
    ignored, and the tie-break prefers the default k_gw."""
    rng = np.random.default_rng(5)
    n = 6000; X = rng.gamma(0.3, 2.0, n)
    f_grid = np.round(np.arange(0.20, 1.0 + 1e-9, 0.05), 6); kgw_grid = SR.KGW_GRID_DEFAULT
    slow = [R.local_response(X, k) for k in kgw_grid]
    for f_true, k_true in ((0.60, 90.0), (0.20, 120.0), (0.35, 20.0), (1.0, 45.0)):
        kt = list(kgw_grid).index(k_true)
        target = 3.0 * (f_true * X + (1 - f_true) * slow[kt])
        r1g, r2g = SR.fdc_log_ratios(target)
        J, R1, R2 = SR.joint_objective(X, slow, None, 3.0, f_grid, kgw_grid, r1g, r2g)
        k, j = SR.pick_best_joint(J, f_grid, kgw_grid)
        if f_true < 1.0:
            assert abs(f_grid[j] - f_true) < 1e-9 and kgw_grid[k] == k_true and J[k, j] < 1e-20, (f_true, k_true, f_grid[j], kgw_grid[k], J[k, j])
        else:                                        # f = 1: every k_gw row gives the same series, the tie-break takes the default 45 d
            assert abs(f_grid[j] - 1.0) < 1e-9 and kgw_grid[k] == SR.KGW_DEFAULT and J[k, j] < 1e-20
        # f-only search at the fixed 45 d (the old structure): bound or wrong f with a positive objective when k_gw* != 45
        if k_true != 45.0:
            j45 = int(np.argmin(J[2])); assert J[2, j45] > 1e-4, J[2, j45]
    # ephemeral target (Q95 at the floor): only Q5/Q50 is fitted and k_gw stays at the default row
    Xe = X.copy(); Xe[rng.random(n) < 0.3] = 0.0                       # 30 % dry days
    target = Xe * 2.0
    q5, q50, q95, m, fl95, fl50 = SR.fdc_quantiles(target)
    assert fl95 and not fl50 and q95 == 1e-3 * m
    r1g, r2g = SR.fdc_log_ratios(target)
    slow_e = [R.local_response(Xe, k) for k in kgw_grid]
    Je, _, _ = SR.joint_objective(Xe, slow_e, None, 2.0, f_grid, kgw_grid, r1g, r2g, use_q50q95=False)
    k, j = SR.pick_best_joint(Je, f_grid, kgw_grid, ephemeral=True)
    assert kgw_grid[k] == SR.KGW_DEFAULT and abs(f_grid[j] - 1.0) < 1e-9 and Je[k, j] < 1e-20
    # a fixed corrected inflow U changes the optimum: fitting on X + U with U from another basin's (f, k_gw)
    U = 1.5 * (0.3 * X[::-1] + 0.7 * R.local_response(X[::-1], 90.0))
    target = 3.0 * (0.6 * X + 0.4 * slow[4]) + U
    r1g, r2g = SR.fdc_log_ratios(target)
    J, _, _ = SR.joint_objective(X, slow, U, 3.0, f_grid, kgw_grid, r1g, r2g)
    k, j = SR.pick_best_joint(J, f_grid, kgw_grid)
    assert abs(f_grid[j] - 0.6) < 1e-9 and kgw_grid[k] == 90.0 and J[k, j] < 1e-20
    J0, _, _ = SR.joint_objective(X, slow, None, 3.0, f_grid, kgw_grid, r1g, r2g)     # U ignored: another optimum, positive J
    k0, j0 = SR.pick_best_joint(J0, f_grid, kgw_grid)
    assert J0[k0, j0] > 1e-6 and (f_grid[j0] != 0.6 or kgw_grid[k0] != 90.0)
    print("  joint (f, k_gw) grid recovers (0.60, 90), (0.20, 120), (0.35, 20), (1.0, default); ephemeral fits Q5/Q50 only; U matters ok")


if __name__ == "__main__":
    t0 = time.time()
    tests = [test_external_inflow_estimate, test_edge_rule_v1b_vs_v1, test_v1_table_reproduced_in_v1_mode, test_percentile_floored_and_low_flow,
             test_joint_objective_recovers_f_and_kgw]
    failed = 0
    for t in tests:
        try:
            print(t.__name__); t()
        except Exception as e:
            failed += 1
            import traceback; traceback.print_exc()
            print("  FAILED", t.__name__, e)
    print("%d/%d tests passed in %.1f s" % (len(tests) - failed, len(tests), time.time() - t0))
    sys.exit(1 if failed else 0)
