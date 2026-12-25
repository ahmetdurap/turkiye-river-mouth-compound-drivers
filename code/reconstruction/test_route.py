"""test_route.py - unit tests of route.py on a synthetic 12-reach network.

Layout (arrows = NEXT_DOWN):
    H1 -> M1,  H2 -> M1                (two headwaters of the main stem)
    M1 -> M2 -> M3 -> 0                (3-reach main stem, M3 = outlet)
    A1 -> A2 -> A3 -> M2               (tributary A joins at M2)
    B1 -> B2 -> B3 -> M3               (tributary B joins at M3)
    X1 -> 99999 (not in the file)      (reach draining out of the box)
plus chain / star networks built by chain_network() for the regression tests of the review fixes:
    daily-mean reservoir (delay = tau, exact daily mean), 100 x 3 km chain, streamed store (working set),
    ERA5 loader memory, ERA5 loader gap truncation (partial years 2024-2026), slope_ref default and v_mode fallback,
    run_member end to end, bias correction (s, f, k_gw),
    f = 1 scale file flagged as multiplicative only (Phase 1b review finding 2; the edge rule of finding 1 is tested in
    test_scale_rules.py), per-reach k_gw from the scale file and the exact sequential decomposition of the corrected
    outlet series (calibration review of 9 Sep 2026, findings 1 and 2), and the per-reach slow-store residence time of
    design spec 2.4 (9 Sep 2026, 15:10): kgw 45 / 180 d honoured (slow delays 45 and 180 d), scalar fallback, missing
    key, k_gw provenance in params_json and the coefficient cache.

Run:  python "<P1_ROOT>/code/test_route.py"
"""
import os, sys, tempfile, time, json, warnings, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.signal import lfilter
import route as R

NAMES = ["H1", "H2", "M1", "M2", "M3", "A1", "A2", "A3", "B1", "B2", "B3", "X1"]
IDS = {nm: 1000 + k for k, nm in enumerate(NAMES)}
DOWN = {"H1": "M1", "H2": "M1", "M1": "M2", "M2": "M3", "M3": None, "A1": "A2", "A2": "A3", "A3": "M2",
        "B1": "B2", "B2": "B3", "B3": "M3", "X1": "OUT"}
LEN = {"H1": 4.0, "H2": 6.0, "M1": 20.0, "M2": 35.0, "M3": 60.0, "A1": 3.0, "A2": 12.0, "A3": 25.0,
       "B1": 2.0, "B2": 9.0, "B3": 40.0, "X1": 15.0}
CATCH = {"H1": 30.0, "H2": 45.0, "M1": 20.0, "M2": 60.0, "M3": 80.0, "A1": 25.0, "A2": 35.0, "A3": 50.0,
         "B1": 15.0, "B2": 22.0, "B3": 70.0, "X1": 120.0}
T = 2000
PAR = dict(v=1.0, k_loc=0.5, store_min_upland=100.0, spinup_days=365)


def synthetic_network(perm=None):
    nm = list(NAMES) if perm is None else [NAMES[k] for k in perm]
    hy = np.array([IDS[x] for x in nm], dtype=np.int64)
    nd = np.array([0 if DOWN[x] is None else (99999 if DOWN[x] == "OUT" else IDS[DOWN[x]]) for x in nm], dtype=np.int64)
    catch = np.array([CATCH[x] for x in nm]); length = np.array([LEN[x] for x in nm])
    upland = np.array([sum(CATCH[y] for y in upstream_set(x)) for x in nm])   # own + all upstream catchments
    main = np.array([IDS["X1"] if x == "X1" else IDS["M3"] for x in nm], dtype=np.int64)
    net = R.Network(hyriv=hy, next_down=nd, catch=catch, upland=upland, length=length, main_riv=main,
                    x0=np.arange(len(nm)) * 0.1 + 30.0, y0=np.full(len(nm), 38.0), x1=np.arange(len(nm)) * 0.1 + 30.05,
                    y1=np.full(len(nm), 38.02))
    return net, nm


def row(net, name):
    return int(net.pos([IDS[name]])[0])


def upstream_set(name):
    s = {name}
    changed = True
    while changed:
        changed = False
        for c in NAMES:
            if DOWN[c] in s and c not in s:
                s.add(c); changed = True
    return s


def path_to_outlet(name):
    p = [name]
    while DOWN[p[-1]] not in (None, "OUT"):
        p.append(DOWN[p[-1]])
    return p


def chain_network(n, length_km, slope=None):
    """n reaches in a chain: row k drains into row k+1, the last row is the outlet (hyriv 1..n)."""
    hy = np.arange(1, n + 1, dtype=np.int64); nd = np.r_[hy[1:], 0]
    return R.Network(hyriv=hy, next_down=nd, catch=np.ones(n), upland=np.arange(1, n + 1, dtype=np.float64),
                     length=np.full(n, float(length_km)), slope=slope)


def impulse_stats(h, t0):
    """(volume, mean delay in days relative to t0, min value) of an outlet response h."""
    h = np.asarray(h, dtype=np.float64); vol = h.sum()
    return vol, (np.arange(len(h)) * h).sum() / vol - t0, h.min()


# ----------------------------------------------------------------------------------------------- tests
def test_topology_and_postorder():
    net, nm = synthetic_network()
    assert net.idx_down[row(net, "M3")] == -1 and net.idx_down[row(net, "X1")] == -1, "outlet / out-of-box roots"
    assert net.idx_down[row(net, "A3")] == row(net, "M2")
    assert sorted(net.children(row(net, "M3")).tolist()) == sorted([row(net, "M2"), row(net, "B3")])
    roots = set(net.roots().tolist()); assert roots == {row(net, "M3"), row(net, "X1")}
    order, depth = R.postorder(net)
    assert len(order) == net.n and len(set(order.tolist())) == net.n
    seen = set()
    for i in order.tolist():                      # every child before its parent
        for c in net.children(i).tolist():
            assert c in seen, "child after parent"
        seen.add(i)
    # sub-tree of a child finished before the next child: between the first and last visit of a sub-tree
    pos = {int(i): k for k, i in enumerate(order)}
    for x in NAMES:
        sub = [pos[row(net, y)] for y in upstream_set(x)]
        assert max(sub) - min(sub) + 1 == len(sub), "sub-tree of %s interleaved" % x
    assert depth.max() == 5, depth.max()        # longest path A1 -> A2 -> A3 -> M2 -> M3 (root level = 1)
    print("  topology / post-order ok, max depth", depth.max())


def test_mass_conservation():
    rng = np.random.default_rng(1)
    net, nm = synthetic_network()
    base = rng.uniform(0.5, 3.0, net.n)                          # stationary input: constant + weak noise
    qloc = {i: R.local_response(base[i] * (1.0 + 0.2 * rng.standard_normal(T)), PAR["k_loc"]) for i in range(net.n)}
    res = R.route(net, lambda i: qloc[i], T, PAR, store=np.ones(net.n, bool))
    Q = res["Q"]; sp = PAR["spinup_days"]
    assert res["max_frontier"] <= res["depth"].max()
    for x in NAMES:
        r = row(net, x); k = int(np.where(res["rows"] == r)[0][0])
        expect = np.mean([qloc[row(net, y)][sp:].mean() for y in upstream_set(x)]) * len(upstream_set(x))
        got = Q[k, sp:].mean()
        assert abs(got - expect) / expect < 1e-3, (x, got, expect)
    # strictly constant input: exact after spin-up
    qc = {i: np.full(T, base[i]) for i in range(net.n)}
    res = R.route(net, lambda i: qc[i], T, PAR, store=np.ones(net.n, bool))
    k = int(np.where(res["rows"] == row(net, "M3"))[0][0])
    assert abs(res["Q"][k, sp:].mean() / sum(base[row(net, y)] for y in upstream_set("M3")) - 1) < 1e-6
    # accumulated catchment equals upland
    assert np.allclose(res["cacc"], net.upland)
    print("  mass conservation ok (rel. err < 1e-3, stationary input; exact for constant input)")


def test_impulse_delay():
    """mean delay of a unit impulse at the outlet == k_loc + sum of tau along the path (delays add, unit volume,
    non-negative response); the former end-of-day filter retained only sum a/(1-a)."""
    net, nm = synthetic_network()
    for k_loc in (0.0, 0.5):
        par = dict(PAR, k_loc=k_loc)
        tau, a = R.channel_coefficients(net, par)
        for src in ["A1", "B1", "H1"]:
            imp = np.zeros(T); imp[10] = 1.0                      # unit impulse (before the local reservoir)
            qloc = {i: np.zeros(T) for i in range(net.n)}
            qloc[row(net, src)] = R.local_response(imp, k_loc)
            res = R.route(net, lambda i: qloc[i], T, par, store=np.ones(net.n, bool), dtype=np.float64)
            k = int(np.where(res["rows"] == row(net, "M3"))[0][0])
            vol, delay, hmin = impulse_stats(res["Q"][k], 10.0)
            assert abs(vol - 1.0) < 1e-9, vol                     # unit volume arrives
            assert hmin >= -1e-15, hmin                            # non-negative taps
            path = [row(net, y) for y in path_to_outlet(src)]
            sum_tau = sum(tau[p] for p in path)                    # continuous travel time along the path
            assert abs(delay - (k_loc + sum_tau)) < 1e-6, (src, k_loc, delay, k_loc + sum_tau)
            legacy = sum(a[p] / (1.0 - a[p]) for p in path)        # what the end-of-day scheme retained
            print("  impulse from %s, k_loc %.1f: delay %.4f d = k_loc + sum tau (%d reaches); legacy scheme %.4f d" % (
                src, k_loc, delay, len(path), legacy + (np.exp(-1 / k_loc) / (1 - np.exp(-1 / k_loc)) if k_loc > 0 else 0.0)))
    print("  impulse / delay ok")


# ----------------------------------------------------------------------------------------------- review fixes
def _daily_mean_numeric(I, tau, nsub=4000):
    """daily mean outflow of dQ/dt = (I - Q)/tau, inflow constant over each day, RK4 sub-steps + trapezoid mean."""
    dt = 1.0 / nsub; Q = 0.0; out = np.zeros(len(I))
    for t in range(len(I)):
        s = 0.0; It = float(I[t])
        for _ in range(nsub):
            k1 = (It - Q) / tau; k2 = (It - (Q + 0.5 * dt * k1)) / tau
            k3 = (It - (Q + 0.5 * dt * k2)) / tau; k4 = (It - (Q + dt * k3)) / tau
            Qn = Q + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
            s += 0.5 * (Q + Qn) * dt; Q = Qn
        out[t] = s
    return out


def test_daily_mean_reservoir_exact():
    """fix 1 (numerics / hydrology blocker): reservoir_coefficients is the exact daily MEAN outflow of the linear
    reservoir dS/dt = I - S/tau under piecewise-constant daily inflow (checked against a sub-daily RK4 integration),
    with unit gain, mean delay exactly tau and non-negative taps for tau from 1e-4 to 1e3 d."""
    rng = np.random.default_rng(11)
    for tau in (0.044, 0.5, 1.0, 3.0):
        b0, b1, a = R.reservoir_coefficients(tau)
        assert abs(a - np.exp(-1.0 / tau)) < 1e-15 and b0 >= 0 and b1 >= 0 and abs(b0 + b1 - (1 - a)) < 1e-14
        I = rng.uniform(0.0, 5.0, 25)
        got = lfilter([b0, b1], [1.0, -a], I)
        ref = _daily_mean_numeric(I, tau)
        assert np.allclose(got, ref, rtol=0, atol=2e-5), (tau, np.abs(got - ref).max())
    taus = np.logspace(-4, 3, 300)
    b0, b1, a = R.reservoir_coefficients(taus)
    assert (b0 >= 0).all() and (b1 >= 0).all() and np.allclose(b0 + b1, 1 - a, rtol=0, atol=1e-14)
    delay = (b1 + a) / (1 - a)                    # H'(1)/H(1) of H(w) = (b0 + b1 w)/(1 - a w)
    assert np.allclose(delay, taus, rtol=1e-9), np.abs(delay / taus - 1).max()
    # fractional-lag limit for short reaches (tau = 0.044 d = 3.8 km at 1 m/s): [1 - tau, tau] to 1e-9
    b0s, b1s, a_s = R.reservoir_coefficients(0.044)
    assert abs(b0s - (1 - 0.044)) < 1e-9 and abs(b1s - 0.044) < 1e-9 and a_s < 1e-9
    # pass-through and local_response consistency
    assert R.reservoir_coefficients(0.0) == (1.0, 0.0, 0.0) and R.reservoir_coefficients(-1.0) == (1.0, 0.0, 0.0)
    x = rng.standard_normal(300)
    assert np.array_equal(R.local_response(x, 0.0), x)
    b0, b1, a = R.reservoir_coefficients(0.5)
    assert np.allclose(R.local_response(x, 0.5), lfilter([b0, b1], [1, -a], x), rtol=0, atol=1e-15)
    imp = np.zeros(200); imp[0] = 1
    h = R.local_response(imp, 0.5)
    assert abs(h.sum() - 1) < 1e-12 and abs((np.arange(200) * h).sum() - 0.5) < 1e-12 and h.min() >= 0
    print("  daily-mean reservoir: exact vs RK4 (atol 2e-5), unit gain, delay == tau, taps >= 0 on tau 1e-4..1e3 ok")


def test_delay_adds_along_short_chain():
    """fix 1/2/5: 100 reaches of 3 km (real Seyhan median 3.8 km) at v = 1 m/s: the impulse delay at the outlet is the
    summed travel time 100*3000/86400 = 3.472 d (+ k_loc); halving v doubles it; the end-of-day scheme kept < 0.01 d.
    Also the reviewers' 3-reach chains 5/10/20 km and 50/100/200 km."""
    for n, L in ((100, 3.0), (3, [5.0, 10.0, 20.0]), (3, [50.0, 100.0, 200.0])):
        net = chain_network(n, 1.0)
        net.length = np.asarray(np.broadcast_to(np.asarray(L, dtype=np.float64), (n,)), dtype=np.float64)
        Tn = 600; t0 = 20
        for k_loc in (0.0, 0.5):
            par = dict(v=1.0, k_loc=k_loc)
            tau, a = R.channel_coefficients(net, par)
            imp = np.zeros(Tn); imp[t0] = 1.0
            q0 = R.local_response(imp, k_loc)
            qloc = {i: (q0 if i == 0 else np.zeros(Tn)) for i in range(n)}
            res = R.route(net, lambda i: qloc[i], Tn, par, store=np.ones(n, bool), dtype=np.float64)
            vol, delay, hmin = impulse_stats(res["Q"][int(np.where(res["rows"] == n - 1)[0][0])], t0)
            expect = k_loc + tau.sum()
            assert abs(vol - 1) < 1e-9 and hmin >= -1e-15, (vol, hmin)
            assert abs(delay - expect) < 1e-6, (n, L, k_loc, delay, expect)
            res2 = R.route(net, lambda i: qloc[i], Tn, dict(par, v=0.5), store=np.ones(n, bool), dtype=np.float64)
            vol2, delay2, _ = impulse_stats(res2["Q"][int(np.where(res2["rows"] == n - 1)[0][0])], t0)
            assert abs(delay2 - (k_loc + 2 * tau.sum())) < 1e-6, (delay2, k_loc + 2 * tau.sum())
            if n == 100:
                legacy = float((a / (1 - a)).sum())
                assert legacy < 0.01, legacy                       # documents the regression that was fixed
                print("  100 x 3 km chain, k_loc %.1f: delay %.4f d == k_loc + sum tau %.4f d (v = 0.5: %.4f d); "
                      "end-of-day scheme would keep %.2e d" % (k_loc, delay, expect, delay2, legacy))
    print("  delays add along short chains ok")


def test_streamed_store_working_set():
    """fix 3 (code blocker): the store is streamed through a file handle instead of a w+ memmap.  A 1501 x 17014
    float32 store (~98 MB) must not grow the working set by more than a quarter of its size; the result is a
    read-only memmap, identical to the in-memory route and loadable with np.load."""
    n_head = 1500; Tn = 17014
    hy = np.arange(1, n_head + 2, dtype=np.int64); nd = np.r_[np.full(n_head, hy[-1]), 0]      # star: heads -> outlet
    net = R.Network(hyriv=hy, next_down=nd, catch=np.ones(n_head + 1), upland=np.r_[np.ones(n_head), n_head + 1.0],
                    length=np.full(n_head + 1, 5.0))
    rng = np.random.default_rng(2); base = rng.uniform(0.5, 2.0, net.n)
    qloc = lambda i: np.full(Tn, base[i])
    tmp = os.path.join(tempfile.gettempdir(), "route_stream_%d.npy" % os.getpid())
    R.route(chain_network(3, 5.0), lambda i: np.ones(50), 50, PAR, store=np.ones(3, bool))   # warm-up allocations
    ws0 = R.rss_mb()
    res = R.route(net, qloc, Tn, PAR, store=np.ones(net.n, bool), out_path=tmp)
    ws1 = R.rss_mb()
    Q = res["Q"]; size_mb = net.n * Tn * 4 / 2 ** 20
    assert isinstance(Q, np.memmap) and Q.mode == "r" and Q.shape == (net.n, Tn) and Q.dtype == np.float32
    assert os.path.getsize(tmp) >= net.n * Tn * 4 + 64
    if ws0 is not None and ws1 is not None:
        assert ws1 - ws0 < 0.25 * size_mb, ("working set grew %.0f MB for a %.0f MB store" % (ws1 - ws0, size_mb))
        print("  streamed store %.0f MB: working set %.0f -> %.0f MB (+%.0f)" % (size_mb, ws0, ws1, ws1 - ws0))
    ref = R.route(net, qloc, Tn, PAR, store=np.ones(net.n, bool))
    assert np.array_equal(res["rows"], ref["rows"])
    for k in (0, 7, net.n // 2, net.n - 1):
        assert np.array_equal(np.asarray(Q[k]), ref["Q"][k])
    del Q, res
    Q2 = np.load(tmp, mmap_mode="r"); assert Q2.shape == (net.n, Tn) and Q2.dtype == np.float32
    assert np.array_equal(np.asarray(Q2[-1]), ref["Q"][-1]); del Q2
    os.remove(tmp)
    # empty store still leaves a valid file
    tmp0 = tmp.replace(".npy", "_empty.npy")
    r0 = R.route(net, qloc, 50, PAR, store=np.zeros(net.n, bool), out_path=tmp0)
    assert r0["Q"].shape == (0, 50) and np.load(tmp0).shape == (0, 50); os.remove(tmp0)
    print("  streamed store / read-only memmap ok")


def test_era5_loader_bounded_memory():
    """fix 4 (code major): the ERA5 loader slices every yearly file to the land cells before concatenating.  Five
    synthetic years on the real 56 x 89 grid (40 % land; sea = 0 as in the real files; 2 % NaN cells; one day
    duplicated between consecutive files): tracemalloc peak < 1.1 full-grid copies (the old loader needed > 2:
    parts list + concatenate + de-duplication copy), dates unique and contiguous, first occurrence kept, land
    values reproduced."""
    import tracemalloc
    nlat, nlon = 56, 89
    lat = 47.875 - 0.25 * np.arange(nlat); lon = 23.375 + 0.25 * np.arange(nlon)
    rng = np.random.default_rng(4)
    land = rng.random((nlat, nlon)) < 0.4
    nan_cells = rng.random((nlat, nlon)) < 0.02
    d = tempfile.mkdtemp(prefix="era5_test_")
    truth = []; all_dates = []; n_full = 0
    for y in range(2001, 2006):
        dates = np.arange("%d-01-01" % y, "%d-01-01" % (y + 1), dtype="datetime64[D]")
        if y > 2001:                                             # duplicate of the previous year's last day
            dates = np.r_[np.datetime64("%d-12-31" % (y - 1)), dates]
        a = np.zeros((len(dates), nlat, nlon), np.float32)
        a[:, land] = rng.gamma(0.5, 1.0, (len(dates), int(land.sum()))).astype(np.float32)
        a[:, nan_cells] = np.nan
        np.savez(os.path.join(d, "era5_sro_daily_%d.npz" % y), sro=a, dates=dates.astype(str), lat=lat, lon=lon)
        truth.append(a); all_dates.append(dates); n_full += len(dates)
    full_copy = n_full * nlat * nlon * 4
    tracemalloc.start()
    mem = R.load_member("era5", path=d, verbose=False)
    cur, peak = tracemalloc.get_traced_memory(); tracemalloc.stop()
    exp_land = land & ~nan_cells
    assert mem.ro.shape == (int(exp_land.sum()), 1826) and mem.dates[0] == np.datetime64("2001-01-01") \
        and mem.dates[-1] == np.datetime64("2005-12-31") and "already" in mem.units_note
    ref = np.concatenate(truth, axis=0); dd = np.concatenate(all_dates)
    u, first = np.unique(dd, return_index=True)
    ref = ref[first][:, exp_land].T
    assert np.array_equal(mem.ro, ref)
    assert np.allclose(mem.cell_lon, np.meshgrid(lon, lat)[0][exp_land]) and np.allclose(mem.cell_lat, np.meshgrid(lon, lat)[1][exp_land])
    del truth, ref
    shutil.rmtree(d, ignore_errors=True)
    assert peak < 1.1 * full_copy, ("peak %.1f MB vs full-grid copy %.1f MB" % (peak / 2 ** 20, full_copy / 2 ** 20))
    print("  era5 loader: peak %.1f MB for a %.1f MB full-grid record (final land array %.1f MB), dedupe ok" % (
        peak / 2 ** 20, full_copy / 2 ** 20, mem.ro.nbytes / 2 ** 20))


def test_era5_loader_truncates_at_gap():
    """fix of 8 Sep 2026 (ERA5 national run): the real cache has partial years 2024-2026 (Jan-Jul), so the unique days
    have gaps and Member() refused the record ('not contiguous daily').  Synthetic files on the real grid: 2001 full,
    2002 Jan-Jul, 2003 Jan-Mar, 2004 Jan-Feb (two gaps) -> the loader keeps the leading contiguous block
    2001-01-01 .. 2002-07-31 (577 days), lists the 150 dropped days (90 + 60) in the note, reproduces the kept land values
    bitwise and the sea = 0 cells are not land; a gap-free record is unchanged (no note, all days)."""
    nlat, nlon = 56, 89
    lat = 47.75 - 0.25 * np.arange(nlat); lon = 23.5 + 0.25 * np.arange(nlon)
    rng = np.random.default_rng(11)
    land = rng.random((nlat, nlon)) < 0.5
    spans = {2001: ("2001-01-01", "2002-01-01"), 2002: ("2002-01-01", "2002-08-01"), 2003: ("2003-01-01", "2003-04-01"),
             2004: ("2004-01-01", "2004-03-01")}
    d = tempfile.mkdtemp(prefix="era5_gap_")
    truth = {}
    for y, (a0, a1) in spans.items():
        dates = np.arange(a0, a1, dtype="datetime64[D]")
        a = np.zeros((len(dates), nlat, nlon), np.float32)            # sea = 0 convention of the real files
        a[:, land] = rng.gamma(0.5, 1.0, (len(dates), int(land.sum()))).astype(np.float32)
        np.savez(os.path.join(d, "era5_sro_daily_%d.npz" % y), sro=a, dates=dates.astype(str), lat=lat, lon=lon)
        truth[y] = a
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mem = R.load_member("era5", path=d, verbose=False)
    assert mem.n_days == 577 and mem.dates[0] == np.datetime64("2001-01-01") and mem.dates[-1] == np.datetime64("2002-07-31"), (mem.n_days, mem.dates[0], mem.dates[-1])
    assert np.all(np.diff(mem.dates) == np.timedelta64(1, "D"))
    assert "dropped 150 days after the gap at 2002-07-31" in mem.units_note and "2003-01-01..2003-03-31" in mem.units_note \
        and "2004-01-01..2004-02-29" in mem.units_note, mem.units_note
    ref = np.concatenate([truth[2001], truth[2002]], axis=0)[:, land].T
    assert mem.ro.shape == ref.shape and np.array_equal(mem.ro, ref)
    assert mem.ro.shape[0] == int(land.sum())                          # sea cells (all zero) are not land
    # a gap-free subset of the same files loads unchanged
    d2 = tempfile.mkdtemp(prefix="era5_nogap_")
    for y in (2001, 2002):
        shutil.copy(os.path.join(d, "era5_sro_daily_%d.npz" % y), d2)
    mem2 = R.load_member("era5", path=d2, verbose=False)
    assert mem2.n_days == 577 and "dropped" not in mem2.units_note and np.array_equal(mem2.ro, mem.ro)
    shutil.rmtree(d, ignore_errors=True); shutil.rmtree(d2, ignore_errors=True)
    print("  era5 loader keeps the leading contiguous block (577 days), drops 150 days after the first gap, values bitwise ok")


def test_velocity_slope_ref_and_fallback():
    """fix 5 (code major): slope_ref None -> median network slope (median realised v == v; few reaches clipped);
    the old 1e-3 saturates most reaches at v_max; v_mode 'slope' without a slope column warns, falls back to
    'const' and says so in the info."""
    rng = np.random.default_rng(9); n = 1001
    slope = np.exp(np.log(0.013) + 1.0 * rng.standard_normal(n))
    net = chain_network(n, 3.0, slope=slope)
    v, info = R.velocity_info(net, dict(v=1.0, v_mode="slope"))
    assert info["v_mode"] == "slope" and abs(info["slope_ref"] - np.median(slope)) < 1e-12
    assert abs(np.median(v) - 1.0) < 1e-9 and info["frac_at_v_max"] < 0.2 and info["frac_at_v_min"] < 0.2
    assert np.all(v >= 0.3 - 1e-12) and np.all(v <= 3.0 + 1e-12) and abs(info["v_median_realised"] - 1.0) < 1e-9
    v3, info3 = R.velocity_info(net, dict(v=1.0, v_mode="slope", slope_ref=1e-3))
    assert info3["slope_ref"] == 1e-3 and info3["frac_at_v_max"] > 0.5, info3
    tau, a = R.channel_coefficients(net, dict(v=1.0, v_mode="slope"))
    assert np.allclose(tau, 3000.0 / (v * 86400.0))
    res = R.route(net, lambda i: np.ones(30), 30, dict(v=1.0, v_mode="slope"), store=np.zeros(n, bool))
    assert res["v_info"]["v_mode"] == "slope" and np.allclose(res["tau"], tau)
    net0 = chain_network(n, 3.0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        v0, info0 = R.velocity_info(net0, dict(v=1.0, v_mode="slope"))
    assert info0["v_mode"] == "const" and info0["v_mode_requested"] == "slope" and info0["warning"] and len(w) == 1
    assert np.all(v0 == 1.0) and info0["slope_ref"] is None
    vc, infoc = R.velocity_info(net, dict(v=0.8))
    assert infoc["v_mode"] == "const" and np.all(vc == 0.8) and infoc["slope_ref"] is None
    print("  slope_ref default = median slope %.4f (v median %.3f, %.1f %% at v_max; old 1e-3: %.1f %% at v_max); fallback warns ok" % (
        info["slope_ref"], info["v_median_realised"], 100 * info["frac_at_v_max"], 100 * info3["frac_at_v_max"]))


def test_run_member_end_to_end():
    """run_member on a synthetic member + network into a temp dir: streamed .npy loads as a memmap, the index carries
    b0 / b1 / scheme and the effective velocity info (fallback recorded as 'const'), rows equal an in-memory route()."""
    net, nm = synthetic_network()
    dates = np.arange("2000-01-01", "2003-01-01", dtype="datetime64[D]")
    lat = np.array([37.5, 38.0, 38.5]); lon = np.array([30.0, 30.625, 31.25])
    rng = np.random.default_rng(6)
    ro = np.full((len(dates), 3, 3), np.nan, np.float32)
    ro[:, :2, :] = rng.gamma(0.4, 1.0, (len(dates), 2, 3)).astype(np.float32)
    mem = R._grid_to_member("syn", dates, lat, lon, ro, land=np.isfinite(ro[0]))
    d = tempfile.mkdtemp(prefix="routed_test_")
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        R.run_member("syn", [IDS["M3"]], "t1", params=dict(PAR, v_mode="slope"), net=net, mem=mem, out_dir=d)
    Q, idx = R.load_routed("syn", "t1", out_dir=d)
    pj = json.loads(str(idx["params_json"]))
    assert pj["scheme"] == "daily_mean" and pj["v_mode"] == "const" and pj["v_mode_requested"] == "slope" and pj["v_warning"]
    assert str(idx["scheme"]) == "daily_mean" and pj["v_realised"]["median"] == 1.0
    assert isinstance(Q, np.memmap) and Q.shape == (len(idx["hyriv"]), len(dates)) and Q.dtype == np.float32
    b0, b1, a = R.reservoir_coefficients(idx["tau"])
    assert np.allclose(idx["b0"], b0) and np.allclose(idx["b1"], b1) and np.allclose(idx["a"], a)
    cells = mem.cells_for(*net.midpoints()); sel = net.select_basins([IDS["M3"]])
    ref = R.route(net, lambda i: R.local_inflow(net, mem, i, PAR, cells=cells), mem.n_days, PAR, sel=sel)
    assert np.array_equal(ref["hyriv"], idx["hyriv"]) and np.array_equal(np.asarray(Q), ref["Q"])
    assert idx["spinup"][:365].all() and not idx["spinup"][365:].any() and int(idx["n_routed"]) == net.n - 1
    del Q
    shutil.rmtree(d, ignore_errors=True)
    print("  run_member end to end (streamed file, index b0/b1/scheme/v_info) ok")


def test_permutation_invariance():
    rng = np.random.default_rng(7)
    net0, nm0 = synthetic_network()
    q0 = {IDS[x]: R.local_response(rng.uniform(0.5, 3.0) * (1 + 0.3 * rng.random(T)), PAR["k_loc"]) for x in NAMES}
    res0 = R.route(net0, lambda i: q0[int(net0.hyriv[i])], T, PAR, store=np.ones(net0.n, bool))
    Q0 = {int(h): np.array(res0["Q"][k]) for k, h in enumerate(res0["hyriv"])}
    for seed in range(3):
        perm = np.random.default_rng(seed).permutation(len(NAMES))
        net1, nm1 = synthetic_network(perm)
        res1 = R.route(net1, lambda i: q0[int(net1.hyriv[i])], T, PAR, store=np.ones(net1.n, bool))
        for k, h in enumerate(res1["hyriv"]):
            assert np.allclose(res1["Q"][k], Q0[int(h)], rtol=1e-6, atol=1e-9), ("permutation changed", h)
    print("  permutation invariance ok")


def test_store_subset_and_memmap():
    rng = np.random.default_rng(3)
    net, nm = synthetic_network()
    q = {i: R.local_response(rng.uniform(0.5, 3.0) * (1 + 0.3 * rng.random(T)), PAR["k_loc"]) for i in range(net.n)}
    full = R.route(net, lambda i: q[i], T, PAR, store=np.ones(net.n, bool))
    # default store rule: upland >= 100 km2
    dflt = R.route(net, lambda i: q[i], T, PAR)
    assert set(dflt["hyriv"].tolist()) == {IDS[x] for x in NAMES if net.upland[row(net, x)] >= 100}
    # explicit subset written through open_memmap
    st = np.zeros(net.n, bool); st[[row(net, "M3"), row(net, "A3")]] = True
    tmp = os.path.join(tempfile.gettempdir(), "route_test_%d.npy" % os.getpid())
    sub = R.route(net, lambda i: q[i], T, PAR, store=st, out_path=tmp)
    assert sub["Q"].shape == (2, T) and set(sub["hyriv"].tolist()) == {IDS["M3"], IDS["A3"]}
    for k, h in enumerate(sub["hyriv"]):
        kf = int(np.where(full["hyriv"] == h)[0][0])
        assert np.array_equal(np.asarray(sub["Q"][k]), np.asarray(full["Q"][kf]))
    del sub
    Qm = np.load(tmp, mmap_mode="r"); assert Qm.shape == (2, T) and Qm.dtype == np.float32
    del Qm; os.remove(tmp)
    print("  store subset / memmap ok")


def test_out_of_box_and_basin_selection():
    rng = np.random.default_rng(5)
    net, nm = synthetic_network()
    q = {i: np.full(T, 1.0 + i) for i in range(net.n)}
    res = R.route(net, lambda i: q[i], T, PAR, store=np.ones(net.n, bool))
    k = int(np.where(res["rows"] == row(net, "X1"))[0][0])
    sp = PAR["spinup_days"]
    assert abs(res["Q"][k, sp:].mean() - q[row(net, "X1")][sp:].mean()) < 1e-6   # routed, nothing lost / added
    # basin selection by MAIN_RIV: X1 alone, then the main basin without X1
    sel = net.select_basins([IDS["X1"]]); assert sel.sum() == 1 and sel[row(net, "X1")]
    r1 = R.route(net, lambda i: q[i], T, PAR, sel=sel, store=np.ones(net.n, bool))
    assert r1["n_routed"] == 1 and r1["hyriv"].tolist() == [IDS["X1"]]
    sel = net.select_basins([IDS["M3"]]); assert sel.sum() == net.n - 1
    r2 = R.route(net, lambda i: q[i], T, PAR, sel=sel, store=np.ones(net.n, bool))
    assert r2["n_routed"] == net.n - 1 and IDS["X1"] not in r2["hyriv"].tolist()
    # partial selection (sub-tree cut at A3): A3 becomes a root, downstream inflow is not added
    sel = np.zeros(net.n, bool); sel[[row(net, x) for x in ("A1", "A2", "A3")]] = True
    r3 = R.route(net, lambda i: q[i], T, PAR, sel=sel, store=sel)
    k = int(np.where(r3["hyriv"] == IDS["A3"])[0][0])
    assert abs(r3["Q"][k, sp:].mean() - sum(q[row(net, x)][0] for x in ("A1", "A2", "A3"))) < 1e-6
    print("  out-of-box reach / basin selection ok")


def test_member_cells_and_units():
    # synthetic member: two land cells, runoff in kg m-2 s-1 -> detected and converted to mm/day
    dates = np.arange("2000-01-01", "2000-01-11", dtype="datetime64[D]")
    lat = np.array([37.5, 38.0, 38.5]); lon = np.array([30.0, 30.625])
    ro = np.full((10, 3, 2), np.nan, np.float32)
    ro[:, 0, 0] = 2.0e-6; ro[:, 2, 1] = 4.0e-6                 # kg m-2 s-1 ~ 0.17 / 0.35 mm/day
    mem = R._grid_to_member("syn", dates, lat, lon, ro, land=np.isfinite(ro[0]))
    assert mem.ro.shape == (2, 10) and "x86400" in mem.units_note
    assert np.allclose(mem.ro[:, 0], [2.0e-6 * 86400, 4.0e-6 * 86400])
    c = mem.cells_for([30.1, 30.7], [37.6, 38.6]); assert c.tolist() == [0, 1]
    # already mm/day: untouched
    mem2 = R._grid_to_member("syn2", dates, lat, lon, ro * np.float32(86400.0), land=np.isfinite(ro[0]))
    assert "already" in mem2.units_note and np.allclose(mem2.ro, mem.ro)
    # local_inflow: mm/day * km2 -> m3/s with scale
    net, nm = synthetic_network()
    cells = np.zeros(net.n, np.int64)
    par = dict(PAR, k_loc=0.0)
    q = R.local_inflow(net, mem, row(net, "M3"), par, scale=np.full(net.n, 2.0), cells=cells)
    assert np.allclose(q, 2.0e-6 * 86400 * CATCH["M3"] * 1e6 / 1000 / 86400 * 2.0)
    print("  member cells / units / local inflow ok")


def test_driver_refuses_existing_tag():
    """10_run_routing.py exits with code 2 and touches nothing when Q_<member>_<tag>.npy (or its index) already exists
    in --out-dir (every output version is kept); the check runs before any data is loaded, so the call is quick."""
    import subprocess
    drv = os.path.join(os.path.dirname(os.path.abspath(__file__)), "10_run_routing.py")
    d = tempfile.mkdtemp(prefix="routed_dup_")
    p = os.path.join(d, "Q_merra2_dup.npy"); np.save(p, np.zeros((2, 3), np.float32))
    st0 = os.stat(p)
    r = subprocess.run([sys.executable, drv, "--member", "merra2", "--basins", "20681925", "--tag", "dup", "--out-dir", d],
                       capture_output=True, text=True, timeout=300)
    assert r.returncode == 2 and "REFUSED" in r.stdout, (r.returncode, r.stdout[-300:], r.stderr[-300:])
    assert os.stat(p).st_size == st0.st_size and not os.path.exists(os.path.join(d, "Q_merra2_dup_index.npz"))
    assert sorted(os.listdir(d)) == ["Q_merra2_dup.npy"], os.listdir(d)
    shutil.rmtree(d, ignore_errors=True)
    print("  driver refuses an existing tag (exit 2, nothing written) ok")


# ----------------------------------------------------------------------------------------------- bias correction
def _spiky(rng, n, period=None):
    """non-negative spiky series: mostly small values with a few large peaks (gamma with shape 0.3); period given ->
    one period drawn and tiled (periodic input: after spin-up the filtered output is periodic with the same mean)."""
    if period is None:
        return rng.gamma(0.3, 2.0, n)
    return np.tile(rng.gamma(0.3, 2.0, period), n // period)


def _synthetic_member_for_bias(net):
    dates = np.arange("2000-01-01", "2006-01-01", dtype="datetime64[D]")
    lat = np.array([37.5, 38.0, 38.5]); lon = np.array([30.0, 30.625, 31.25])
    rng = np.random.default_rng(21)
    ro = np.full((len(dates), 3, 3), np.nan, np.float32)
    ro[:, :2, :] = rng.gamma(0.3, 2.0, (len(dates), 2, 3)).astype(np.float32)
    return R._grid_to_member("syn", dates, lat, lon, ro, land=np.isfinite(ro[0]))


def test_bias_f1_identical_to_no_scale():
    """bias correction (1): f = 1 reproduces the run without a scale file bitwise (s = 1), and s = 2 with f = 1 is
    bitwise the old single-multiplier scale file (key 'scale'); the driver path run_member -> load_scale -> local_inflow
    is exercised end to end, ids in the file in a different order and one id absent (gets s = f = 1)."""
    net, nm = synthetic_network(); mem = _synthetic_member_for_bias(net)
    d = tempfile.mkdtemp(prefix="routed_bias_")
    par = dict(PAR, k_gw=45.0)
    # (a) no scale file vs file with s = 1, f = 1 (shuffled ids, one absent, one foreign id)
    R.run_member("syn", "all", "ref", params=par, net=net, mem=mem, out_dir=d)
    rng = np.random.default_rng(3); perm = rng.permutation(net.n)[:-1]
    hy = np.r_[net.hyriv[perm], 424242]
    np.savez(os.path.join(d, "scale_f1.npz"), hyriv=hy, s=np.ones(len(hy)), f=np.ones(len(hy)))
    R.run_member("syn", "all", "f1", params=par, scale_file=os.path.join(d, "scale_f1.npz"), net=net, mem=mem, out_dir=d)
    Q0, i0 = R.load_routed("syn", "ref", out_dir=d); Q1, i1 = R.load_routed("syn", "f1", out_dir=d)
    assert np.array_equal(i0["hyriv"], i1["hyriv"]) and np.array_equal(np.asarray(Q0), np.asarray(Q1)), "f = 1 changed the result"
    assert np.all(i1["s"] == 1.0) and np.all(i1["f"] == 1.0) and float(i1["k_gw"]) == 45.0
    pj = json.loads(str(i1["params_json"])); si = pj["scale_info"]
    assert si["n_matched"] == net.n - 1 and si["n_file"] == net.n and pj["k_gw"] == 45.0 and si["file"].endswith("scale_f1.npz")
    assert abs(si["s_mean_net"] - 1.0) < 1e-15 and abs(si["f_mean_net"] - 1.0) < 1e-15
    pj0 = json.loads(str(i0["params_json"]))
    assert pj0["scale_info"]["n_matched"] == 0 and pj0["bias_correction"].startswith("none")
    assert "s" in i0 and np.all(i0["s"] == 1.0) and np.all(i0["f"] == 1.0)
    # (b) s = 2 everywhere: new keys (s, f = 1) bitwise equal to the legacy key 'scale' and to the in-memory route
    np.savez(os.path.join(d, "scale_s2_new.npz"), hyriv=net.hyriv, s=np.full(net.n, 2.0), f=np.ones(net.n))
    np.savez(os.path.join(d, "scale_s2_old.npz"), hyriv=net.hyriv, scale=np.full(net.n, 2.0))
    R.run_member("syn", "all", "s2new", params=par, scale_file=os.path.join(d, "scale_s2_new.npz"), net=net, mem=mem, out_dir=d)
    R.run_member("syn", "all", "s2old", params=par, scale_file=os.path.join(d, "scale_s2_old.npz"), net=net, mem=mem, out_dir=d)
    Qn, iN = R.load_routed("syn", "s2new", out_dir=d); Qo, iO = R.load_routed("syn", "s2old", out_dir=d)
    assert np.array_equal(np.asarray(Qn), np.asarray(Qo)) and np.all(iN["s"] == 2.0) and np.all(iO["f"] == 1.0)
    cells = mem.cells_for(*net.midpoints())
    ref = R.route(net, lambda i: R.local_inflow(net, mem, i, par, scale=np.full(net.n, 2.0), cells=cells), mem.n_days, par)
    assert np.array_equal(np.asarray(Qn), ref["Q"])
    # (c) local_inflow with frac = 1 is bitwise local_inflow without frac; local_corrected(f = 1) is local_response
    for i in range(net.n):
        a0 = R.local_inflow(net, mem, i, par, scale=np.full(net.n, 3.46), cells=cells)
        a1 = R.local_inflow(net, mem, i, par, scale=np.full(net.n, 3.46), cells=cells, frac=np.ones(net.n))
        assert np.array_equal(a0, a1)
    q = _spiky(np.random.default_rng(1), 500)
    assert np.array_equal(R.local_corrected(q, par, f=1.0), R.local_response(q, par["k_loc"]))
    assert np.array_equal(R.local_corrected(q, par, f=1.0, s=3.46), R.local_response(q * 3.46, par["k_loc"]))
    del Q0, Q1, Qn, Qo
    shutil.rmtree(d, ignore_errors=True)
    print("  bias correction: f = 1 bitwise identical to no scale file / legacy 'scale' key; provenance recorded ok")


def test_bias_mean_preserved():
    """bias correction (2): the long-term mean of the corrected local series is s x mean(q) for any f (both
    reservoirs have unit gain).  2,000 days, k_gw = 45: constant input is exact after spin-up; a periodic spiky input
    (period 100 d, tiled) gives a periodic output after spin-up whose mean over whole periods equals s x mean(q)."""
    par = dict(PAR, k_gw=45.0); n = 2000; sp = 1000
    rng = np.random.default_rng(12)
    qp = _spiky(rng, n, period=100)
    for s in (1.0, 3.46):
        for f in (0.0, 0.3, 0.6, 1.0):
            out = R.local_corrected(qp, par, f=f, s=s)
            assert out.shape == (n,) and np.all(out >= 0)
            got = out[sp:].mean(); exp = s * qp[sp:].mean()
            assert abs(got / exp - 1) < 1e-8, (s, f, got, exp)
            const = R.local_corrected(np.full(n, 2.5), par, f=f, s=s)
            assert abs(const[sp:].mean() / (2.5 * s) - 1) < 1e-9 and abs(const[-1] / (2.5 * s) - 1) < 1e-9
            # total volume over the whole record: input volume minus what is still stored (bounded by k_gw x q_end scale)
            vol_in = s * qp.sum(); vol_out = out.sum()
            assert vol_out <= vol_in * (1 + 1e-12) and vol_out > vol_in * (1 - 2 * 45.0 * qp.max() / qp.sum()), (f, vol_out / vol_in)
    # the same through a routed reach (channel unit gain): stored outlet mean = s x mean(q)
    net = chain_network(3, 5.0)
    res = R.route(net, lambda i: R.local_corrected(qp, par, f=0.3, s=3.46), n, par, store=np.ones(3, bool), dtype=np.float64)
    assert abs(res["Q"][2, sp:].mean() / (3 * 3.46 * qp[sp:].mean()) - 1) < 1e-8
    print("  bias correction: mean preserved (s x mean q, rel. err < 1e-8) for f in 0, 0.3, 0.6, 1 with k_gw = 45 ok")


def test_bias_f03_damps_peaks_raises_minimum():
    """bias correction (3): f = 0.3 lowers the peak and raises the minimum of a spiky series (s fixed), the mean is
    unchanged; the effect is monotone in f (peak decreases, minimum increases as f falls from 1 to 0)."""
    par = dict(PAR, k_gw=45.0); n = 2000; sp = 500
    rng = np.random.default_rng(5)
    q = _spiky(rng, n)
    for s in (1.0, 3.46):
        ref = R.local_corrected(q, par, f=1.0, s=s)
        cor = R.local_corrected(q, par, f=0.3, s=s)
        assert cor[sp:].max() < ref[sp:].max(), (s, cor[sp:].max(), ref[sp:].max())
        assert cor[sp:].min() > ref[sp:].min(), (s, cor[sp:].min(), ref[sp:].min())
        assert cor[sp:].max() < 0.5 * ref[sp:].max()            # peaks dominated by the fast part: about f x peak
        assert ref[sp:].min() < 0.05 * ref[sp:].mean() and cor[sp:].min() > 0.3 * cor[sp:].mean()
        peaks = []; mins = []
        for f in (1.0, 0.8, 0.6, 0.3, 0.0):
            o = R.local_corrected(q, par, f=f, s=s); peaks.append(o[sp:].max()); mins.append(o[sp:].min())
        assert np.all(np.diff(peaks) < 0) and np.all(np.diff(mins) > 0), (peaks, mins)
        # the slow component of the 0.3 run is what raises the minimum: R_slow alone is smoother than the input
        slow = R.local_corrected(q, par, f=0.0, s=s)
        assert slow[sp:].std() < 0.5 * (s * q[sp:]).std()
    r = R.local_corrected(q, par, f=0.3, s=3.46); r1 = R.local_corrected(q, par, f=1.0, s=3.46)
    print("  bias correction: f = 0.3 vs f = 1 (s = 3.46): peak %.1f -> %.1f, minimum %.4f -> %.4f, mean %.3f vs %.3f ok" % (
        r1[sp:].max(), r[sp:].max(), r1[sp:].min(), r[sp:].min(), r1[sp:].mean(), r[sp:].mean()))


def test_bias_slow_delay_is_kgw():
    """bias correction (4): delays add.  Unit impulse into the local response: the slow component alone (f = 0) has
    mean delay k_loc + k_gw (the slow store is fed by the fast response since 9 Sep 2026, so that the correction
    commutes exactly with the routing; before, k_gw alone), the mixture k_loc + (1 - f) k_gw, and through a chain of
    channel reaches the outlet delay is the mixture delay + sum tau; unit volume and non-negative response throughout.
    With k_loc = 0 the delays are k_gw and (1 - f) k_gw as before."""
    n = 2000; t0 = 20
    imp = np.zeros(n); imp[t0] = 1.0
    for k_gw in (20.0, 45.0, 90.0):
        for k_loc in (0.0, PAR["k_loc"]):
            par = dict(PAR, k_gw=k_gw, k_loc=k_loc)
            vol, delay, hmin = impulse_stats(R.local_corrected(imp, par, f=0.0), t0)
            assert abs(vol - 1) < 1e-9 and hmin >= -1e-15 and abs(delay - (k_loc + k_gw)) < 1e-6, (k_gw, k_loc, vol, delay)
            for f in (0.3, 0.6):
                vol, delay, hmin = impulse_stats(R.local_corrected(imp, par, f=f), t0)
                exp = k_loc + (1 - f) * k_gw
                assert abs(vol - 1) < 1e-9 and hmin >= -1e-15 and abs(delay - exp) < 1e-6, (k_gw, k_loc, f, delay, exp)
            # s scales the volume only, not the delay
            vol, delay, _ = impulse_stats(R.local_corrected(imp, par, f=0.3, s=3.46), t0)
            assert abs(vol - 3.46) < 1e-8 and abs(delay - (k_loc + 0.7 * k_gw)) < 1e-6
    # the slow path is R_slow(R_fast(q)): bitwise the composition of the two local responses
    q = _spiky(np.random.default_rng(8), 1500); par = dict(PAR, k_gw=45.0)
    assert np.array_equal(R.local_corrected(q, par, f=0.0), R.local_response(R.local_response(q, par["k_loc"]), 45.0))
    net = chain_network(10, 20.0)                       # 10 x 20 km at 1 m/s: sum tau = 2.315 d
    tau, a = R.channel_coefficients(net, par)
    for f in (0.0, 0.3, 1.0):
        q0 = R.local_corrected(imp, par, f=f)
        res = R.route(net, lambda i: (q0 if i == 0 else np.zeros(n)), n, par, store=np.ones(10, bool), dtype=np.float64)
        vol, delay, hmin = impulse_stats(res["Q"][int(np.where(res["rows"] == 9)[0][0])], t0)
        exp = par["k_loc"] + (1 - f) * 45.0 + tau.sum()
        assert abs(vol - 1) < 1e-9 and hmin >= -1e-15 and abs(delay - exp) < 1e-6, (f, delay, exp)
    print("  bias correction: slow delay == k_loc + k_gw (20 / 45 / 90 d), mixture k_loc + (1 - f) k_gw, + sum tau through 10 reaches ok")


def test_scale_file_f1_flagged_multiplicative():
    """review finding 2 (8 Sep 2026): a scale file with f = 1 on every selected reach leaves the slow reservoir inactive
    (purely multiplicative correction, dry days pass through).  run_member must say so: scale_info.shape_corrected False,
    a WARNING naming f = 1 and the slow reservoir in the log, and 'multiplicative only' in the index bias_correction; a
    file with f < 1 on at least one selected reach is flagged True without the warning; no scale file: False, no warning.
    The driver 10_run_routing.py prints and logs the same WARNING and puts shape_corrected into its SUMMARY line."""
    import subprocess
    net, nm = synthetic_network(); mem = _synthetic_member_for_bias(net)
    d = tempfile.mkdtemp(prefix="routed_f1flag_")
    par = dict(PAR, k_gw=45.0)
    np.savez(os.path.join(d, "s_f1.npz"), hyriv=net.hyriv, s=np.full(net.n, 3.0), f=np.ones(net.n))
    f2 = np.ones(net.n); f2[row(net, "A1")] = 0.6
    np.savez(os.path.join(d, "s_f06.npz"), hyriv=net.hyriv, s=np.full(net.n, 3.0), f=f2)
    logs = {k: os.path.join(d, k + ".log") for k in ("f1", "f06", "none")}
    r1 = R.run_member("syn", "all", "f1", params=par, scale_file=os.path.join(d, "s_f1.npz"), net=net, mem=mem, out_dir=d, log=logs["f1"])
    assert r1["scale_info"]["shape_corrected"] is False and r1["scale_info"]["n_f_lt1_sel"] == 0
    txt = open(logs["f1"]).read()
    assert "WARNING" in txt and "f = 1" in txt and "slow reservoir" in txt and "multiplicative" in txt, txt
    Q, idx = R.load_routed("syn", "f1", out_dir=d); pj = json.loads(str(idx["params_json"])); del Q
    assert pj["scale_info"]["shape_corrected"] is False and "multiplicative only" in pj["bias_correction"], pj["bias_correction"]
    r2 = R.run_member("syn", "all", "f06", params=par, scale_file=os.path.join(d, "s_f06.npz"), net=net, mem=mem, out_dir=d, log=logs["f06"])
    assert r2["scale_info"]["shape_corrected"] is True and r2["scale_info"]["n_f_lt1_sel"] == 1
    assert "slow reservoir (k_gw" not in open(logs["f06"]).read()
    Q, idx = R.load_routed("syn", "f06", out_dir=d); pj = json.loads(str(idx["params_json"])); del Q
    assert pj["scale_info"]["shape_corrected"] is True and "multiplicative only" not in pj["bias_correction"]
    # f < 1 only outside the selection (basin X1 selected, the f = 0.6 reach A1 is in the other basin): not shape-corrected
    r3 = R.run_member("syn", [IDS["X1"]], "f06x", params=par, scale_file=os.path.join(d, "s_f06.npz"), net=net, mem=mem, out_dir=d)
    assert r3["scale_info"]["shape_corrected"] is False and r3["scale_info"]["n_f_lt1_net"] == 1
    r0 = R.run_member("syn", "all", "none", params=par, net=net, mem=mem, out_dir=d, log=logs["none"])
    assert r0["scale_info"]["shape_corrected"] is False and "WARNING" not in open(logs["none"]).read()
    # the driver on the real Seyhan basin with the f = 1 file (ids do not match the real network: s = f = 1, still f = 1 everywhere)
    drv = os.path.join(os.path.dirname(os.path.abspath(__file__)), "10_run_routing.py")
    r = subprocess.run([sys.executable, drv, "--member", "merra2", "--basins", "20681925", "--tag", "f1drv", "--out-dir", d,
                        "--scale-file", os.path.join(d, "s_f1.npz")], capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stderr[-500:]
    summ = [l for l in r.stdout.splitlines() if l.startswith("SUMMARY ")]
    assert summ and json.loads(summ[0][8:])["shape_corrected"] is False
    assert any(l.startswith("WARNING tag f1drv") and "multiplicative only" in l for l in r.stdout.splitlines()), r.stdout[-800:]
    assert "WARNING tag f1drv" in open(os.path.join(R.BASE, "logs", "10_run_routing_f1drv.log")).read()
    shutil.rmtree(d, ignore_errors=True)
    print("  f = 1 scale file flagged as multiplicative only (shape_corrected False, WARNING logged by run_member and the driver) ok")


def test_bias_per_reach_kgw():
    """calibration review fix 1 (9 Sep 2026, f and k_gw confounded at the fixed 45 d): the scale file may carry a per-reach
    slow residence time 'kgw'.  (a) a file with kgw = 90 on every reach is bitwise the run with the global --kgw 90 and no
    key; (b) a file without the key, or with NaN / non-positive entries, falls back to the global k_gw (bitwise the old
    run) and the index records the effective value per stored reach; (c) mixed per-reach values reproduce an in-memory
    route with local_corrected(k_gw = kgw[i]); (d) reaches with f = 1 ignore kgw (bitwise identical whatever the value);
    (e) local_corrected(k_gw) equals local_corrected with params k_gw and the mixture delay is f k_loc + (1 - f) kgw."""
    net, nm = synthetic_network(); mem = _synthetic_member_for_bias(net)
    d = tempfile.mkdtemp(prefix="routed_kgw_")
    rng = np.random.default_rng(31)
    f_all = np.clip(rng.uniform(0.2, 1.0, net.n), 0, 1); f_all[row(net, "B2")] = 1.0
    s_all = rng.uniform(1.0, 4.0, net.n)
    # (a) uniform kgw key vs global parameter
    np.savez(os.path.join(d, "s_nokey.npz"), hyriv=net.hyriv, s=s_all, f=f_all)
    np.savez(os.path.join(d, "s_k90.npz"), hyriv=net.hyriv, s=s_all, f=f_all, kgw=np.full(net.n, 90.0))
    R.run_member("syn", "all", "g90", params=dict(PAR, k_gw=90.0), scale_file=os.path.join(d, "s_nokey.npz"), net=net, mem=mem, out_dir=d)
    R.run_member("syn", "all", "k90", params=dict(PAR, k_gw=45.0), scale_file=os.path.join(d, "s_k90.npz"), net=net, mem=mem, out_dir=d)
    Qa, ia = R.load_routed("syn", "g90", out_dir=d); Qb, ib = R.load_routed("syn", "k90", out_dir=d)
    assert np.array_equal(np.asarray(Qa), np.asarray(Qb)), "per-reach kgw 90 differs from the global k_gw 90"
    assert np.all(ib["kgw"] == 90.0) and float(ib["k_gw"]) == 45.0 and np.all(ia["kgw"] == 90.0) and float(ia["k_gw"]) == 90.0
    pj = json.loads(str(ib["params_json"])); si = pj["scale_info"]
    assert si["kgw_per_reach"] is True and si["n_kgw_reach"] == net.n and si["kgw_median_reach"] == 90.0 and "kgw" in si["keys"]
    assert json.loads(str(ia["params_json"]))["scale_info"]["kgw_per_reach"] is False
    # (b) NaN / non-positive entries fall back to the global value; a file without the key is the old run bitwise
    kmix = np.full(net.n, np.nan); kmix[row(net, "A1")] = 0.0; kmix[row(net, "H1")] = -5.0
    np.savez(os.path.join(d, "s_knan.npz"), hyriv=net.hyriv, s=s_all, f=f_all, kgw=kmix)
    R.run_member("syn", "all", "knan", params=dict(PAR, k_gw=45.0), scale_file=os.path.join(d, "s_knan.npz"), net=net, mem=mem, out_dir=d)
    R.run_member("syn", "all", "g45", params=dict(PAR, k_gw=45.0), scale_file=os.path.join(d, "s_nokey.npz"), net=net, mem=mem, out_dir=d)
    Qn, i_n = R.load_routed("syn", "knan", out_dir=d); Q45, i45 = R.load_routed("syn", "g45", out_dir=d)
    assert np.array_equal(np.asarray(Qn), np.asarray(Q45)) and np.all(i_n["kgw"] == 45.0) and np.all(i45["kgw"] == 45.0)
    assert json.loads(str(i_n["params_json"]))["scale_info"]["n_kgw_reach"] == 0
    # (c) mixed per-reach values vs an in-memory route with local_corrected(k_gw = kgw[i]); (d) f = 1 reach ignores kgw
    kper = rng.choice([20.0, 45.0, 90.0, 120.0], net.n); kper[row(net, "B2")] = 120.0
    np.savez(os.path.join(d, "s_kmix.npz"), hyriv=net.hyriv, s=s_all, f=f_all, kgw=kper)
    R.run_member("syn", "all", "kmix", params=dict(PAR, k_gw=45.0), scale_file=os.path.join(d, "s_kmix.npz"), net=net, mem=mem, out_dir=d)
    Qm, im = R.load_routed("syn", "kmix", out_dir=d)
    cells = mem.cells_for(*net.midpoints()); par = dict(PAR, k_gw=45.0)
    ref = R.route(net, lambda i: R.local_inflow(net, mem, i, par, scale=s_all, cells=cells, frac=f_all, kgw=kper), mem.n_days, par)
    assert np.array_equal(np.asarray(Qm), ref["Q"]) and np.array_equal(im["kgw"], kper[im["row"]])
    qb2 = mem.ro[cells[row(net, "B2")]].astype(np.float64) * CATCH["B2"] * R.DEFAULT_PARAMS["catch_to_m3s"] * s_all[row(net, "B2")]
    for kv in (20.0, 45.0, 120.0):
        assert np.array_equal(R.local_corrected(qb2, par, f=1.0, k_gw=kv), R.local_response(qb2, par["k_loc"]))
    assert not np.array_equal(np.asarray(Qm), np.asarray(Q45))          # the mixed file does change reaches with f < 1
    # (e) local_corrected(k_gw) == params k_gw; delay of the mixture
    q = _spiky(np.random.default_rng(2), 3000)
    for kv in (20.0, 60.0, 120.0):
        assert np.array_equal(R.local_corrected(q, par, f=0.4, s=2.0, k_gw=kv), R.local_corrected(q, dict(par, k_gw=kv), f=0.4, s=2.0))
        imp = np.zeros(4000); imp[10] = 1.0
        vol, delay, hmin = impulse_stats(R.local_corrected(imp, par, f=0.4, k_gw=kv), 10.0)
        assert abs(vol - 1) < 1e-9 and abs(delay - (par["k_loc"] + 0.6 * kv)) < 1e-6, (kv, delay)
    assert np.array_equal(R.local_corrected(q, par, f=0.4, k_gw=np.nan), R.local_corrected(q, par, f=0.4))
    del Qa, Qb, Qn, Q45, Qm
    shutil.rmtree(d, ignore_errors=True)
    print("  per-reach kgw: uniform key == global k_gw bitwise, NaN falls back, mixed values == in-memory route, f = 1 ignores kgw ok")


def test_sequential_decomposition_exact():
    """calibration review fix 2 (9 Sep 2026, own-basin share): the sequential calibration of 22_calibrate_f.py fits a basin
    on  s_b [ f_b X + (1 - f_b) R_kgw_b(X) ] + U,  X = Q_raw(out) - route_along_path(Q_raw(j)) the basin's OWN raw routed
    contribution and U = route_along_path(Q_corr(j)) the corrected inflow of the upstream basin routed to the outlet.
    On a 6-reach chain with two basins (rows 0-2 upstream with (s, f, kgw)_u, rows 3-5 downstream with (s, f, kgw)_b, the
    cross reach is row 2) this decomposition reproduces the engine's corrected outlet series exactly (linear,
    time-invariant filters with zero initial state), for any parameter pair and any k_loc; with the wrong upstream f
    it does not."""
    n = 6; net = chain_network(n, 12.0)
    net.length = np.array([4.0, 9.0, 20.0, 15.0, 30.0, 45.0])
    T_ = 3000; rng = np.random.default_rng(41)
    q = [rng.gamma(0.3, 2.0, T_) for _ in range(n)]
    basin = np.array([0, 0, 0, 1, 1, 1])
    for k_loc in (0.0, 0.5):
        par = dict(v=1.0, k_loc=k_loc, k_gw=45.0)
        tau, a, b0, b1, _ = R.channel_filters(net, par)
        raw = R.route(net, lambda i: R.local_response(q[i], k_loc), T_, par, store=np.ones(n, bool), dtype=np.float64)
        Qraw = {int(r): raw["Q"][k] for k, r in enumerate(raw["rows"])}
        for (s_u, f_u, k_u), (s_b, f_b, k_b) in (((3.2, 0.25, 90.0), (1.7, 0.8, 30.0)), ((2.0, 1.0, 45.0), (4.5, 0.2, 120.0)), ((1.0, 0.0, 20.0), (1.0, 0.55, 60.0))):
            s_all = np.where(basin == 0, s_u, s_b); f_all = np.where(basin == 0, f_u, f_b); k_all = np.where(basin == 0, k_u, k_b)
            cor = R.route(net, lambda i: R.local_corrected(q[i], par, f=f_all[i], s=s_all[i], k_gw=k_all[i]), T_, par, store=np.ones(n, bool), dtype=np.float64)
            Qc = {int(r): cor["Q"][k] for k, r in enumerate(cor["rows"])}
            path = [3, 4, 5]
            X = Qraw[5] - R.route_along_path(Qraw[2], path, b0, b1, a)                   # own raw contribution of basin b
            own_direct = sum(R.route_along_path(R.local_response(q[i], k_loc), list(range(i, 6)), b0, b1, a) for i in (3, 4, 5))
            assert np.allclose(X, own_direct, rtol=1e-9, atol=1e-9)
            U = R.route_along_path(Qc[2], path, b0, b1, a)
            pred = s_b * (f_b * X + (1.0 - f_b) * R.local_response(X, k_b)) + U
            assert np.allclose(pred, Qc[5], rtol=1e-9, atol=1e-9), (k_loc, s_u, f_u, k_u, s_b, f_b, k_b, np.abs(pred - Qc[5]).max())
            # the corrected inflow itself follows the same rule one level up (no inflow: U = 0, X = Q_raw(2))
            pred2 = s_u * (f_u * Qraw[2] + (1.0 - f_u) * R.local_response(Qraw[2], k_u))
            assert np.allclose(pred2, Qc[2], rtol=1e-9, atol=1e-9)
            # the global commuting approximation (uniform (s, f, kgw) = the downstream basin's) is NOT exact when the upstream basin differs
            glob = s_b * (f_b * Qraw[5] + (1.0 - f_b) * R.local_response(Qraw[5], k_b))
            if (s_u, f_u, k_u) != (s_b, f_b, k_b):
                assert not np.allclose(glob, Qc[5], rtol=1e-3, atol=1e-6)
    print("  sequential decomposition s_b [f_b X + (1 - f_b) R(X)] + U reproduces the routed corrected outlet exactly (rtol 1e-9) ok")


def _two_outlet_impulse_setup(T_=6000, t_imp=10):
    """two independent outlet reaches (hyriv 11, 22; 8.64 km = tau 0.1 d at 1 m/s; own cell each) and a member whose runoff
    is a single 100 mm/day impulse on day t_imp on both cells; the catchment is chosen so that the raw local inflow is a
    unit impulse (1 m3/s on one day).  Returns (net, mem, cells)."""
    catch = 0.01 / R.DEFAULT_PARAMS["catch_to_m3s"]
    net = R.Network(hyriv=np.array([11, 22]), next_down=np.array([0, 0]), catch=np.full(2, catch), upland=np.full(2, 500.0),
                    length=np.full(2, 8.64), main_riv=np.array([11, 22]), x0=np.array([30.0, 31.0]), y0=np.array([38.0, 38.0]),
                    x1=np.array([30.0, 31.0]), y1=np.array([38.0, 38.0]))
    dates = np.datetime64("1990-01-01", "D") + np.arange(T_)
    ro = np.zeros((T_, 1, 2), np.float32); ro[t_imp, 0, :] = 100.0          # land mean 0.017 mm/day: detected as mm/day
    mem = R._grid_to_member("syn", dates, np.array([38.0]), np.array([30.0, 31.0]), ro, land=np.ones((1, 2), bool))
    cells = mem.cells_for(*net.midpoints())
    return net, mem, cells


def test_per_reach_kgw_45_180_delays():
    """per-reach k_gw honoured end to end (scale file key 'kgw' -> load_scale -> run_member -> local_corrected): two outlet
    reaches with kgw = 45 and 180 d in the file and f = 0 (slow component only), scalar --kgw 90 (equal to neither), give
    outlet impulse responses of unit volume whose mean delay is k_loc + tau + kgw, i.e. slow-store delays of exactly 45
    and 180 d (1e-6, float64 in-memory route; the float32 store is the cast of the same series); with f = 0.5 the slow
    component recovered from the mixture, (Q - f Q_fast) / (1 - f), has the same delays; the index records kgw = 45 / 180
    per reach, kgw_from_file = True and k_gw = 90, params_json the provenance; the coefficient cache calls
    reservoir_coefficients once per distinct residence time."""
    T_ = 6000; t_imp = 10
    net, mem, cells = _two_outlet_impulse_setup(T_, t_imp)
    d = tempfile.mkdtemp(prefix="routed_kgw45180_")
    kfile = np.array([45.0, 180.0])
    par = dict(PAR, k_gw=90.0)
    tau = 8.64 * 1000.0 / (1.0 * 86400.0)
    for f_val in (0.0, 0.5):
        np.savez(os.path.join(d, "s_f%02d.npz" % int(10 * f_val)), hyriv=np.array([22, 11]), s=np.ones(2), f=np.full(2, f_val), kgw=kfile[::-1])
        tag = "k45180_f%02d" % int(10 * f_val)
        R.run_member("syn", "all", tag, params=par, scale_file=os.path.join(d, "s_f%02d.npz" % int(10 * f_val)), net=net, mem=mem, out_dir=d)
        Q32, idx = R.load_routed("syn", tag, out_dir=d)
        pos = {int(h): k for k, h in enumerate(idx["hyriv"])}
        assert idx["kgw"][pos[11]] == 45.0 and idx["kgw"][pos[22]] == 180.0 and float(idx["k_gw"]) == 90.0
        assert np.all(idx["kgw_from_file"]) and idx["kgw_from_file"].dtype == bool
        prov = json.loads(str(idx["params_json"]))["k_gw_provenance"]
        assert prov["source"] == "scale_file:kgw" and prov["scalar"] == 90.0 and prov["key"] == "kgw" and prov["key_present"]
        assert prov["n_sel"] == 2 and prov["n_from_file_sel"] == 2 and prov["n_scalar_sel"] == 0 and prov["n_distinct_sel"] == 2
        assert prov["values_sel"] == [45.0, 180.0] and prov["n_slow_active_sel"] == 2 and not prov["uniform"] and "45, 180" in prov["note"]
        # float64 reference route with the effective per-reach k_gw, cast to float32 = the store bitwise
        kper = np.array([45.0, 180.0]); frac = np.full(2, f_val)
        ref = R.route(net, lambda i: R.local_inflow(net, mem, i, par, cells=cells, frac=frac, kgw=kper), T_, par, dtype=np.float64)
        assert np.array_equal(np.asarray(Q32), ref["Q"].astype(np.float32))
        fast = R.route(net, lambda i: R.local_inflow(net, mem, i, par, cells=cells), T_, par, dtype=np.float64)   # f = 1 route
        for k, r in enumerate(ref["rows"]):
            h = ref["Q"][k]
            if f_val < 1.0:
                h = (h - f_val * fast["Q"][k]) / (1.0 - f_val)          # slow component of the mixture
            vol, delay, hmin = impulse_stats(h, t_imp)
            exp_k = kper[r]
            assert abs(vol - 1.0) < 1e-9 and hmin >= -1e-12, (f_val, r, vol, hmin)
            assert abs((delay - PAR["k_loc"] - tau) - exp_k) < 1e-6, (f_val, r, delay - PAR["k_loc"] - tau, exp_k)
        del Q32
    # coefficient cache: one reservoir_coefficients call per distinct residence time (k_loc 0.5, 45, 180 -> 3 calls for 4 reaches)
    calls = []
    orig = R.reservoir_coefficients
    R._COEF_CACHE.clear()
    try:
        R.reservoir_coefficients = lambda t: (calls.append(float(t)), orig(t))[1]
        q = _spiky(np.random.default_rng(5), 800)
        for kv in (45.0, 180.0, 45.0, 180.0):
            R.local_corrected(q, PAR, f=0.3, k_gw=kv)
    finally:
        R.reservoir_coefficients = orig
    assert sorted(calls) == [0.5, 45.0, 180.0], calls
    assert R.cached_coefficients(45.0) == R.reservoir_coefficients(45.0)
    shutil.rmtree(d, ignore_errors=True)
    print("  per-reach kgw 45 / 180 d: slow-store delays 45 and 180 d (1e-6) with scalar 90, store == float64 route, provenance, cache 3 calls ok")


def test_per_reach_kgw_scalar_fallback():
    """scalar fallback of the per-reach path: (a) a file with kgw = 45 on every reach run with --kgw 90 is bitwise the run
    without the key and --kgw 45 (the file value wins, and equal values give the identical series); (b) a file with a value
    on half the reaches (NaN elsewhere) run with --kgw 45 is bitwise a file with the NaN replaced by 45 explicitly run with
    --kgw 90; the index kgw / kgw_from_file and the provenance counts say which reaches used the file and which the scalar;
    (c) a run without a scale file has provenance source params:k_gw and the scalar on every stored reach."""
    net, nm = synthetic_network(); mem = _synthetic_member_for_bias(net)
    d = tempfile.mkdtemp(prefix="routed_kgwfb_")
    rng = np.random.default_rng(77)
    f_all = np.clip(rng.uniform(0.2, 0.9, net.n), 0, 1); s_all = rng.uniform(1.0, 4.0, net.n)
    # (a) uniform 45 in the file with scalar 90  ==  no key with scalar 45
    np.savez(os.path.join(d, "s_k45.npz"), hyriv=net.hyriv, s=s_all, f=f_all, kgw=np.full(net.n, 45.0))
    np.savez(os.path.join(d, "s_nokey.npz"), hyriv=net.hyriv, s=s_all, f=f_all)
    R.run_member("syn", "all", "vec45", params=dict(PAR, k_gw=90.0), scale_file=os.path.join(d, "s_k45.npz"), net=net, mem=mem, out_dir=d)
    R.run_member("syn", "all", "sca45", params=dict(PAR, k_gw=45.0), scale_file=os.path.join(d, "s_nokey.npz"), net=net, mem=mem, out_dir=d)
    R.run_member("syn", "all", "sca90", params=dict(PAR, k_gw=90.0), scale_file=os.path.join(d, "s_nokey.npz"), net=net, mem=mem, out_dir=d)
    Qv, iv = R.load_routed("syn", "vec45", out_dir=d); Qs, i_s = R.load_routed("syn", "sca45", out_dir=d); Q9, i9 = R.load_routed("syn", "sca90", out_dir=d)
    assert np.array_equal(np.asarray(Qv), np.asarray(Qs)), "file kgw = 45 with --kgw 90 differs from the scalar 45 run"
    assert not np.array_equal(np.asarray(Qv), np.asarray(Q9)), "the scalar 90 was used although the file says 45"
    assert np.all(iv["kgw"] == 45.0) and float(iv["k_gw"]) == 90.0 and np.all(iv["kgw_from_file"])
    assert np.all(i_s["kgw"] == 45.0) and float(i_s["k_gw"]) == 45.0 and not np.any(i_s["kgw_from_file"])
    pv = json.loads(str(iv["params_json"]))["k_gw_provenance"]; ps = json.loads(str(i_s["params_json"]))["k_gw_provenance"]
    assert pv["source"] == "scale_file:kgw" and pv["uniform"] and pv["values_sel"] == [45.0] and pv["n_scalar_sel"] == 0 and pv["scalar"] == 90.0
    assert ps["source"] == "params:k_gw" and ps["uniform"] and ps["values_sel"] == [45.0] and ps["n_from_file_sel"] == 0 and not ps["key_present"]
    assert ps["n_slow_active_sel"] == net.n and "no 'kgw' key" in ps["note"]
    # (b) half the reaches from the file (120 d), the rest NaN -> scalar 45; == explicit 120 / 45 file with scalar 90
    half = np.zeros(net.n, bool); half[::2] = True
    k_half = np.where(half, 120.0, np.nan); k_full = np.where(half, 120.0, 45.0)
    np.savez(os.path.join(d, "s_khalf.npz"), hyriv=net.hyriv, s=s_all, f=f_all, kgw=k_half)
    np.savez(os.path.join(d, "s_kfull.npz"), hyriv=net.hyriv, s=s_all, f=f_all, kgw=k_full)
    R.run_member("syn", "all", "khalf", params=dict(PAR, k_gw=45.0), scale_file=os.path.join(d, "s_khalf.npz"), net=net, mem=mem, out_dir=d)
    R.run_member("syn", "all", "kfull", params=dict(PAR, k_gw=90.0), scale_file=os.path.join(d, "s_kfull.npz"), net=net, mem=mem, out_dir=d)
    Qh, ih = R.load_routed("syn", "khalf", out_dir=d); Qf, i_f = R.load_routed("syn", "kfull", out_dir=d)
    assert np.array_equal(np.asarray(Qh), np.asarray(Qf))
    assert np.array_equal(ih["kgw"], k_full[ih["row"]]) and np.array_equal(ih["kgw_from_file"], half[ih["row"]]) and np.all(i_f["kgw_from_file"])
    ph = json.loads(str(ih["params_json"]))["k_gw_provenance"]
    assert ph["source"] == "scale_file:kgw" and ph["n_from_file_sel"] == int(half.sum()) and ph["n_scalar_sel"] == int((~half).sum())
    assert ph["values_sel"] == [45.0, 120.0] and ph["n_distinct_sel"] == 2 and not ph["uniform"] and ph["min_sel"] == 45.0 and ph["max_sel"] == 120.0
    assert not np.array_equal(np.asarray(Qh), np.asarray(Qs))
    # (c) no scale file: scalar on every stored reach, provenance params:k_gw, slow store inactive
    R.run_member("syn", "all", "nofile", params=dict(PAR, k_gw=45.0), net=net, mem=mem, out_dir=d)
    Qn, i_n = R.load_routed("syn", "nofile", out_dir=d)
    pn = json.loads(str(i_n["params_json"]))["k_gw_provenance"]
    assert pn["source"] == "params:k_gw" and pn["file"] == "" and pn["n_slow_active_sel"] == 0 and pn["n_scalar_sel"] == net.n
    assert np.all(i_n["kgw"] == 45.0) and not np.any(i_n["kgw_from_file"]) and "no scale file" in pn["note"]
    del Qv, Qs, Q9, Qh, Qf, Qn
    shutil.rmtree(d, ignore_errors=True)
    print("  per-reach kgw scalar fallback: file 45 + --kgw 90 == scalar 45 bitwise, half-file == explicit, provenance counts, no file ok")


def test_per_reach_kgw_missing_key():
    """missing key: a scale file without 'kgw', one with the key all NaN and one with the key non-positive everywhere all
    give the scalar path bitwise (index kgw = --kgw on every stored reach, kgw_from_file False) with the provenance
    distinguishing 'no key' from 'key without a usable value'; load_scale reports n_kgw_reach 0 and kgw_reach all NaN for
    the three files, rejects a kgw column of the wrong length, and accepts a file without hyriv in network row order;
    local_corrected(k_gw=None / NaN / 0) equals the params path."""
    net, nm = synthetic_network(); mem = _synthetic_member_for_bias(net)
    d = tempfile.mkdtemp(prefix="routed_kgwmiss_")
    rng = np.random.default_rng(78)
    f_all = np.clip(rng.uniform(0.2, 0.9, net.n), 0, 1); s_all = rng.uniform(1.0, 4.0, net.n)
    files = dict(nokey=dict(hyriv=net.hyriv, s=s_all, f=f_all),
                 allnan=dict(hyriv=net.hyriv, s=s_all, f=f_all, kgw=np.full(net.n, np.nan)),
                 nonpos=dict(hyriv=net.hyriv, s=s_all, f=f_all, kgw=np.full(net.n, -1.0)),
                 rowsonly=dict(s=s_all, f=f_all, kgw=np.full(net.n, 0.0)))
    Qs = {}
    for name, arrs in files.items():
        np.savez(os.path.join(d, name + ".npz"), **arrs)
        s, f, info = R.load_scale(os.path.join(d, name + ".npz"), net)
        assert info["n_kgw_reach"] == 0 and np.all(np.isnan(info["kgw_reach"])) and info["kgw_median_reach"] is None and info["n_matched"] == net.n
        assert np.allclose(s, s_all) and np.allclose(f, f_all)
        R.run_member("syn", "all", name, params=dict(PAR, k_gw=45.0), scale_file=os.path.join(d, name + ".npz"), net=net, mem=mem, out_dir=d)
        Q, idx = R.load_routed("syn", name, out_dir=d); Qs[name] = np.array(Q); del Q
        assert np.all(idx["kgw"] == 45.0) and not np.any(idx["kgw_from_file"]) and float(idx["k_gw"]) == 45.0
        pj = json.loads(str(idx["params_json"])); prov = pj["k_gw_provenance"]
        assert prov["source"] == "params:k_gw" and prov["n_from_file_sel"] == 0 and prov["n_scalar_sel"] == net.n and prov["key"] == ""
        assert prov["key_present"] == ("kgw" in arrs) and pj["scale_info"]["kgw_per_reach"] is False
        assert ("no 'kgw' key" in prov["note"]) == ("kgw" not in arrs) and ("no finite positive value" in prov["note"]) == ("kgw" in arrs)
    for name in ("allnan", "nonpos", "rowsonly"):
        assert np.array_equal(Qs[name], Qs["nokey"]), name
    # wrong length of the kgw column is rejected
    np.savez(os.path.join(d, "badlen.npz"), hyriv=net.hyriv, s=s_all, f=f_all, kgw=np.full(net.n - 1, 45.0))
    try:
        R.load_scale(os.path.join(d, "badlen.npz"), net); raise AssertionError("wrong kgw length accepted")
    except ValueError:
        pass
    # local_corrected: None / NaN / 0 / negative k_gw all mean the params value
    q = _spiky(np.random.default_rng(3), 2000); par = dict(PAR, k_gw=45.0)
    ref = R.local_corrected(q, par, f=0.4, s=2.0)
    for kv in (None, np.nan, 0.0, -3.0):
        assert np.array_equal(R.local_corrected(q, par, f=0.4, s=2.0, k_gw=kv), ref), kv
    assert not np.array_equal(R.local_corrected(q, par, f=0.4, s=2.0, k_gw=46.0), ref)
    shutil.rmtree(d, ignore_errors=True)
    print("  per-reach kgw missing key: no key / all NaN / non-positive / rows-only == scalar bitwise, provenance notes, bad length rejected ok")


if __name__ == "__main__":
    t0 = time.time()
    tests = [test_topology_and_postorder, test_mass_conservation, test_impulse_delay, test_permutation_invariance,
             test_store_subset_and_memmap, test_out_of_box_and_basin_selection, test_member_cells_and_units,
             test_daily_mean_reservoir_exact, test_delay_adds_along_short_chain, test_streamed_store_working_set,
             test_era5_loader_bounded_memory, test_era5_loader_truncates_at_gap, test_velocity_slope_ref_and_fallback, test_run_member_end_to_end,
             test_driver_refuses_existing_tag, test_bias_f1_identical_to_no_scale, test_bias_mean_preserved,
             test_bias_f03_damps_peaks_raises_minimum, test_bias_slow_delay_is_kgw, test_scale_file_f1_flagged_multiplicative,
             test_bias_per_reach_kgw, test_sequential_decomposition_exact,
             test_per_reach_kgw_45_180_delays, test_per_reach_kgw_scalar_fallback, test_per_reach_kgw_missing_key]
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
