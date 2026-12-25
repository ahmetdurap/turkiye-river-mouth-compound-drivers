"""route.py - linear-reservoir network routing of a daily runoff field through HydroRIVERS reaches.

Importable module.  Public API
    load_network(path=NET_PATH)                 -> Network (topology derived from HYRIV_ID / NEXT_DOWN)
    load_member('merra2' | 'era5', ...)          -> Member  (daily runoff mm/day on land cells + cKDTree)
    local_inflow(net, mem, i, params, scale, cells, frac) -> q_loc series of reach i after the local response (m3/s)
    local_corrected(q, params, f, s, k_gw)       -> s [f R_fast(q) + (1-f) R_slow(q)]: two-component bias correction
    load_scale(scale_file, net)                  -> (s, f, info): per-reach multiplier and fast fraction from an npz
                                                    (info['kgw_reach']: per-reach slow residence time, NaN = global k_gw)
    route_along_path(x, rows, b0, b1, a)         -> x routed through the channel reservoirs of `rows` (linear pieces add)
    reservoir_coefficients(tau)                  -> (b0, b1, a): daily-mean outflow filter of a linear reservoir
    route(net, qloc_fn, n_days, params, ...)     -> DFS post-order routing, bounded memory, optional streamed .npy store
    run_member(member, basins, tag, params, ...) -> full run: files cache/routed/Q_<member>_<tag>.npy + _index.npz

Engine (all parameters in one dict, see DEFAULT_PARAMS)
 1. q_loc[i,t] = ro[cell(i),t] (mm/day) * catch[i] (km2) * 1e6/1000/86400 * s[i]          -> m3/s
 2. local response (two-component bias correction, design spec section 2 revised):
        q_in_i = s_i [ f_i R_fast(q_i) + (1 - f_i) R_slow(R_fast(q_i)) ]
    with q_i the raw local inflow, R_fast the linear reservoir with residence time k_loc (days; the existing local
    response) and R_slow the same daily-mean filter with residence time k_gw (days, default 45, or the per-reach
    value of the scale file; slow / groundwater component) fed by the fast response (9 Sep 2026, so that the
    correction commutes exactly with the routing).  s_i (multiplier, forces the long-term mean to s_i x mean q_i
    because both filters have unit gain) and f_i (fast fraction, 0..1) come from the scale file; without a file
    s = f = 1 and, for every reach with f_i = 1, the slow filter is skipped so that the series is bitwise the old
    single-reservoir response.  Both reservoirs use the daily-mean discretisation of 3.
 3. channel: tau_i = length_km*1000/(v*86400) days, linear reservoir with residence time tau_i, a_i = exp(-1/tau_i),
    inflow I_i = q_loc_i + sum_children Q_j held constant over each day (daily means).  The end-of-day state is
        Qe_i(t) = a_i Qe_i(t-1) + (1-a_i) I_i(t)
    and the reach passes on its DAILY-MEAN outflow, obtained from the storage balance S = tau Q over the day:
        Q_i(t) = I_i(t) - tau_i (Qe_i(t) - Qe_i(t-1))  =  lfilter([1-c_i, c_i-a_i], [1, -a_i], I_i),  c_i = tau_i (1-a_i)
    (scipy.signal.lfilter, vectorised over time; coefficients from reservoir_coefficients).
 4. DFS post-order from every outlet (children before parent, whole sub-tree of a child finished before the
    next child) with one pending inflow accumulator per tree level ("inflow" dict), Q_i dropped unless stored.
 5. store = reaches with upland >= store_min_upland km2 or an explicit list; float32 .npy [n_store, n_days],
    rows streamed through a file handle in post-order (no writable memmap: its dirty pages stay in the working set)
    and handed back as a read-only memmap.
 6. every step is a linear reservoir with unit steady-state gain, so long-term mean outflow = mean of all
    upstream local inflows (tested in test_route.py).

Notes
 * Why the daily mean (fix of the first review round): Q(t) = a Q(t-1) + (1-a) I(t) is the exact END-OF-DAY
   outflow of the reservoir, whose impulse response (1-a) a^n has mean delay a/(1-a) = 1/(exp(1/tau)-1), i.e.
   tau - 0.5 for long reaches but exponentially close to 0 for tau << 1 d (tau = 0.044 d -> 1.3e-10).  HydroRIVERS
   reaches are mostly sub-daily (Seyhan median 3.8 km = 0.044 d at 1 m/s), so passing the end-of-day value
   downstream discarded almost all travel time.  The daily-mean outflow of the SAME reservoir keeps the reservoir
   physics, has unit gain (b0 + b1 = 1 - a), mean delay exactly tau (delays add along a path: k_loc + sum tau_i),
   non-negative taps for every tau > 0 (b0 = 1 - c > 0 because tau (1 - e^(-1/tau)) < 1; b1 = c - a > 0 because
   e^x - 1 > x) and reduces to the fractional lag [1 - tau, tau] for tau << 1.
 * MERRA-2 cache merra2_daily.npz already holds RUNOFF and BASEFLOW in mm/day (scaled by 86400 when it was
   built); load_member detects the units from the land mean and converts kg m-2 s-1 if it ever meets them.
 * ERA5 cache (sea = 0, no NaN; land = finite every day and runoff > 0 somewhere in the record, 3,647 cells): the
   yearly files 2024, 2025 and 2026 are partial (Jan-Jul), so the unique days have gaps after 2024-07-31 and
   2025-07-31.  The routing needs one contiguous daily record, so _load_era5 keeps the leading contiguous block
   (1996-01-01 .. 2024-07-31, 10,440 days) and drops the 407 days after the first gap (listed in units_note); the
   member's spin-up year is 1996 and its full-year analysis window 1997-2023 (fix of 8 Sep 2026, test
   test_era5_loader_truncates_at_gap).
 * cache/reach_table.npz (built by another agent) is optional: if present and in the same row order its slope
   and hybas6 columns are attached to the Network, topology and grid indices are always derived here.
 * v_mode 'slope': v = v sqrt(slope / slope_ref) clipped to [v_min, v_max]; slope_ref None = median network slope
   (0.013 for reach_table; the old default 1e-3 saturated 58 % of the reaches at v_max).  If no slope column is
   attached the run falls back to 'const' with a warning and records v_mode 'const' in the index.
 * Bias correction (scale file, keys hyriv / s / f): the slow filter is one more lfilter per reach on the LOCAL
   series only, so the DFS, the inflow accumulators and the streamed store are unchanged; the index npz records s,
   f and k_gw for the stored reaches and params_json the file name and the s / f means (scale_info).  Runs without
   a scale file are bitwise identical to the pre-correction engine.
 * Per-reach k_gw (9 Sep 2026, joint f / k_gw calibration of 22_calibrate_f.py, design spec 2.4): the scale file may
   carry a key 'kgw' (days per reach); local_corrected then uses that residence time for the slow reservoir of the
   reach, the global params['k_gw'] (--kgw) where the key or the value is missing.  Filter coefficients come from
   cached_coefficients (one reservoir_coefficients call per distinct value).  The index stores the effective per-reach
   value under 'kgw' and its origin under 'kgw_from_file' next to the scalar 'k_gw'; params_json carries
   'k_gw_provenance' (kgw_provenance: source, counts, distinct values, note).  A file without the key, or with the
   scalar value on every reach, reproduces the scalar run bitwise (test_route.py; Seyhan tags test_seyhan_kgwsca /
   test_seyhan_kgwvec, 9 Sep 2026).
 * f = 1 on every reach (scale_factors_v1 / v1b: no GloFAS shape calibration yet; review finding 2 of 8 Sep 2026):
   the correction is then purely multiplicative.  The mean is anchored to WaterGAP but the MERRA-2 baseflow deficit
   passes through unchanged (20 to 40 % of days below 1 % of the mean on perennial rivers) and every peak scales with
   s.  run_member logs a WARNING, records scale_info.shape_corrected = False and says so in bias_correction, and the
   reports rank event days with the low-flow floor of scale_rules.percentile_floored until f is calibrated.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
_UC = (_os.environ.get("UC_ROOT") or _P2 + "/external/catalogue").replace("\\", "/")
import os, sys, json, time, glob, ctypes, warnings
import numpy as np
from scipy.signal import lfilter
from scipy.spatial import cKDTree

BASE = _P1
NET_PATH = BASE + "/reaches_tr_bbox.npz"
REACH_TABLE = BASE + "/cache/reach_table.npz"
MERRA2_PATH = _UC + "/cache/merra2_daily.npz"
ERA5_DIR = BASE + "/cache/era5_sro"
OUT_DIR = BASE + "/cache/routed"
SCHEME = "daily_mean"           # discretisation of every linear reservoir (see reservoir_coefficients)

DEFAULT_PARAMS = dict(
    v=1.0,                      # channel flow velocity, m/s (v_mode 'const'; reference velocity for 'slope')
    v_mode="const",             # 'const' or 'slope' (v = v*sqrt(slope/slope_ref) clipped to [v_min, v_max])
    slope_ref=None,             # None = median slope of the network (needs the reach_table slope column)
    v_min=0.3, v_max=3.0,
    k_loc=0.5,                  # residence time of the local (hillslope) linear reservoir, days; 0 = none
    k_gw=45.0,                  # residence time of the slow (groundwater) reservoir of the bias correction, days;
                                # only used for reaches whose fast fraction f < 1 (scale file)
    store_min_upland=100.0,     # km2: reaches with upland >= this are stored
    spinup_days=365,            # first days flagged as spin-up (kept, not deleted)
    catch_to_m3s=1e6 / 1000.0 / 86400.0,   # mm/day * km2 -> m3/s
)


# ----------------------------------------------------------------------------------------------- utilities
def _win_memory_counters():
    """(peak working set, current working set) in bytes on Windows via psapi, else None."""
    class PMC(ctypes.Structure):
        _fields_ = [("cb", ctypes.c_ulong), ("PageFaultCount", ctypes.c_ulong),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]
    pmc = PMC(); pmc.cb = ctypes.sizeof(PMC)
    k32 = ctypes.windll.kernel32
    k32.GetCurrentProcess.restype = ctypes.c_void_p          # pseudo-handle must stay 64-bit
    fn = ctypes.windll.psapi.GetProcessMemoryInfo
    fn.argtypes = [ctypes.c_void_p, ctypes.POINTER(PMC), ctypes.c_ulong]
    if fn(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
        return pmc.PeakWorkingSetSize, pmc.WorkingSetSize
    return None


def peak_rss_mb():
    """Peak resident memory of this process in MB (Windows psapi; resource on Unix; None if unknown)."""
    try:
        if sys.platform.startswith("win"):
            c = _win_memory_counters()
            return c[0] / 2 ** 20 if c else None
        import resource
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return r / 1024.0 if sys.platform != "darwin" else r / 2 ** 20
    except Exception:
        return None


def rss_mb():
    """Current resident memory (working set) of this process in MB (Windows only; None elsewhere / unknown)."""
    try:
        if sys.platform.startswith("win"):
            c = _win_memory_counters()
            return c[1] / 2 ** 20 if c else None
    except Exception:
        return None
    return None


def _log(msg, fh=None):
    line = time.strftime("%H:%M:%S ") + str(msg)
    print(line, flush=True)
    if fh is not None:
        fh.write(line + "\n"); fh.flush()


# ----------------------------------------------------------------------------------------------- network
def build_topology(hyriv, next_down):
    """idx_down (row of downstream reach, -1 at outlets or when NEXT_DOWN is not in the file) and the
    children CSR (ptr, ch): children of row i are ch[ptr[i]:ptr[i+1]]."""
    hyriv = np.asarray(hyriv, dtype=np.int64); next_down = np.asarray(next_down, dtype=np.int64)
    n = len(hyriv)
    order = np.argsort(hyriv, kind="stable"); hs = hyriv[order]
    pos = np.clip(np.searchsorted(hs, next_down), 0, max(n - 1, 0))
    ok = (hs[pos] == next_down) & (next_down != 0)
    idx_down = np.where(ok, order[pos], -1).astype(np.int64)
    if np.any(idx_down == np.arange(n)):
        raise ValueError("self-loop in NEXT_DOWN")
    has = idx_down >= 0
    cnt = np.bincount(idx_down[has], minlength=n)
    ptr = np.zeros(n + 1, dtype=np.int64); ptr[1:] = np.cumsum(cnt)
    ch = np.argsort(idx_down, kind="stable")[int(n - has.sum()):].astype(np.int64)
    return idx_down, ptr, ch


class Network:
    """Reach arrays (same row order as reaches_tr_bbox.npz) plus derived topology."""
    REQ = ("hyriv", "next_down", "catch", "upland", "length")
    OPT = ("dis", "ord", "main_riv", "x0", "y0", "x1", "y1", "slope", "hybas6")

    def __init__(self, **arr):
        for k in self.REQ:
            if k not in arr:
                raise KeyError("network needs key " + k)
        self.hyriv = np.asarray(arr["hyriv"], dtype=np.int64)
        self.next_down = np.asarray(arr["next_down"], dtype=np.int64)
        self.catch = np.asarray(arr["catch"], dtype=np.float64)
        self.upland = np.asarray(arr["upland"], dtype=np.float64)
        self.length = np.asarray(arr["length"], dtype=np.float64)
        self.n = len(self.hyriv)
        for k in self.OPT:
            setattr(self, k, np.asarray(arr[k]) if k in arr and arr[k] is not None else None)
        if self.main_riv is None:
            self.main_riv = np.zeros(self.n, dtype=np.int64)
        self.idx_down, self.ch_ptr, self.ch_idx = build_topology(self.hyriv, self.next_down)
        self._pos = None

    def pos(self, ids):
        """rows of HYRIV_IDs (-1 if absent)."""
        if self._pos is None:
            self._pos = {int(h): i for i, h in enumerate(self.hyriv)}
        return np.array([self._pos.get(int(h), -1) for h in np.atleast_1d(ids)], dtype=np.int64)

    def midpoints(self):
        if self.x0 is None:
            raise ValueError("network has no vertex coordinates")
        return 0.5 * (self.x0 + self.x1), 0.5 * (self.y0 + self.y1)

    def children(self, i):
        return self.ch_idx[self.ch_ptr[i]:self.ch_ptr[i + 1]]

    def select_basins(self, basins):
        """boolean mask of reaches: basins = 'all', or an iterable of MAIN_RIV ids."""
        if basins is None or (isinstance(basins, str) and basins.lower() == "all"):
            return np.ones(self.n, dtype=bool)
        ids = np.array([int(b) for b in basins], dtype=np.int64)
        return np.isin(self.main_riv, ids)

    def roots(self, sel=None):
        """rows with no downstream reach inside the selection (outlets, border, or basin boundary)."""
        if sel is None:
            return np.where(self.idx_down < 0)[0]
        down_in = (self.idx_down >= 0) & sel[np.clip(self.idx_down, 0, self.n - 1)]
        return np.where(sel & ~down_in)[0]


def load_network(path=NET_PATH, reach_table=REACH_TABLE):
    """Network from reaches_tr_bbox.npz; slope / hybas6 attached from cache/reach_table.npz when available."""
    z = np.load(path)
    arr = {k: z[k] for k in z.files}          # each key read once (npz decompresses on every access)
    extra = {}
    if reach_table and os.path.exists(reach_table):
        try:
            t = np.load(reach_table)
            keys = t.files
            hy = t["hyriv"] if "hyriv" in keys else None
            if hy is None or np.array_equal(hy, arr["hyriv"]):
                for k in ("slope", "hybas6"):
                    if k in keys:
                        extra[k] = t[k]
        except Exception as e:      # optional file, may be half-written by another agent
            print("reach_table not used:", e)
    return Network(**arr, **extra)


# ----------------------------------------------------------------------------------------------- runoff members
class Member:
    """Daily runoff (mm/day) on land cells: ro [n_cell, n_days] float32, cell coordinates and a cKDTree."""

    def __init__(self, name, dates, ro_cells, cell_lon, cell_lat, lat=None, lon=None, units_note=""):
        self.name = name
        self.dates = np.asarray(dates).astype("datetime64[D]")
        self.ro = np.ascontiguousarray(ro_cells, dtype=np.float32)
        self.cell_lon = np.asarray(cell_lon, dtype=np.float64)
        self.cell_lat = np.asarray(cell_lat, dtype=np.float64)
        self.lat, self.lon = lat, lon
        self.units_note = units_note
        self.n_days = len(self.dates)
        self.tree = cKDTree(np.c_[self.cell_lon, self.cell_lat])
        if self.n_days > 1 and not np.all(np.diff(self.dates) == np.timedelta64(1, "D")):
            raise ValueError("member dates are not contiguous daily")

    def cells_for(self, x, y):
        """nearest land cell (row of self.ro) for points (lon, lat)."""
        return self.tree.query(np.c_[np.atleast_1d(x), np.atleast_1d(y)])[1].astype(np.int64)

    def subset(self, start=None, end=None):
        d0 = self.dates[0] if start is None else np.datetime64(start, "D")
        d1 = self.dates[-1] if end is None else np.datetime64(end, "D")
        m = (self.dates >= d0) & (self.dates <= d1)
        return Member(self.name, self.dates[m], self.ro[:, m], self.cell_lon, self.cell_lat, self.lat, self.lon,
                      self.units_note)


def _cells_to_member(name, dates, lat, lon, ro, land, units_note=""):
    """ro [n_cell, n_days] on the cells land (bool [lat, lon]) -> Member; units detected from the land mean."""
    ro = np.ascontiguousarray(ro, dtype=np.float32)
    np.nan_to_num(ro, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    mean = float(np.mean(ro, dtype=np.float64)) if ro.size else 1.0
    if mean < 1e-3:               # kg m-2 s-1 (land mean ~2e-6) rather than mm/day (~0.2)
        ro *= np.float32(86400.0)
        units_note += " converted kg m-2 s-1 -> mm/day (x86400)"
    else:
        units_note += " input already mm/day"
    LO, LA = np.meshgrid(lon, lat)
    return Member(name, dates, ro, LO[land], LA[land], lat, lon, units_note.strip())


def _grid_to_member(name, dates, lat, lon, ro3d, land=None, units_note=""):
    """ro3d [day, lat, lon] -> Member on land cells (land = finite on every day and max > 0 when not given).
    Slices to the finite cells first so that no second full-grid copy is made."""
    if land is None:
        fin = np.isfinite(ro3d).all(axis=0)
        ro = ro3d[:, fin].T                            # [n_fin, n_days], the only large copy
        keep = np.max(ro, axis=1) > 0
        if not keep.all():
            ro = ro[keep]
        land = np.zeros(fin.shape, dtype=bool); land[fin] = keep
    else:
        ro = ro3d[:, land].T
    return _cells_to_member(name, dates, lat, lon, ro, land, units_note)


def _load_era5(d, verbose=True):
    """ERA5 yearly files -> (dates, lat, lon, ro [n_land, n_days] float32, land mask, note).  Two cheap passes
    over the small yearly files: (1) grid, dates and land mask (finite on every day of every year and runoff > 0
    somewhere in the record), (2) the final [n_land, n_days] array is allocated once and each year is sliced to the
    land cells straight into its column block (duplicate days across files: first occurrence kept, days sorted), so
    the peak is the final array plus one year of the full grid (no full-grid concatenation, no second copy).
    Gaps (partial years): only the leading contiguous block of days is kept (the real cache ends 2024-07-31, then
    2025-01..07 and 2026-01..07 follow after gaps); the dropped days are listed in the returned note."""
    files = sorted(glob.glob(os.path.join(d, "era5_sro_daily_*.npz")))
    if not files:
        raise FileNotFoundError("no ERA5 sro files in " + d)
    lat = lon = None; fin_all = None; pos_any = None; kept = []; date_parts = []
    for f in files:                                   # pass 1
        z = np.load(f)
        a = z["sro"]
        if lat is None:
            lat, lon = z["lat"], z["lon"]
        if a.shape[1:] != (len(lat), len(lon)):
            print("skip (grid mismatch)", f); continue
        fin = np.isfinite(a).all(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mx = np.nanmax(a, axis=0)
        pos = fin & (mx > 0)
        fin_all = fin if fin_all is None else (fin_all & fin)
        pos_any = pos if pos_any is None else (pos_any | pos)
        kept.append(f); date_parts.append(np.asarray(z["dates"]).astype("datetime64[D]"))
        del a, z
    land = fin_all & pos_any
    all_dates = np.concatenate(date_parts)
    dates, first = np.unique(all_dates, return_index=True)       # sorted unique days, first occurrence kept
    # partial years (2024-07-31 | 2025-01-01 | 2025-07-31 | 2026-01-01 in the real cache): the routing needs one
    # contiguous daily record, so only the leading contiguous block is kept and the days after the first gap are
    # dropped (reported in the note; nothing is filled)
    gap = np.flatnonzero(np.diff(dates) != np.timedelta64(1, "D"))
    dropped = ""
    if len(gap):
        n_keep = int(gap[0]) + 1
        tail = dates[n_keep:]
        brk = np.r_[0, np.flatnonzero(np.diff(tail) != np.timedelta64(1, "D")) + 1, len(tail)]
        rng = ", ".join("%s..%s" % (tail[a], tail[b - 1]) for a, b in zip(brk[:-1], brk[1:]))
        dropped = " dropped %d days after the gap at %s (%s)" % (len(tail), dates[n_keep - 1], rng)
        dates = dates[:n_keep]; first = first[:n_keep]
    keep_global = np.zeros(len(all_dates), dtype=bool); keep_global[first] = True
    ro = np.empty((int(land.sum()), len(dates)), dtype=np.float32)
    off = 0
    for f, dd in zip(kept, date_parts):               # pass 2
        keep = keep_global[off:off + len(dd)]; off += len(dd)
        if not keep.any():
            continue
        a = np.load(f)["sro"]
        idx = np.flatnonzero(keep)
        if len(idx) == idx[-1] - idx[0] + 1:          # contiguous kept days: a view, no copy of the year
            blk = a[idx[0]:idx[-1] + 1]
        else:
            blk = a[idx]
        cols = np.searchsorted(dates, dd[idx])
        if len(cols) == cols[-1] - cols[0] + 1:
            ro[:, cols[0]:cols[-1] + 1] = blk[:, land].T
        else:
            ro[:, cols] = blk[:, land].T
        del a, blk
    note = "ERA5 surface runoff sro (%d files);%s" % (len(kept), (dropped + ";") if dropped else "")
    if verbose:
        print("era5: %d files, %d land cells (finite every day, runoff > 0 in the record) of %d, %d contiguous days kept of %d unique (%d rows read);%s" % (
            len(kept), int(land.sum()), land.size, len(dates), len(dates) + (len(tail) if dropped else 0), len(all_dates),
            dropped or " no gaps"), flush=True)
    return dates, lat, lon, ro, land, note


def load_member(member="merra2", start=None, end=None, path=None, verbose=True):
    """'merra2': RUNOFF+BASEFLOW from merra2_daily.npz (1980-2026).  'era5': cache/era5_sro/era5_sro_daily_YYYY.npz.
    Returns a Member with ro in mm/day on land cells."""
    t0 = time.time()
    if member == "merra2":
        p = path or MERRA2_PATH
        z = np.load(p)
        dates = z["dates"]; lat = z["lat"]; lon = z["lon"]
        ro = z["RUNOFF"]              # float32 [day, lat, lon]
        ro += z["BASEFLOW"]           # in place, each key read once
        land = np.isfinite(ro[0])
        note = "MERRA-2 RUNOFF+BASEFLOW;"
        mem = _grid_to_member("merra2", dates, lat, lon, ro, land=land, units_note=note)
        del ro
    elif member == "era5":
        dates, lat, lon, ro, land, note = _load_era5(path or ERA5_DIR, verbose=verbose)
        mem = _cells_to_member("era5", dates, lat, lon, ro, land, units_note=note)
        del ro
    else:
        raise ValueError("member must be 'merra2' or 'era5'")
    if start is not None or end is not None:
        mem = mem.subset(start, end)
    if verbose:
        print("member %s: %d land cells x %d days (%s .. %s), %s, land-mean %.3f mm/day, %.1f s" % (
            mem.name, mem.ro.shape[0], mem.n_days, mem.dates[0], mem.dates[-1], mem.units_note,
            float(mem.ro.mean(dtype=np.float64)), time.time() - t0), flush=True)
    return mem


# ----------------------------------------------------------------------------------------------- engine pieces
def reservoir_coefficients(tau):
    """Daily-mean outflow filter of a linear reservoir with residence time tau (days) fed by a piecewise-constant
    daily inflow:  Q[t] = b0 I[t] + b1 I[t-1] + a Q[t-1]  with  a = exp(-1/tau), c = tau (1-a), b0 = 1-c, b1 = c-a.
    Unit gain (b0 + b1 = 1 - a), mean delay exactly tau, b0, b1 >= 0 for every tau > 0; tau <= 0 or NaN gives the
    pass-through (1, 0, 0).  Vectorised over tau; returns floats for a scalar tau, float64 arrays otherwise."""
    t = np.asarray(tau, dtype=np.float64)
    pos = t > 0
    ts = np.where(pos, t, 1.0)
    a = np.where(pos, np.exp(-1.0 / ts), 0.0)
    c = np.where(pos, ts * (1.0 - a), 0.0)
    b0 = 1.0 - c
    b1 = c - a
    if np.ndim(tau) == 0:
        return float(b0), float(b1), float(a)
    return b0, b1, a


_COEF_CACHE = {}        # residence time (float days) -> (b0, b1, a): one reservoir_coefficients call per distinct value


def cached_coefficients(tau):
    """(b0, b1, a) of reservoir_coefficients(float(tau)), computed once per distinct value and cached in _COEF_CACHE
    (per-reach k_gw from the scale file: a few distinct values on thousands of reaches, one exp per value).  The cached
    tuple is exactly what reservoir_coefficients returns, so the filters are bitwise the uncached ones."""
    k = float(tau)
    c = _COEF_CACHE.get(k)
    if c is None:
        c = reservoir_coefficients(k)
        _COEF_CACHE[k] = c
    return c


def local_response(q, k_loc):
    """linear reservoir with residence time k_loc days (daily-mean outflow, exact for constant inflow over the day)."""
    if k_loc is None or k_loc <= 0:
        return np.asarray(q, dtype=np.float64)
    b0, b1, a = cached_coefficients(k_loc)
    return lfilter([b0, b1], [1.0, -a], np.asarray(q, dtype=np.float64))


def local_corrected(q, params=None, f=1.0, s=None, k_gw=None):
    """two-component local response of a raw local inflow series q (m3/s):
        s [ f R_fast(q) + (1 - f) R_slow(R_fast(q)) ],  R_fast = local_response(., k_loc),  R_slow = local_response(., k_gw).
    s (multiplier, None = 1) is applied to q before the filters (linear, so identical to the formula); f = 1 returns
    R_fast(s q) itself (no slow filter evaluated, bitwise the single-reservoir response), f = 0 the slow response
    alone.  Both filters have unit gain, so the long-term mean is s x mean(q) for every f; the mean delay of the
    response is k_loc + (1 - f) k_gw.  The slow store is fed by the FAST response (9 Sep 2026; before, by q itself, a
    difference of one k_loc = 0.5 d inside a 20 to 120 d store) so that the correction commutes exactly with the
    routing: the corrected outlet series of a basin is s [ f X + (1 - f) R_slow(X) ] with X its raw routed contribution,
    which is what the calibration (22_calibrate_f.py) fits and 23_verify_v1c.py checks.  k_gw (days) overrides
    params['k_gw'] when given, finite and positive (per-reach residence time of the joint f / k_gw calibration);
    otherwise the global parameter is used.  The filter coefficients of both reservoirs come from cached_coefficients
    (one reservoir_coefficients call per distinct residence time, so a national run with a few distinct per-reach k_gw
    values evaluates the exponential a handful of times); the scalar and the per-reach path share every operation, so a
    per-reach value equal to the scalar gives the bitwise same series (test_route.py, Seyhan run test_seyhan_kgwvec)."""
    params = dict(DEFAULT_PARAMS, **(params or {}))
    q = np.asarray(q, dtype=np.float64)
    if s is not None and s != 1.0:
        q = q * float(s)
    f = float(f)
    if not np.isfinite(f):
        f = 1.0
    f = min(max(f, 0.0), 1.0)
    fast = local_response(q, params["k_loc"])
    if f >= 1.0:
        return fast
    kg = params["k_gw"]
    if k_gw is not None and np.isfinite(k_gw) and float(k_gw) > 0:
        kg = float(k_gw)
    slow = local_response(fast, kg)          # slow store fed by the fast response: the correction commutes exactly with the routing
    if f <= 0.0:
        return slow
    return f * fast + (1.0 - f) * slow


def local_inflow(net, mem, i, params, scale=None, cells=None, frac=None, kgw=None):
    """local inflow of reach i (m3/s, float64 [n_days]) after the local response.
    scale: per-reach multipliers s (network row order, None = 1); frac: per-reach fast fractions f (None = 1, the
    single-reservoir response); kgw: per-reach slow residence times in days (None or NaN entries = params['k_gw']);
    cells: precomputed nearest-land-cell rows for all reaches (mem.cells_for(*net.midpoints()))."""
    params = dict(DEFAULT_PARAMS, **(params or {}))
    c = int(cells[i]) if cells is not None else int(mem.cells_for(*[v[i] for v in net.midpoints()])[0])
    f = net.catch[i] * params["catch_to_m3s"]
    if scale is not None:
        f *= float(scale[i])
    q = mem.ro[c].astype(np.float64) * f
    if frac is None:
        return local_response(q, params["k_loc"])
    return local_corrected(q, params, f=float(frac[i]), k_gw=(None if kgw is None else float(kgw[i])))


def route_along_path(x, rows, b0, b1, a):
    """route a daily series x through the channel reservoirs of the reaches `rows` in order (upstream first):
    x -> lfilter([b0_r, b1_r], [1, -a_r], x) for every r.  With the per-reach coefficients of channel_filters this is
    exactly the contribution that an inflow entering at the first row makes to the outflow of the last row (the engine
    is linear, so contributions add along the network).  Used by the sequential calibration (22_calibrate_f.py) to
    separate the routed inflow of the upstream basins from a basin's own local contribution."""
    y = np.asarray(x, dtype=np.float64)
    for r in np.atleast_1d(rows).tolist():
        y = lfilter([b0[r], b1[r]], [1.0, -a[r]], y)
    return y


def velocity_info(net, params):
    """per-reach channel velocity (m/s) and a dict describing what was actually used: v_mode (effective),
    slope_ref (effective), realised v min / median / max, fraction of reaches clipped at v_min / v_max, warning."""
    params = dict(DEFAULT_PARAMS, **(params or {}))
    v0 = float(params["v"]); mode = str(params.get("v_mode", "const") or "const").lower()
    v = np.full(net.n, v0)
    info = dict(v_mode="const", v_mode_requested=mode, v=v0, slope_ref=None, v_min_realised=v0,
                v_median_realised=v0, v_max_realised=v0, frac_at_v_min=0.0, frac_at_v_max=0.0, warning="")
    if mode == "slope":
        if net.slope is None:
            info["warning"] = ("v_mode 'slope' requested but the network has no slope column (cache/reach_table.npz "
                               "missing, unreadable or in another row order): falling back to v_mode 'const'")
            warnings.warn(info["warning"], RuntimeWarning)
        else:
            s = np.asarray(net.slope, dtype=np.float64)
            sref = params.get("slope_ref")
            if sref is None or not np.isfinite(sref) or sref <= 0:
                sref = float(np.nanmedian(s[np.isfinite(s) & (s > 0)]))
            s = np.clip(np.nan_to_num(s, nan=sref, posinf=sref, neginf=sref), 1e-9, None)
            v = np.clip(v0 * np.sqrt(s / sref), params["v_min"], params["v_max"])
            info.update(v_mode="slope", slope_ref=float(sref), v_min_realised=float(v.min()),
                        v_median_realised=float(np.median(v)), v_max_realised=float(v.max()),
                        frac_at_v_min=float(np.mean(v <= params["v_min"] * (1 + 1e-9))),
                        frac_at_v_max=float(np.mean(v >= params["v_max"] * (1 - 1e-9))))
    elif mode != "const":
        raise ValueError("v_mode must be 'const' or 'slope', got %r" % mode)
    return v, info


def velocity(net, params):
    """per-reach channel velocity (m/s)."""
    return velocity_info(net, params)[0]


def channel_coefficients(net, params):
    """tau_i (days) and a_i = exp(-1/tau_i) (the reservoir's daily decay); a_i = 0 for zero-length reaches."""
    v = velocity(net, params)
    tau = net.length * 1000.0 / (v * 86400.0)
    return tau, reservoir_coefficients(tau)[2]


def channel_filters(net, params):
    """tau_i, a_i, b0_i, b1_i of every reach (lfilter([b0_i, b1_i], [1, -a_i]) is the channel step) and the velocity info."""
    v, info = velocity_info(net, params)
    tau = net.length * 1000.0 / (v * 86400.0)
    b0, b1, a = reservoir_coefficients(tau)
    return tau, a, b0, b1, info


def postorder(net, sel=None):
    """DFS post-order over the selected reaches from every root: children before parent, and the whole
    sub-tree of a child before the next child.  Returns (order, depth) with depth = stack depth per row."""
    n = net.n
    if sel is None:
        sel = np.ones(n, dtype=bool)
    roots = net.roots(sel)
    ptr, ch = net.ch_ptr, net.ch_idx
    order = np.empty(int(sel.sum()), dtype=np.int64); depth = np.zeros(n, dtype=np.int32)
    k = 0
    for r in roots:
        stack = [(int(r), ptr[r])]
        depth[r] = 1
        while stack:
            node, p = stack[-1]
            end = ptr[node + 1]
            # advance to the next selected child
            while p < end and not sel[ch[p]]:
                p += 1
            if p < end:
                c = int(ch[p]); stack[-1] = (node, p + 1)
                depth[c] = len(stack) + 1
                stack.append((c, ptr[c]))
            else:
                stack.pop(); order[k] = node; k += 1
    if k != len(order):
        raise RuntimeError("post-order visited %d of %d selected reaches (cycle or disconnected?)" % (k, len(order)))
    return order, depth


def route(net, qloc_fn, n_days, params=None, sel=None, store=None, out_path=None, dtype=np.float32, verbose=False):
    """Route local inflows through the network.
    qloc_fn(i) -> float64 [n_days] local inflow of row i (after the local response).
    sel: boolean mask of reaches to route (default all); store: boolean mask of reaches to keep
    (default upland >= store_min_upland).  out_path: .npy written row by row through a file handle (the stored
    rows come in post-order, which is the row order) and returned as a read-only memmap; else in-memory array.
    Returns dict(Q, rows, hyriv, order, depth, tau, a, b0, b1, v_info, cacc, max_frontier, n_routed, n_store,
    seconds, params)."""
    params = dict(DEFAULT_PARAMS, **(params or {}))
    n = net.n
    sel = np.ones(n, dtype=bool) if sel is None else np.asarray(sel, dtype=bool)
    if store is None:
        store = net.upland >= params["store_min_upland"]
    store = np.asarray(store, dtype=bool) & sel
    tau, a, b0, b1, v_info = channel_filters(net, params)
    order, depth = postorder(net, sel)
    rows = order[store[order]]                      # stored rows in post-order (sequential writes)
    row_of = np.full(n, -1, dtype=np.int64); row_of[rows] = np.arange(len(rows))
    dtype = np.dtype(dtype)
    fh = None; Q = None
    if out_path is not None and len(rows) > 0:
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        fh = open(out_path, "wb")
        np.lib.format.write_array_header_1_0(fh, dict(descr=np.lib.format.dtype_to_descr(dtype), fortran_order=False,
                                                      shape=(len(rows), n_days)))
    else:
        Q = np.zeros((len(rows), n_days), dtype=dtype)
    idx_down = net.idx_down
    cacc = np.zeros(n, dtype=np.float64)            # accumulated catchment inside the selection
    inflow = {}                                     # pending inflow accumulators, one per tree level
    max_front = 0; n_written = 0
    t0 = time.time()
    for cnt, i in enumerate(order.tolist()):
        I = qloc_fn(i)
        acc = inflow.pop(i, None)
        if acc is not None:
            I = I + acc
        Qi = lfilter([b0[i], b1[i]], [1.0, -a[i]], I)      # daily-mean reservoir outflow, always a fresh array
        cacc[i] += net.catch[i]
        j = int(idx_down[i])
        if j >= 0 and sel[j]:
            cacc[j] += cacc[i]
            if j in inflow:
                inflow[j] += Qi
            else:
                inflow[j] = Qi
            if len(inflow) > max_front:
                max_front = len(inflow)
        r = row_of[i]
        if r >= 0:
            if fh is not None:
                if r != n_written:
                    raise RuntimeError("stored rows out of order (row %d, written %d)" % (r, n_written))
                fh.write(np.ascontiguousarray(Qi, dtype=dtype).tobytes())
            else:
                Q[r] = Qi
            n_written += 1
        if verbose and (cnt + 1) % 5000 == 0:
            print("  routed %d / %d reaches, %.1f s, frontier %d" % (cnt + 1, len(order), time.time() - t0, len(inflow)), flush=True)
    if inflow:
        raise RuntimeError("inflow accumulators left over: %d" % len(inflow))
    if fh is not None:
        fh.close()
        if n_written != len(rows):
            raise RuntimeError("wrote %d rows, expected %d" % (n_written, len(rows)))
        Q = np.load(out_path, mmap_mode="r")
    elif out_path is not None:                      # nothing to store: still leave a valid (empty) file
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        np.save(out_path, Q)
    return dict(Q=Q, rows=rows, hyriv=net.hyriv[rows], order=order, depth=depth, tau=tau, a=a, b0=b0, b1=b1,
                v_info=v_info, cacc=cacc, max_frontier=max_front, n_routed=len(order), n_store=len(rows),
                seconds=time.time() - t0, params=params)


# ----------------------------------------------------------------------------------------------- full run
def load_scale(scale_file, net):
    """per-reach bias-correction arrays from an npz -> (s, f, info), both float64 [net.n] in network row order.
    Keys: 's' (multiplier; the old key 'scale' is accepted as an alias), optional 'f' (fast fraction 0..1, default 1),
    optional 'kgw' (slow residence time in days per reach, from the joint f / k_gw calibration; missing key, missing
    reach or non-positive value = NaN = the run's global k_gw), optional 'hyriv' (ids in any order, matched by id;
    without it the arrays must be in network row order).
    Reaches missing from the file, non-finite values: s = 1, f = 1; f is clipped to [0, 1].
    info: file name, keys, n_file, n_matched, means over the file and over the network, n_f_clipped, and
    'kgw_reach' (float64 [net.n], NaN where the global k_gw applies) with n_kgw_reach / kgw_median_reach."""
    z = np.load(scale_file)
    keys = list(z.files)
    if "s" in keys:
        s_in = np.asarray(z["s"], dtype=np.float64)
    elif "scale" in keys:
        s_in = np.asarray(z["scale"], dtype=np.float64)
    else:
        raise KeyError("scale file %s has neither 's' nor 'scale' (keys %s)" % (scale_file, keys))
    f_in = np.asarray(z["f"], dtype=np.float64) if "f" in keys else np.ones(len(s_in))
    if len(f_in) != len(s_in):
        raise ValueError("scale file: len(f) %d != len(s) %d" % (len(f_in), len(s_in)))
    k_in = np.asarray(z["kgw"], dtype=np.float64) if "kgw" in keys else np.full(len(s_in), np.nan)
    if len(k_in) != len(s_in):
        raise ValueError("scale file: len(kgw) %d != len(s) %d" % (len(k_in), len(s_in)))
    hy = np.asarray(z["hyriv"], dtype=np.int64) if "hyriv" in keys else None
    z.close()
    n_file = len(s_in)
    s = np.ones(net.n); f = np.ones(net.n); kg = np.full(net.n, np.nan)
    if hy is not None:
        if len(hy) != n_file:
            raise ValueError("scale file: len(hyriv) %d != len(s) %d" % (len(hy), n_file))
        if np.array_equal(hy, net.hyriv):
            s[:] = s_in; f[:] = f_in; kg[:] = k_in; n_matched = net.n
        else:
            rows = net.pos(hy); ok = rows >= 0
            s[rows[ok]] = s_in[ok]; f[rows[ok]] = f_in[ok]; kg[rows[ok]] = k_in[ok]; n_matched = int(ok.sum())
    else:
        if n_file != net.n:
            raise ValueError("scale file without 'hyriv': length %d != network %d" % (n_file, net.n))
        s[:] = s_in; f[:] = f_in; kg[:] = k_in; n_matched = net.n
    s = np.where(np.isfinite(s), s, 1.0)
    f = np.where(np.isfinite(f), f, 1.0)
    kg = np.where(np.isfinite(kg) & (kg > 0), kg, np.nan)
    n_clip = int(((f < 0.0) | (f > 1.0)).sum())
    f = np.clip(f, 0.0, 1.0)
    fin_s = np.isfinite(s_in); fin_f = np.isfinite(f_in); fin_k = np.isfinite(kg)
    info = dict(file=str(scale_file), keys=keys, n_file=int(n_file), n_matched=int(n_matched),
                s_mean_file=float(s_in[fin_s].mean()) if fin_s.any() else None,
                f_mean_file=float(np.clip(f_in[fin_f], 0, 1).mean()) if fin_f.any() else None,
                s_mean_net=float(s.mean()), f_mean_net=float(f.mean()),
                n_f_lt1_net=int((f < 1.0).sum()), n_f_clipped=n_clip,
                kgw_reach=kg, n_kgw_reach=int(fin_k.sum()),
                kgw_median_reach=float(np.median(kg[fin_k])) if fin_k.any() else None,
                kgw_min_reach=float(kg[fin_k].min()) if fin_k.any() else None,
                kgw_max_reach=float(kg[fin_k].max()) if fin_k.any() else None)
    return s, f, info


def kgw_provenance(params, scale_file, sinfo, kgw_reach, kgw, frac, sel):
    """Where the slow residence time k_gw of every selected reach comes from (recorded as params_json['k_gw_provenance']
    of the index and returned by run_member; 9 Sep 2026, per-reach k_gw of the joint f / k_gw calibration).
    source 'scale_file:kgw': per-reach values from the key 'kgw' of the scale file on n_from_file_sel selected reaches, the
    scalar params['k_gw'] on the n_scalar_sel reaches without a finite positive value; source 'params:k_gw': the scalar on
    every selected reach (no scale file, a file without the key, or a key without a usable value).  Also the distinct
    effective values over the selection (listed when at most 20), min / median / max, the number of reaches where the
    slow store is active (f < 1) and a one-line note for the log and the paper."""
    k0 = float(params["k_gw"])
    n_sel = int(sel.sum())
    if kgw is None or kgw_reach is None:
        eff = np.full(n_sel, k0); from_file = np.zeros(n_sel, dtype=bool)
    else:
        eff = np.asarray(kgw, dtype=np.float64)[sel]; from_file = np.isfinite(kgw_reach)[sel]
    active = (np.asarray(frac)[sel] < 1.0) if frac is not None else np.zeros(n_sel, dtype=bool)
    vals = np.unique(eff) if n_sel else np.array([])
    vals_active = np.unique(eff[active]) if active.any() else np.array([])
    per_reach = bool(from_file.any())
    has_key = bool(scale_file) and "kgw" in list(sinfo.get("keys", []))
    fname = os.path.basename(str(scale_file)) if scale_file else ""
    if per_reach:
        note = ("per-reach k_gw from key 'kgw' of %s on %d of %d selected reaches (%d fall back to the scalar %g d); %d distinct value(s)%s; "
                "slow store active (f < 1) on %d selected reaches (%d with a file value)" % (
                    fname, int(from_file.sum()), n_sel, int((~from_file).sum()), k0, len(vals),
                    (" " + ", ".join("%g" % v for v in vals)) if len(vals) <= 20 else " (min %g, median %g, max %g d)" % (
                        eff.min(), np.median(eff), eff.max()),
                    int(active.sum()), int((active & from_file).sum())))
    elif not scale_file:
        note = "scalar k_gw = %g d (params / --kgw) on every selected reach: no scale file, slow store inactive (f = 1)" % k0
    elif has_key:
        note = ("scalar k_gw = %g d (params / --kgw) on every selected reach: key 'kgw' of %s has no finite positive value matched to "
                "the selection; slow store active (f < 1) on %d selected reaches" % (k0, fname, int(active.sum())))
    else:
        note = ("scalar k_gw = %g d (params / --kgw) on every selected reach: %s has no 'kgw' key; slow store active (f < 1) on %d "
                "selected reaches" % (k0, fname, int(active.sum())))
    return dict(source=("scale_file:kgw" if per_reach else "params:k_gw"), scalar=k0, file=(str(scale_file) if scale_file else ""),
                key=("kgw" if per_reach else ""), key_present=has_key, n_sel=n_sel, n_from_file_sel=int(from_file.sum()),
                n_scalar_sel=int((~from_file).sum()), n_slow_active_sel=int(active.sum()),
                n_slow_active_from_file_sel=int((active & from_file).sum()), n_distinct_sel=int(len(vals)),
                n_distinct_active_sel=int(len(vals_active)), values_sel=([float(v) for v in vals] if len(vals) <= 20 else None),
                min_sel=(float(eff.min()) if n_sel else None), median_sel=(float(np.median(eff)) if n_sel else None),
                max_sel=(float(eff.max()) if n_sel else None), uniform=bool(len(vals) <= 1), note=note)


def run_member(member="merra2", basins="all", tag="run", params=None, scale_file=None, store_ids=None,
               out_dir=OUT_DIR, net=None, mem=None, start=None, end=None, log=None):
    """Route one runoff member over the selected basins and write
    <out_dir>/Q_<member>_<tag>.npy (float32 [n_store, n_days], streamed) + Q_<member>_<tag>_index.npz.
    The index carries the effective slow residence time per stored reach ('kgw'), whether it came from the scale file
    ('kgw_from_file') and, in params_json, 'k_gw_provenance' (kgw_provenance) next to 'scale_info'."""
    t0 = time.time()
    params = dict(DEFAULT_PARAMS, **(params or {}))
    fh = open(log, "a") if isinstance(log, str) else None
    L = lambda m: _log(m, fh)
    if net is None:
        net = load_network()
    if mem is None:
        mem = load_member(member, start=start, end=end)
    elif start is not None or end is not None:
        mem = mem.subset(start, end)
    sel = net.select_basins(basins)
    L("member %s, basins %s: %d reaches selected of %d" % (member, basins, int(sel.sum()), net.n))
    xm, ym = net.midpoints()
    cells = mem.cells_for(xm, ym)
    kgw = None; kgw_reach = None
    if scale_file:
        scale, frac, sinfo = load_scale(scale_file, net)
        kgw_reach = sinfo.pop("kgw_reach")                      # float64 [n], NaN = global k_gw
        if np.isfinite(kgw_reach).any():
            kgw = np.where(np.isfinite(kgw_reach), kgw_reach, float(params["k_gw"]))
        sinfo.update(s_mean_sel=float(scale[sel].mean()), f_mean_sel=float(frac[sel].mean()),
                     n_f_lt1_sel=int((frac[sel] < 1.0).sum()), k_gw=float(params["k_gw"]),
                     n_kgw_reach_sel=int(np.isfinite(kgw_reach[sel]).sum()), kgw_per_reach=bool(kgw is not None))
        sinfo["shape_corrected"] = bool(sinfo["n_f_lt1_sel"] > 0)
        L("scale file %s: keys %s, %d rows, %d matched to the network; s mean %.3f (selected %.3f), f mean %.3f "
          "(selected %.3f), %d selected reaches with f < 1 (slow reservoir k_gw = %.1f d%s), %d f values clipped to [0, 1]" % (
              sinfo["file"], sinfo["keys"], sinfo["n_file"], sinfo["n_matched"], sinfo["s_mean_net"], sinfo["s_mean_sel"],
              sinfo["f_mean_net"], sinfo["f_mean_sel"], sinfo["n_f_lt1_sel"], sinfo["k_gw"],
              ("; per-reach kgw on %d reaches of the file, %d selected, median %.0f d, range %.0f-%.0f d" % (
                  sinfo["n_kgw_reach"], sinfo["n_kgw_reach_sel"], sinfo["kgw_median_reach"], sinfo["kgw_min_reach"], sinfo["kgw_max_reach"]))
              if kgw is not None else "", sinfo["n_f_clipped"]))
        if sinfo["n_matched"] == 0:
            L("WARNING scale file matched no reach of the network: s = f = 1 everywhere")
        if not sinfo["shape_corrected"]:
            L("WARNING scale file has f = 1 on every selected reach: the slow reservoir (k_gw = %.0f d) is inactive and the "
              "correction is purely multiplicative (mean anchored to WaterGAP; dry days and low flows follow the raw member, "
              "peaks scale with s); rank event days with the low-flow floor (scale_rules.percentile_floored) until the fast "
              "fraction is calibrated" % params["k_gw"])
    else:
        scale = frac = None
        sinfo = dict(file="", keys=[], n_file=0, n_matched=0, s_mean_file=None, f_mean_file=None, s_mean_net=1.0,
                     f_mean_net=1.0, n_f_lt1_net=0, n_f_clipped=0, s_mean_sel=1.0, f_mean_sel=1.0, n_f_lt1_sel=0,
                     k_gw=float(params["k_gw"]), n_kgw_reach=0, n_kgw_reach_sel=0, kgw_per_reach=False, shape_corrected=False)
    k_gw_prov = kgw_provenance(params, scale_file, sinfo, kgw_reach, kgw, frac, sel)     # recorded in params_json
    L("k_gw provenance: " + k_gw_prov["note"])
    store = sel & (net.upland >= params["store_min_upland"])
    if store_ids is not None and len(store_ids):
        rows = net.pos(store_ids); store[rows[rows >= 0]] = True
    qloc = lambda i: local_inflow(net, mem, i, params, scale=scale, cells=cells, frac=frac, kgw=kgw)
    name = "Q_%s_%s" % (member, tag)
    out_dir = str(out_dir).replace("\\", "/").rstrip("/")
    out_path = out_dir + "/" + name + ".npy"
    res = route(net, qloc, mem.n_days, params, sel=sel, store=store, out_path=out_path, verbose=True)
    Q = res["Q"]; rows = res["rows"]; vi = res["v_info"]
    if vi["warning"]:
        L("WARNING " + vi["warning"])
    L("velocity: mode %s (requested %s), slope_ref %s, realised v min/median/max %.3f/%.3f/%.3f m/s, clipped at v_min %.1f %%, at v_max %.1f %%" % (
        vi["v_mode"], vi["v_mode_requested"], vi["slope_ref"], vi["v_min_realised"], vi["v_median_realised"],
        vi["v_max_realised"], 100 * vi["frac_at_v_min"], 100 * vi["frac_at_v_max"]))
    spin = np.zeros(mem.n_days, dtype=bool); spin[:min(params["spinup_days"], mem.n_days)] = True
    idx_path = out_dir + "/" + name + "_index.npz"
    p_json = json.dumps(dict(params, v_mode=vi["v_mode"], v_mode_requested=vi["v_mode_requested"], slope_ref=vi["slope_ref"],
                             v_realised=dict(min=vi["v_min_realised"], median=vi["v_median_realised"], max=vi["v_max_realised"],
                                             frac_at_v_min=vi["frac_at_v_min"], frac_at_v_max=vi["frac_at_v_max"]),
                             v_warning=vi["warning"], scheme=SCHEME, member=member, basins=str(basins), tag=tag,
                             scale_file=scale_file or "", scale_info=sinfo, k_gw_provenance=k_gw_prov, bias_correction=(
                                 ("s [f R_fast(q, k_loc) + (1 - f) R_slow(q, k_gw)]" + (
                                     "" if sinfo["shape_corrected"] else
                                     " with f = 1 on every selected reach: multiplicative only, slow reservoir inactive"))
                                 if scale_file else "none (s = f = 1)"),
                             units=mem.units_note, created=time.strftime("%Y-%m-%d %H:%M:%S")))
    s_rows = scale[rows] if scale is not None else np.ones(len(rows))
    f_rows = frac[rows] if frac is not None else np.ones(len(rows))
    k_rows = kgw[rows] if kgw is not None else np.full(len(rows), float(params["k_gw"]))   # effective slow residence time per stored reach
    kf_rows = np.isfinite(kgw_reach)[rows] if kgw is not None else np.zeros(len(rows), dtype=bool)   # True = value from the scale file
    np.savez(idx_path, hyriv=net.hyriv[rows], row=rows, upland=net.upland[rows], catch=net.catch[rows],
             main_riv=net.main_riv[rows], dis=(net.dis[rows] if net.dis is not None else np.full(len(rows), np.nan)),
             cacc=res["cacc"][rows], complete=res["cacc"][rows] >= 0.97 * net.upland[rows],
             cell=cells[rows], tau=res["tau"][rows], a=res["a"][rows], b0=res["b0"][rows], b1=res["b1"][rows],
             s=s_rows, f=f_rows, k_gw=float(params["k_gw"]), kgw=k_rows, kgw_from_file=kf_rows,
             dates=mem.dates.astype(str), spinup=spin, spinup_days=params["spinup_days"],
             params_json=p_json, scheme=SCHEME, member=member, tag=tag, n_routed=res["n_routed"],
             roots=net.hyriv[net.roots(sel)], max_frontier=res["max_frontier"], max_depth=int(res["depth"].max()))
    del Q
    res.pop("Q")
    res.update(out_path=out_path, index_path=idx_path, seconds_total=time.time() - t0, peak_rss_mb=peak_rss_mb(),
               n_days=mem.n_days, scale_info=sinfo, k_gw_provenance=k_gw_prov)
    L("routed %d reaches, stored %d, frontier max %d (depth %d), routing %.1f s, total %.1f s, peak RSS %s MB" % (
        res["n_routed"], res["n_store"], res["max_frontier"], int(res["depth"].max()), res["seconds"],
        res["seconds_total"], "%.0f" % res["peak_rss_mb"] if res["peak_rss_mb"] else "n/a"))
    L("wrote %s and %s" % (out_path, idx_path))
    if fh is not None:
        fh.close()
    return res


def load_routed(member, tag, out_dir=OUT_DIR):
    """(Q memmap read-only, index dict) of a finished run."""
    name = "Q_%s_%s" % (member, tag)
    Q = np.load(os.path.join(out_dir, name + ".npy"), mmap_mode="r")
    z = np.load(os.path.join(out_dir, name + "_index.npz"))
    idx = {k: z[k] for k in z.files}
    idx["dates"] = idx["dates"].astype("datetime64[D]")
    return Q, idx
