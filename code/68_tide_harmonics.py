"""68_tide_harmonics.py  Daily maximum astronomical tide for every UTC day of 1980 to 2024 at the GTSM river-mouth stations, from a
harmonic analysis of the 2014 GTSM 10-minute tides (this study input; 10 Sep 2026, review revision r2 of the same day).

Purpose
  this study (compound flooding at Turkish river mouths) needs the daily maximum astronomical tide on every day of 1980 to 2024 at the stations
  that carry the v3 reanalysis surge and total water level (script 67). The CDS offers 10-minute tides only as model years (script 66 fetched
  2014), so the tide is fitted per station with UTide on 2014 and predicted for 1980 to 2024.

Inputs
  data/gtsm/tide_10min/tide_10min_2014_MM.zip (MM 01 to 12), one member historical_tide_2014_MM_v1.nc each: variable tide (int16, scale 0.001 m,
    _FillValue -999), dims (time, stations = 43,119), time in seconds since 1900-01-01 (UTC), 10-minute steps.
  data/gtsm/twl_dmax_1980.zip (first member, station coordinates only, to confirm that tide v1 and v3 stations coincide).
  cache/outlets_daily_merra2_v1d3.npz (x_dn, y_dn, endorheic, in_tr) for the station rule.
  cache/gtsm_mouth_stations_daily_1980_2024.npz from script 67 (path taken from the last "=== done" line of its log): station_index check and
    the v3 consistency diagnostics (surge_dmax, twl_dmax).
  cache/gtsm_tide_dmax_1980_2024.npz (reviewed run of this script, UTide-only prediction): read only, for the reproduction check.

Method
  Stations: the script 67 rule recomputed here: GTSM stations within --radius-km (25 km) of any sea-like outlet, a sea-like outlet being
    non-endorheic with its nearest GTSM station within 50 km (haversine, Earth diameter 12,742 km); asserted equal to the script 67 cache.
  Reading: each monthly member is extracted to a temporary file in the scratch folder and read with netCDF4 only at the selected stations.
    Checks: 52,560 steps from 2014-01-01T00:00 to 2014-12-31T23:50, every step 600 s, no duplicates, no fill values; time decoding compared
    with xarray for January. The 2014 series at the stations is kept in cache/gtsm_tide_10min_2014_mouth_stations.npz (int16 mm) and reused
    when its stations and checks agree (that file was written by the trial run started 20:20:17, which read all 379 stations).
  Fit: utide.solve per station with the station latitude, nodal=True, trend=False, method ols, phase Greenwich, conf_int none (every fitted
    constituent enters the reconstruction), constit 'auto' with the Rayleigh criterion (--rayleigh, default 1): 59 constituents for the full
    year (full list in meta). Sensitivity to Rayleigh 0.99 is logged at the largest-tide station of each sea.
  Time base: np.datetime64 (UTC) passed to UTide. Tests: ordinal of 2014-01-01; UTide mean longitudes at J2000.0; datetime64 against numeric
    days with an epoch; reproduction of the 2014 input with a 1-hour shifted reconstruction as negative control.
  Nodal factors: UTide 0.4.0 has no satellites for the long-period constituents SSA MSM MM MSF MF, so it applies F = 1 and U = 0 to them in
    the fit and in reconstruct (tested here, together with UTide O1 K1 M2 K2 against the standard formulas, which fixes the sign convention).
    The 2014 fit therefore absorbs the mean 2014 factor of MF and MM. The prediction multiplies these two terms by
    f(t) exp(i u(t)) / <f exp(i u)>_2014, where <.>_2014 is the mean over the fit samples and N is the longitude of the lunar ascending node:
    MF f = 1.0429 + 0.4135 cos N - 0.004 cos 2N, u = -23.74 sin N + 2.68 sin 2N - 0.38 sin 3N (deg); MM f = 1 - 0.130 cos N, u = 0.
    SSA (solar, f = 1), MSF and MSM stay uncorrected; a bound on their effect is logged. A synthetic test (M2 O1 K1 plus nodally modulated MF
    and MM, fitted on 2014) checks the correction in 1987, 1996, 2006 and 2014.
  Sampling: a timing test in a worker process (fit, half-year fits, 2014 reconstructions and the UTide check year, per station). Rule for
    --sampling auto: fit on 10-minute samples unless the hourly fit is equivalent (RMSE within 0.5 mm, M2 S2 N2 K1 O1 amplitudes within 0.5 mm,
    phases within 1 degree where A >= 5 mm) and the projected 10-minute wall clock is more than 25% longer. --sampling 10min or hourly forces it.
  Prediction: 10-minute steps from 1980-01-01T00:00 to 2024-12-31T23:50 with a vectorized form of utide.reconstruct: h = mean +
    Re sum_k A_k F_k exp(i (2 pi (U_k + V_k) - g_k)), with V from UTide FUV at the exact 10-minute times (shared by all stations) and F, U from
    UTide FUV at the 00:00 UTC day nodes, linearly interpolated in time (F and U depend only on the slow arguments p, N and p'). Daily maximum
    over the 144 values of each UTC day. Two series: UTide-only (plain, a check) and MF/MM nodally corrected (primary tide_dmax). Checks per
    station: plain against utide.reconstruct in 2014 (in-sample) and in CHECK_YEAR 1987 (monthly utide.reconstruct), and against the reviewed
    file cache/gtsm_tide_dmax_1980_2024.npz when its stations and dates agree.
  Skill (one row per station):
    a. in-sample 2014: RMSE and explained variance of the 10-minute reconstruction; RMSE and bias of the daily maximum (also for the corrected
       series);
    b. out-of-sample: January to June 2014 fitted to predict July to December, and the reverse, each half with 'auto' and the same Rayleigh
       criterion on its own length (35 and 50 constituents); daily-maximum RMSE per direction and pooled; a variant infers P1 = 0.331 K1 and
       K2 = 0.272 S2 (phase offsets 0) in both halves (oos_infer_*), which is the better guide to extrapolation error;
    c. consistency with the v3 reanalysis (resid = twl_dmax - surge_dmax), computed on the corrected tide:
       correlation over 1980 to 2024, over 2014, with the raw 2014 tide, with annual means removed from both series, and by year;
       share of days with twl_dmax <= tide_dmax + surge_dmax + 0.02 m (bound) over 1980 to 2024 and 2014, with controls for 2014: mean level
       only (tide replaced by coef_mean), tide shifted by 7 days (larger share of the two directions), zero-mean tide (tide - coef_mean); the
       bound counts as informative at a station only when both the mean-level-only share and the shifted share are <= 0.95;
       lag test: cross-correlation corr(tide[t], resid[t + L]) for L = -3 to +3 days (positive L: v3 later), peak lag for the raw,
       annual-means-removed and first-difference series, and for 2014 with the raw v1 tide and with the prediction (control);
       level: offset = resid - tide, annual median per station, linear trend; level-adjusted bound using the station's own annual offsets
       (conditional on the v3 annual level, so partly circular) and a non-circular version using the linear trend of an independent
       mean-level proxy (annual mean of twl_dmax on the days with surge_dmax at or below the within-year 25th percentile, no tide involved);
       disagreement columns: tide-to-surge ratio (2014 10-minute tide std / std of the day-to-day change of surge_dmax), correlation on calm
       days (day-to-day surge change to both neighbours at or below the station median) and on low-surge days (annual-anomaly surge at or
       below its 33rd percentile), surge-on-tide regression slope (annual anomalies), MSf amplitude ratios of surge and resid to tide and the
       MSf lag of resid (days); flag where the annual-anomaly correlation is below 0.5, with reason 'tidal residual in v3 surge' (slope >= 0.2),
       else 'daily-max definition, low tide-to-surge ratio' (ratio < 1), else 'unexplained';
       long-period modulation of the daily maximum: least-squares amplitudes at MSf 14.7653 d, Mf 13.6608 d and Mm 27.5546 d (annual means
       removed), dominant one, periodogram peak between 10 and 35 days, the same dominance for resid, and the form factor (K1+O1)/(M2+S2);
       node-cycle test: Mf-band amplitude of the annual-anomaly daily maximum in high-node years (annual mean cos N >= 0.5) over low-node
       years (<= -0.5) for the corrected tide, the plain tide and resid, and which tide ratio v3 is closer to.
  Seas (coordinate rule, degrees): Black Sea if lat >= 41.12, or lat >= 40.85 and lon >= 30.0; else Marmara if 40.0 <= lat < 41.12,
    26.3 <= lon < 30.0 and lat < 40.04 + 0.81 (lon - 26.18); else Aegean if lon < 28.3; else Mediterranean.

Outputs (never overwritten; a fresh _rN name is used when a file exists; trial runs with --limit or --stations write everything to the scratch folder)
  cache/gtsm_tide_dmax_1980_2024_rN.npz: station_index, lon, lat, sea, dates (datetime64[D], 16,437), tide_dmax (days x stations, float32, m,
    MF/MM nodally corrected), tide_dmax_utide_plain (UTide factors only, equal to the reviewed file), harm_names, harm_amp, harm_phase, coef_names, coef_amp, coef_phase, coef_mean, lp_corr_names, lp_eff_2014
    (complex factor absorbed by the fit), level_years and v3_level_offset_annual_m (years x stations: annual median of twl_dmax - surge_dmax -
    (tide_dmax - coef_mean), the explicit mean-level term for compound water levels), meta (JSON).
  cache/gtsm_tide_dmax_1980_2024_rN_meta.json: the same meta as a readable file (method, tests, notes, summaries, by year, sources).
  tables/tide_harmonics_skill_2014_rN.csv: one row per station.
  logs/68_tide_harmonics.log: timestamped log with tests, decisions, summaries and, on failure, the traceback.

Usage
  python code/68_tide_harmonics.py [--radius-km 25] [--rayleigh 1.0] [--sampling auto|10min|hourly] [--workers 0] [--max-workers 16]
                                   [--test-only] [--limit K] [--wait-cache-min 60] [--prev-npz PATH] [--stations ID,ID]
  --workers 0 chooses the count from CPUs and free memory; --test-only stops after reading and the tests; --limit K is a trial run on the K
  largest-tide stations and --stations ID,ID,... a trial run on the listed station indices, both with all outputs in the scratch folder.
Moved to Paper2_RiverMouths on 11 Sep 2026; paths updated (backup in code/_prev).
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import sys, re, csv, json, time, glob, shutil, ctypes, zipfile, argparse, tempfile, traceback, warnings, datetime as dt
import multiprocessing as mp
import numpy as np
import utide
from utide.utilities import Bunch
from utide.harmonics import FUV
from utide.astronomy import ut_astron
from utide._time_conversion import _normalize_time
from utide._ut_constants import ut_constants

warnings.filterwarnings("ignore", category=RuntimeWarning)
ROOT = _P1; P2 = _P2
SCRATCH = __import__("tempfile").gettempdir() + "/p2_scratch"
LOG = P2 + "/logs/68_tide_harmonics.log"
TIDE_ZIP = P2 + "/data/gtsm/tide_10min/tide_10min_2014_%02d.zip"
TWL_ZIP_1980 = P2 + "/data/gtsm/twl_dmax_1980.zip"
OUTLETS = ROOT + "/cache/outlets_daily_merra2_v1d3.npz"
LOG67 = P2 + "/logs/67_cache_gtsm_mouth_stations.log"
CACHE67 = P2 + "/cache/gtsm_mouth_stations_daily_1980_2024.npz"
EXTRACT = P2 + "/cache/gtsm_tide_10min_2014_mouth_stations.npz"
PREV_NPZ = P2 + "/cache/gtsm_tide_dmax_1980_2024.npz"
HARM = ["M2", "S2", "N2", "K1", "O1"]
T0_2014, T1_2014, MID_2014 = np.datetime64("2014-01-01T00:00", "m"), np.datetime64("2015-01-01T00:00", "m"), np.datetime64("2014-07-01T00:00", "m")
STEP = np.timedelta64(10, "m")
D0, D1 = np.datetime64("1980-01-01", "D"), np.datetime64("2025-01-01", "D")
NSTEP_DAY = 144
MARGIN = 0.02
INFER = dict(inferred_names=["P1", "K2"], reference_names=["K1", "S2"], amp_ratios=[0.331, 0.272], phase_offsets=[0.0, 0.0], approximate=False)
CHECK_YEAR = 1987
LP_CORR = ["MF", "MM"]
LP_UNCORR = ["SSA", "MSM", "MSF"]
MOD_PERIODS = {"MSf": 14.765294, "Mf": 13.660791, "Mm": 27.554550}
LAGS = np.arange(-3, 4)
CORR_FLAG, SLOPE_TIDAL, RATIO_LOW, BOUND_INFORMATIVE, HIGH_NODE_COSN = 0.5, 0.2, 1.0, 0.95, 0.5
CHUNK = 24
UT_NAMES = [str(n).strip() for n in ut_constants.const.name]
_T = None
_OPTS = None


# ---------------------------------------------------------------- helpers
def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg); print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f: f.write(line + "\n")


def hav(lon1, lat1, lon2, lat2):
    p = np.pi / 180; a = np.sin((lat2 - lat1) * p / 2) ** 2 + np.cos(lat1 * p) * np.cos(lat2 * p) * np.sin((lon2 - lon1) * p / 2) ** 2
    return 12742.0 * np.arcsin(np.sqrt(a))


def fresh(path):
    stem, ext = os.path.splitext(path); k = 2
    while os.path.exists(path): path = "%s_r%d%s" % (stem, k, ext); k += 1
    return path


def rms(x): return float(np.sqrt(np.mean(np.square(x))))


def dmax(h):
    assert h.size % NSTEP_DAY == 0, h.size
    return h.reshape(-1, NSTEP_DAY).max(axis=1)


def sea_of(lon, lat):
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    out = np.full(lon.shape, "Mediterranean", dtype=object)
    black = (lat >= 41.12) | ((lat >= 40.85) & (lon >= 30.0))
    marm = ~black & (lat >= 40.0) & (lat < 41.12) & (lon >= 26.3) & (lon < 30.0) & (lat < 40.04 + 0.81 * (lon - 26.18))
    aeg = ~black & ~marm & (lon < 28.3)
    out[aeg] = "Aegean"; out[marm] = "Marmara"; out[black] = "Black Sea"
    return out.astype(str)


class _MemStatus(ctypes.Structure):
    _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong), ("ullTotalVirtual", ctypes.c_ulonglong),
                ("ullAvailVirtual", ctypes.c_ulonglong), ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]


class _ProcMem(ctypes.Structure):
    _fields_ = [("cb", ctypes.c_ulong), ("PageFaultCount", ctypes.c_ulong), ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t), ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]


def mem_avail_mb():
    """(available physical MB, available commit MB) of the machine, NaN if the Windows call fails."""
    try:
        m = _MemStatus(); m.dwLength = ctypes.sizeof(_MemStatus); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullAvailPhys / 2 ** 20, m.ullAvailPageFile / 2 ** 20
    except Exception:
        return float("nan"), float("nan")


def proc_peak_mb():
    """Peak working set and peak private commit (MB) of this process, NaN if the Windows call fails."""
    try:
        k = ctypes.windll.kernel32; k.GetCurrentProcess.restype = ctypes.c_void_p
        k.K32GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(_ProcMem), ctypes.c_ulong]
        c = _ProcMem(); c.cb = ctypes.sizeof(_ProcMem)
        if not k.K32GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(c), c.cb): return float("nan")
        return max(c.PeakWorkingSetSize, c.PeakPagefileUsage) / 2 ** 20
    except Exception:
        return float("nan")


# ---------------------------------------------------------------- nodal factors of the long-period constituents
def node_longitude(tn):
    """Longitude N (radians, 0 to 2 pi) of the Moon's ascending node at UTide times tn (days since 0000-12-31); UTide's 5th argument is -N."""
    astro, _ = ut_astron(np.atleast_1d(np.asarray(tn, dtype=np.float64)))
    return np.deg2rad((-astro[4] * 360.0) % 360.0)


def lp_nodal_phi(N):
    """Standard nodal factors f exp(i u) of MF and MM (complex arrays like N)."""
    fMF = 1.0429 + 0.4135 * np.cos(N) - 0.004 * np.cos(2 * N)
    uMF = np.deg2rad(-23.74 * np.sin(N) + 2.68 * np.sin(2 * N) - 0.38 * np.sin(3 * N))
    return {"MF": fMF * np.exp(1j * uMF), "MM": (1.0 - 0.130 * np.cos(N)) + 0j}


def lp_ratio_nodes(d0, d1, eff):
    """Nodal ratio f exp(i u) / eff for LP_CORR at the 00:00 day nodes d0 to d1 (inclusive), shape (days + 1, len(LP_CORR))."""
    nodes = _normalize_time(np.arange(d0, d1 + np.timedelta64(1, "D"), dtype="datetime64[D]").astype("datetime64[m]"))
    ph = lp_nodal_phi(node_longitude(nodes))
    return np.stack([ph[n] / eff[n] for n in LP_CORR], axis=1)


def nodal_convention_test():
    """UTide F, U of O1 K1 M2 K2 against the standard formulas (sign convention of u and definition of N), UTide F, U of the long-period
    constituents (expected 1 and 0), and the MF table against its main nodal satellite (Doodson 0 2 0 0 1 0, ratio 0.4143)."""
    tn = _normalize_time(np.arange(D0, D1, np.timedelta64(7, "D")).astype("datetime64[m]")); N = node_longitude(tn)
    std = {"O1": (1.009 + 0.187 * np.cos(N) - 0.015 * np.cos(2 * N), 10.8 * np.sin(N) - 1.3 * np.sin(2 * N) + 0.2 * np.sin(3 * N)),
           "K1": (1.006 + 0.115 * np.cos(N) - 0.009 * np.cos(2 * N), -8.9 * np.sin(N) + 0.7 * np.sin(2 * N)),
           "M2": (1.000 - 0.037 * np.cos(N), -2.1 * np.sin(N)),
           "K2": (1.024 + 0.286 * np.cos(N) + 0.008 * np.cos(2 * N), -17.7 * np.sin(N) + 0.7 * np.sin(2 * N))}
    names = list(std) + LP_CORR + LP_UNCORR
    F, U, _ = FUV(tn, tn[0], [UT_NAMES.index(n) for n in names], 40.0, [0, 0, 0, 1])
    out = {"period": "1980 to 2024, weekly, lat 40", "standard_factors": {}, "utide_long_period": {}}
    for i, n in enumerate(names):
        if n in std:
            out["standard_factors"][n] = {"max_abs_dF": round(float(np.abs(F[:, i] - std[n][0]).max()), 4),
                                          "max_abs_dU_deg": round(float(np.abs((U[:, i] * 360 - std[n][1] + 180) % 360 - 180).max()), 3)}
        else:
            out["utide_long_period"][n] = {"F_min": float(F[:, i].min()), "F_max": float(F[:, i].max()), "U_absmax_deg": float(np.abs(U[:, i]).max() * 360)}
    astro, _ = ut_astron(tn); sat = 1 + 0.4143 * np.exp(2j * np.pi * astro[4]); lp = lp_nodal_phi(N)
    out["mf_table_vs_main_satellite"] = {"max_abs_df": round(float(np.abs(np.abs(sat) - np.abs(lp["MF"])).max()), 4),
                                         "max_abs_du_deg": round(float(np.abs(np.rad2deg(np.angle(sat / lp["MF"]))).max()), 3)}
    out["mf_f_range"] = [round(float(np.abs(lp["MF"]).min()), 4), round(float(np.abs(lp["MF"]).max()), 4)]
    out["mm_f_range"] = [round(float(lp["MM"].real.min()), 4), round(float(lp["MM"].real.max()), 4)]
    out["ok"] = bool(all(v["max_abs_dF"] < 0.02 and v["max_abs_dU_deg"] < 1.0 for v in out["standard_factors"].values())
                     and all(v["F_min"] == 1.0 and v["F_max"] == 1.0 and v["U_absmax_deg"] == 0.0 for v in out["utide_long_period"].values())
                     and out["mf_table_vs_main_satellite"]["max_abs_du_deg"] < 5.0)
    return out


# ---------------------------------------------------------------- vectorized reconstruction
def coef_order(coef, names):
    """UTide constituent indices and complex coefficients A exp(-i g) of coef in the order of names."""
    nm = [str(n) for n in coef.name]; ix = [nm.index(n) for n in names]
    return np.asarray(coef["aux"]["lind"])[ix].astype(int), np.asarray(coef.A)[ix] * np.exp(-1j * np.deg2rad(np.asarray(coef.g)[ix]))


def engine_dmax(lind, lat, mean, c, d0, d1, lp_cols=None, lp_ratio=None, keep_month=None):
    """Daily maxima of the 10-minute reconstruction for UTC days d0 (incl.) to d1 (excl.), both month starts, for S stations sharing one
    constituent list: h = mean + Re sum_k c_k F_k exp(2 pi i (U_k + V_k)), c = A exp(-i g). V from UTide FUV at the exact 10-minute times;
    F, U from UTide FUV at the 00:00 day nodes (station latitude), linear in time between nodes. lp_ratio (days + 1, len(lp_cols)) multiplies
    the terms in lp_cols (UTide F = 1, U = 0 there) for the corrected series. Returns (plain (days, S), corrected (days, S) or None,
    (plain 10-minute, corrected 10-minute) of keep_month or None)."""
    lind = np.asarray(lind, dtype=int); lat = np.atleast_1d(np.asarray(lat, dtype=float)); mean = np.atleast_1d(np.asarray(mean, dtype=float))
    c = np.atleast_2d(c); S, nc = c.shape; nd = int((d1 - d0).astype(int))
    assert d0 == d0.astype("datetime64[M]").astype("datetime64[D]") and d1 == d1.astype("datetime64[M]").astype("datetime64[D]"), (d0, d1)
    nodes = _normalize_time(np.arange(d0, d1 + np.timedelta64(1, "D"), dtype="datetime64[D]").astype("datetime64[m]"))
    Mc = np.empty((nd + 1, nc, S), dtype=complex)
    for s in range(S):
        F, U, _ = FUV(nodes, nodes[0], lind, lat[s], [0, 0, 0, 1])
        Mc[:, :, s] = F * np.exp(2j * np.pi * U) * c[s][None, :]
    if lp_ratio is not None:
        R1 = np.asarray(lp_ratio) - 1.0; cl = c[:, lp_cols]
    w = (np.arange(NSTEP_DAY) / NSTEP_DAY)[None, :, None]
    plain = np.empty((nd, S)); corr = np.empty((nd, S)) if lp_ratio is not None else None; kept = None; k = 0
    for m in np.arange(d0.astype("datetime64[M]"), d1.astype("datetime64[M]"), dtype="datetime64[M]"):
        t = np.arange(m.astype("datetime64[m]"), (m + np.timedelta64(1, "M")).astype("datetime64[m]"), STEP); tn = _normalize_time(t)
        _, _, V = FUV(tn, tn[0], lind, lat[0], [0, 1, 0, 0])
        ndm = t.size // NSTEP_DAY; G = np.exp(2j * np.pi * V).reshape(ndm, NSTEP_DAY, nc)
        h = mean[None, None, :] + (1 - w) * np.matmul(G, Mc[k:k + ndm]).real + w * np.matmul(G, Mc[k + 1:k + ndm + 1]).real
        plain[k:k + ndm] = h.max(axis=1); hc = None
        if lp_ratio is not None:
            GL = G[:, :, lp_cols]
            z0 = np.einsum("dtk,dk,sk->dts", GL, R1[k:k + ndm], cl).real; z1 = np.einsum("dtk,dk,sk->dts", GL, R1[k + 1:k + ndm + 1], cl).real
            hc = h + (1 - w) * z0 + w * z1; corr[k:k + ndm] = hc.max(axis=1)
        if keep_month is not None and m == keep_month:
            kept = (h.reshape(-1, S), None if hc is None else hc.reshape(-1, S))
        k += ndm
    assert k == nd
    return plain, corr, kept


def lp_synthetic_test(opts, step):
    """Synthetic 2014 record (M2 O1 K1 with UTide nodal factors, MF and MM with the standard factors) fitted like the stations; daily-maximum
    RMSE of the plain and the corrected prediction against the synthetic truth in 1987, 1996, 2006 and 2014."""
    T = np.arange(T0_2014, T1_2014, STEP); lat0 = 38.0
    parts = {"M2": (0.10, 120.0), "O1": (0.02, 300.0), "K1": (0.025, 310.0), "MF": (0.02, 40.0), "MM": (0.01, 200.0)}
    lind = [UT_NAMES.index(n) for n in parts]

    def truth(t):
        tn = _normalize_time(t); F, U, V = FUV(tn, tn[0], lind, lat0, [0, 0, 0, 0]); lp = lp_nodal_phi(node_longitude(tn)); h = np.zeros(t.size)
        for i, (n, (a, g)) in enumerate(parts.items()):
            ph = lp[n] if n in lp else F[:, i] * np.exp(2j * np.pi * U[:, i])
            h += np.real(a * ph * np.exp(1j * (2 * np.pi * V[:, i] - np.deg2rad(g))))
        return h

    coef = utide.solve(T[::step], truth(T)[::step], lat=lat0, **opts)
    names = [str(n) for n in coef.name]; li, cc = coef_order(coef, names); cols = [names.index(n) for n in LP_CORR]
    phf = lp_nodal_phi(node_longitude(_normalize_time(T[::step]))); eff = {n: complex(phf[n].mean()) for n in LP_CORR}
    res = {}
    for yr in (1987, 1996, 2006, 2014):
        d0, d1 = np.datetime64("%d-01-01" % yr, "D"), np.datetime64("%d-01-01" % (yr + 1), "D")
        dtrue = dmax(truth(np.arange(d0.astype("datetime64[m]"), d1.astype("datetime64[m]"), STEP)))
        p, q, _ = engine_dmax(li, [lat0], [coef.mean], cc[None, :], d0, d1, cols, lp_ratio_nodes(d0, d1, eff))
        res[str(yr)] = {"dmax_rmse_plain_m": round(rms(p[:, 0] - dtrue), 6), "dmax_rmse_corrected_m": round(rms(q[:, 0] - dtrue), 6)}
    return {"constituents_amp_m_phase_deg": parts, "lat": lat0, "eff_2014": {n: [round(abs(v), 4), round(float(np.rad2deg(np.angle(v))), 2)] for n, v in eff.items()},
            "years": res, "ok": bool(all(res[y]["dmax_rmse_corrected_m"] < 0.05 * res[y]["dmax_rmse_plain_m"] for y in ("1987", "2006")))}


# ---------------------------------------------------------------- UTide wrappers (used by the main process and the workers)
def fit(t, u, lat, opts, **extra):
    o = dict(opts); o.update(extra)
    return utide.solve(t, u, lat=lat, **o)


def recon(t, coef, n=31 * NSTEP_DAY):
    """utide.reconstruct in blocks of at most 31 days (bounded memory)."""
    return np.concatenate([utide.reconstruct(t[i:i + n], coef, verbose=False).h for i in range(0, t.size, n)])


def predict_dmax(coef, d0=D0, d1=D1):
    """Daily maximum of the 10-minute utide.reconstruct prediction for UTC days d0 (incl.) to d1 (excl.), one call per calendar month."""
    out = np.empty(int((d1 - d0).astype(int)), dtype=np.float64); k = 0
    for m in np.arange(d0.astype("datetime64[M]"), d1.astype("datetime64[M]"), dtype="datetime64[M]"):
        t = np.arange(m.astype("datetime64[m]"), (m + np.timedelta64(1, "M")).astype("datetime64[m]"), STEP)
        d = dmax(utide.reconstruct(t, coef, verbose=False).h); out[k:k + d.size] = d; k += d.size
    assert k == out.size
    return out


def amp_phase(coef, names):
    nm = list(coef.name); A = np.full(len(names), np.nan); g = np.full(len(names), np.nan)
    for i, n in enumerate(names):
        if n in nm: A[i] = coef.A[nm.index(n)]; g[i] = coef.g[nm.index(n)]
    return A, g


def _init_worker(t2014, opts):
    global _T, _OPTS
    warnings.filterwarnings("ignore")
    _T, _OPTS = t2014, opts


def timing_probe(task):
    """Sampling test in a fresh worker: fit, half-year fit, 2014 reconstruction and check-year times, skill and peak memory, hourly and 10-minute."""
    lat, raw = task; T = _T; u = raw.astype(np.float64) * 1e-3; h1 = T < MID_2014
    out = {"peak_start_mb": proc_peak_mb()}
    for label, step in (("hourly", 6), ("10min", 1)):
        t0 = time.perf_counter(); c = fit(T[::step], u[::step], lat, _OPTS); out[label + "_fit_s"] = time.perf_counter() - t0
        t0 = time.perf_counter(); fit(T[h1][::step], u[h1][::step], lat, _OPTS); fit(T[~h1][::step], u[~h1][::step], lat, _OPTS)
        out[label + "_halffits_s"] = time.perf_counter() - t0
        t0 = time.perf_counter(); rec = recon(T, c); out[label + "_recon2014_s"] = time.perf_counter() - t0
        out[label + "_rmse10_m"] = rms(rec - u); out[label + "_dmax_rmse_m"] = rms(dmax(rec) - dmax(u))
        A, g = amp_phase(c, HARM); out[label + "_A"] = A.tolist(); out[label + "_g"] = g.tolist(); out[label + "_nconst"] = len(c.name)
        if label == "hourly":
            t0 = time.perf_counter(); predict_dmax(c, np.datetime64("%d-01-01" % CHECK_YEAR, "D"), np.datetime64("%d-01-01" % (CHECK_YEAR + 1), "D"))
            out["predict_1yr_s"] = time.perf_counter() - t0
        out[label + "_peak_mb"] = proc_peak_mb()
    return out


def process_station(task):
    """Fit, in-sample and out-of-sample skill, and the UTide check-year daily maximum for one station (the 1980 to 2024 prediction is done
    afterwards by predict_chunk)."""
    j, lat, raw, step = task
    try:
        t_start = time.perf_counter(); T = _T; u = raw.astype(np.float64) * 1e-3; h1 = T < MID_2014; n1 = int(h1.sum()) // NSTEP_DAY
        coef = fit(T[::step], u[::step], lat, _OPTS)
        rec = recon(T, coef); e = rec - u
        dr, dp = dmax(u), dmax(rec)
        c1 = fit(T[h1][::step], u[h1][::step], lat, _OPTS); c2 = fit(T[~h1][::step], u[~h1][::step], lat, _OPTS)
        r12 = recon(T[~h1], c1); r21 = recon(T[h1], c2)
        d12 = dmax(r12) - dr[n1:]; d21 = dmax(r21) - dr[:n1]
        c1i = fit(T[h1][::step], u[h1][::step], lat, _OPTS, infer=Bunch(INFER)); c2i = fit(T[~h1][::step], u[~h1][::step], lat, _OPTS, infer=Bunch(INFER))
        e12 = dmax(recon(T[~h1], c1i)) - dr[n1:]; e21 = dmax(recon(T[h1], c2i)) - dr[:n1]
        chk = predict_dmax(coef, np.datetime64("%d-01-01" % CHECK_YEAR, "D"), np.datetime64("%d-01-01" % (CHECK_YEAR + 1), "D"))
        m = {"tide_std_2014_m": float(u.std()), "tide_range_2014_m": float(u.max() - u.min()), "mean_2014_m": float(coef.mean),
             "n_const": len(coef.name), "insample_rmse_10min_m": rms(e), "insample_expl_var": float(1.0 - e.var() / u.var()),
             "insample_dmax_rmse_m": rms(dp - dr), "insample_dmax_bias_m": float(np.mean(dp - dr)),
             "oos_h1_to_h2_dmax_rmse_m": rms(d12), "oos_h2_to_h1_dmax_rmse_m": rms(d21), "oos_dmax_rmse_m": rms(np.concatenate([d21, d12])),
             "oos_h1_to_h2_rmse_10min_m": rms(r12 - u[~h1]), "oos_h2_to_h1_rmse_10min_m": rms(r21 - u[h1]),
             "n_const_h1": len(c1.name), "n_const_h2": len(c2.name),
             "oos_infer_h1_to_h2_dmax_rmse_m": rms(e12), "oos_infer_h2_to_h1_dmax_rmse_m": rms(e21), "oos_infer_dmax_rmse_m": rms(np.concatenate([e21, e12]))}
        return {"j": j, "raw_dmax": dr, "insample_dmax": dp, "check_dmax": chk, "metrics": m, "names": [str(n) for n in coef.name],
                "A": np.asarray(coef.A, float), "g": np.asarray(coef.g, float), "lind": np.asarray(coef["aux"]["lind"]).astype(int),
                "lat_fit": float(coef["aux"]["lat"]), "mean": float(coef.mean), "names_h1": sorted(str(n) for n in c1.name),
                "names_h2": sorted(str(n) for n in c2.name), "seconds": time.perf_counter() - t_start, "peak_mb": proc_peak_mb()}
    except Exception:
        return {"j": j, "error": traceback.format_exc()}


def predict_chunk(task):
    """1980 to 2024 daily maxima (plain and MF/MM corrected) for a chunk of stations with engine_dmax."""
    try:
        t0 = time.perf_counter()
        plain, corr, _ = engine_dmax(task["lind"], task["lat"], task["mean"], task["c"], D0, D1, task["lp_cols"], task["lp_ratio"])
        return {"cols": task["cols"], "plain": plain, "corr": corr, "seconds": time.perf_counter() - t0, "peak_mb": proc_peak_mb()}
    except Exception:
        return {"cols": task["cols"], "error": traceback.format_exc()}


# ---------------------------------------------------------------- v3 diagnostics helpers (columns are stations)
def corr(a, b):
    a = a - a.mean(0); b = b - b.mean(0); return (a * b).sum(0) / np.sqrt((a * a).sum(0) * (b * b).sum(0))


def corr_masked(x, y, m):
    w = m.astype(float); n = w.sum(0); xa = (x - (x * w).sum(0) / n) * w; ya = (y - (y * w).sum(0) / n) * w
    return (xa * ya).sum(0) / np.sqrt((xa * xa).sum(0) * (ya * ya).sum(0))


def annual_anomaly(x, yrs):
    y = x.copy()
    for yv in np.unique(yrs):
        m = yrs == yv; y[m] -= y[m].mean(0)
    return y


def lag_corr(x, y, lags=LAGS):
    """corr(x[t], y[t + L]) for each lag L (rows) and station (columns); positive L means y later than x."""
    out = []
    for L in lags:
        a, b = (x[:x.shape[0] - L], y[L:]) if L >= 0 else (x[-L:], y[:y.shape[0] + L])
        out.append(corr(a, b))
    return np.array(out)


def harmonic_amps(y, tdays, periods):
    """Joint least-squares amplitude and phase (radians, y = R cos(2 pi t / P - phase)) at the given periods (days); arrays (len(periods), S)."""
    X = [np.ones_like(tdays)]
    for p in periods: X += [np.cos(2 * np.pi * tdays / p), np.sin(2 * np.pi * tdays / p)]
    b = np.linalg.lstsq(np.stack(X, 1), y, rcond=None)[0]
    return np.array([np.hypot(b[1 + 2 * i], b[2 + 2 * i]) for i in range(len(periods))]), np.array([np.arctan2(b[2 + 2 * i], b[1 + 2 * i]) for i in range(len(periods))])


def peak_period(x, lo=10.0, hi=35.0, pad=4):
    """Period (days) of the periodogram maximum between lo and hi days (daily series, zero padding factor pad), per station."""
    n = x.shape[0] * pad; fr = np.fft.rfftfreq(n, 1.0); band = (fr >= 1.0 / hi) & (fr <= 1.0 / lo)
    P = np.abs(np.fft.rfft(x - x.mean(0), n=n, axis=0)[band]) ** 2
    return 1.0 / fr[band][np.argmax(P, axis=0)]


# ---------------------------------------------------------------- reading
def extract_member(zpath, tmpdir, fname):
    with zipfile.ZipFile(zpath) as z:
        names = sorted(n for n in z.namelist() if n.endswith(".nc"))
        p = os.path.join(tmpdir, fname)
        with z.open(names[0]) as src, open(p, "wb") as dst: shutil.copyfileobj(src, dst, 1 << 24)
    return p, names


def read_month(month, sel, tmpdir):
    import netCDF4
    p, names = extract_member(TIDE_ZIP % month, tmpdir, "tide_month.nc")
    assert names == ["historical_tide_2014_%02d_v1.nc" % month], names
    with netCDF4.Dataset(p) as nc:
        tv = nc["time"]; assert tv.units == "seconds since 1900-01-01" and tv.calendar == "proleptic_gregorian", (tv.units, tv.calendar)
        secs = np.asarray(tv[:], dtype=np.float64)
        assert np.all(np.isfinite(secs)) and np.all(secs % 60 == 0), "time not on whole minutes"
        t = (np.datetime64("1900-01-01T00:00:00", "s") + secs.astype(np.int64).astype("timedelta64[s]")).astype("datetime64[m]")
        v = nc["tide"]; v.set_auto_maskandscale(False)
        fill = int(v.getncattr("_FillValue")); scale = float(v.getncattr("scale_factor")); offs = float(getattr(v, "add_offset", 0.0))
        assert v.dimensions == ("time", "stations") and v.dtype == np.int16 and scale == 0.001 and offs == 0.0, (v.dimensions, v.dtype, scale, offs)
        ch = v.chunking(); ch = v.shape[1] if ch == "contiguous" else int(ch[1])
        raw = np.empty((v.shape[0], sel.size), dtype=np.int16); grp = sel // ch
        for g in np.unique(grp):
            m = grp == g; lo, hi = int(sel[m].min()), int(sel[m].max()) + 1
            blk = np.asarray(v[:, lo:hi]); raw[:, m] = blk[:, sel[m] - lo]; del blk
    os.remove(p)
    return t, raw, int((raw == fill).sum()), fill


def time_checks(T, raw, fill=-999):
    expect = np.arange(T0_2014, T1_2014, STEP)
    c = {"steps": int(T.size), "steps_expected": int(expect.size), "axis_equals_expected": bool(T.size == expect.size and np.array_equal(T, expect)),
         "unique_steps": int(np.unique(T).size), "step_seconds": sorted(set(np.diff(T).astype("timedelta64[s]").astype(np.int64).tolist())),
         "first": str(T[0]), "last": str(T[-1]), "fill_values": int((raw == fill).sum()),
         "range_m": [float(raw.min()) * 1e-3, float(raw.max()) * 1e-3]}
    c["ok"] = bool(c["axis_equals_expected"] and c["unique_steps"] == expect.size and c["step_seconds"] == [600] and c["fill_values"] == 0)
    return c


def find_cache67():
    path = None
    if os.path.exists(LOG67):
        with open(LOG67, encoding="utf-8") as f:
            for line in f:
                mm = re.search(r"=== done: (.+?\.npz) \(", line)
                if mm: path = mm.group(1)
    if path and not os.path.exists(path) and os.path.basename(path) == os.path.basename(CACHE67) and os.path.exists(CACHE67): path = CACHE67  # log 67 line written before the move to Paper2_RiverMouths
    return path if path and os.path.exists(path) else None


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius-km", type=float, default=25.0); ap.add_argument("--rayleigh", type=float, default=1.0)
    ap.add_argument("--sampling", default="auto", choices=["auto", "10min", "hourly"]); ap.add_argument("--workers", type=int, default=0)
    ap.add_argument("--max-workers", type=int, default=16); ap.add_argument("--test-only", action="store_true")
    ap.add_argument("--limit", type=int, default=0); ap.add_argument("--wait-cache-min", type=float, default=60.0)
    ap.add_argument("--prev-npz", default=PREV_NPZ)
    ap.add_argument("--stations", default="", help="comma-separated station indices for a trial run (outputs in the scratch folder)")
    A = ap.parse_args()
    t_run = time.time(); trial = A.limit > 0 or bool(A.stations.strip())
    out_cache, out_tables = (P2 + "/cache", P2 + "/tables") if not trial else (SCRATCH + "/t68_trial_r2/cache", SCRATCH + "/t68_trial_r2/tables")
    os.makedirs(out_cache, exist_ok=True); os.makedirs(out_tables, exist_ok=True)
    trial_desc = ("stations %s" % A.stations) if A.stations.strip() else ("%d largest-tide stations" % A.limit)
    log("=== start (review revision r2): radius %.1f km, rayleigh %.2f, sampling %s, workers %d (max %d), prev %s%s%s" % (
        A.radius_km, A.rayleigh, A.sampling, A.workers, A.max_workers, A.prev_npz, ", test only" if A.test_only else "",
        ", TRIAL on %s, all outputs in %s" % (trial_desc, SCRATCH + "/t68_trial_r2") if trial else ""))
    import xarray as xr
    tmp = tempfile.mkdtemp(prefix="gtsm68_", dir=SCRATCH)
    OPTS = dict(constit="auto", trend=False, nodal=True, conf_int="none", method="ols", phase="Greenwich", Rayleigh_min=A.rayleigh, verbose=False)

    # 1. station set (script 67 rule)
    p, _ = extract_member(TIDE_ZIP % 1, tmp, "coords_tide.nc")
    with xr.open_dataset(p) as ds:
        sx = ds["station_x_coordinate"].values.astype(float); sy = ds["station_y_coordinate"].values.astype(float)
        xr_time_jan = ds["time"].values.astype("datetime64[m]"); xr_time_sub = bool(np.any(ds["time"].values.astype("datetime64[s]") != xr_time_jan.astype("datetime64[s]")))
        tide_attrs = {str(k): str(v) for k, v in ds["tide"].attrs.items()}
    os.remove(p)
    log("tide variable attributes (January member): %s" % json.dumps(tide_attrs, ensure_ascii=False))
    q, _ = extract_member(TWL_ZIP_1980, tmp, "coords_twl.nc")
    with xr.open_dataset(q) as ds:
        vx = ds["station_x_coordinate"].values.astype(float); vy = ds["station_y_coordinate"].values.astype(float)
    os.remove(q)
    assert np.array_equal(sx, vx) and np.array_equal(sy, vy), "tide v1 and v3 station coordinates differ"
    o = np.load(OUTLETS, allow_pickle=True)
    ox, oy = o["x_dn"].astype(float), o["y_dn"].astype(float); endo = o["endorheic"].astype(bool); in_tr = o["in_tr"].astype(bool)
    D = hav(ox[:, None], oy[:, None], sx[None, :], sy[None, :])
    sea_like = (~endo) & (D.min(1) <= 50.0)
    sel = np.unique(np.where(D[sea_like] <= A.radius_km)[1]).astype(np.int64); del D
    lon, lat = sx[sel], sy[sel]; sea = sea_of(lon, lat)
    log("stations: %d of %d in the file (tide v1 and v3 coordinates identical), outlets %d, sea-like %d (in Türkiye %d), radius %.0f km; by sea %s" % (
        sel.size, sx.size, len(ox), sea_like.sum(), (sea_like & in_tr).sum(), A.radius_km,
        json.dumps({s: int((sea == s).sum()) for s in ["Black Sea", "Marmara", "Aegean", "Mediterranean"]})))
    cache67 = find_cache67(); station_check = "cache not present at start"
    if cache67:
        with np.load(cache67, allow_pickle=True) as c:
            assert np.array_equal(sel, c["station_index"].astype(np.int64)), "station_index differs from the script 67 cache"
            assert np.array_equal(lon.astype(np.float32), c["lon"]) and np.array_equal(lat.astype(np.float32), c["lat"]), "lon/lat differ from the script 67 cache"
        station_check = "station_index, lon and lat equal to %s" % cache67
    log("station check: %s" % station_check)

    # 2. 2014 10-minute tides at the stations (trial runs never write into the project cache)
    ext_target = EXTRACT if not trial else out_cache + "/gtsm_tide_10min_2014_mouth_stations.npz"
    T = raw = None; ext_used = None
    for cand in [EXTRACT] + sorted(glob.glob(EXTRACT[:-4] + "_r*.npz")) + ([ext_target] if trial else []):
        if not os.path.exists(cand): continue
        with np.load(cand, allow_pickle=True) as z:
            if z["station_index"].size == sel.size and np.array_equal(z["station_index"].astype(np.int64), sel):
                T, raw = z["time"].astype("datetime64[m]"), z["tide_mm"]
                if time_checks(T, raw)["ok"]: ext_used = cand; break
                T = raw = None
    if ext_used:
        checks = time_checks(T, raw); log("tides: reused %s; checks %s" % (ext_used, json.dumps(checks)))
    else:
        ts, raws, nfill = [], [], 0
        for mth in range(1, 13):
            t0 = time.time(); t, r, nf, fill = read_month(mth, sel, tmp)
            assert t[0] == np.datetime64("2014-%02d-01T00:00" % mth, "m"), (mth, t[0])
            ts.append(t); raws.append(r); nfill += nf
            log("tide 2014-%02d read: %d steps, %s to %s, fill values %d, %.1f s" % (mth, t.size, t[0], t[-1], nf, time.time() - t0))
        assert np.array_equal(ts[0], xr_time_jan) and not xr_time_sub, "netCDF4 and xarray time decoding differ in January"
        T, raw = np.concatenate(ts), np.concatenate(raws); del ts, raws
        checks = time_checks(T, raw, fill); checks["xarray_time_decoding_equal_jan"] = True
        log("tides: checks %s" % json.dumps(checks))
        assert checks["ok"], checks
        ext_used = fresh(ext_target)
        np.savez_compressed(ext_used, station_index=sel.astype(np.int32), lon=lon.astype(np.float32), lat=lat.astype(np.float32), time=T, tide_mm=raw,
                            meta=json.dumps({"created": time.strftime("%Y-%m-%d %H:%M:%S"), "units": "mm (int16), m = tide_mm * 0.001",
                                             "source": [TIDE_ZIP % m_ for m_ in range(1, 13)], "checks": checks, "script": "68_tide_harmonics.py"}))
        log("tides: wrote %s" % ext_used)
    assert checks["ok"], checks
    shutil.rmtree(tmp, ignore_errors=True)
    std = np.array([raw[:, j].std() for j in range(sel.size)]) * 1e-3
    jt, js = int(np.argmax(std)), int(np.argmin(std))
    log("2014 tide std: median %.4f m, largest %.4f m at station %d (%.3f E, %.3f N, %s), smallest %.4f m at station %d (%.3f E, %.3f N, %s)" % (
        np.median(std), std[jt], sel[jt], lon[jt], lat[jt], sea[jt], std[js], sel[js], lon[js], lat[js], sea[js]))
    mstart = np.searchsorted(T, np.arange(np.datetime64("2014-01", "M"), np.datetime64("2015-01", "M"), dtype="datetime64[M]").astype("datetime64[m]"))
    mmeans = np.stack([raw[a:b].mean(axis=0) for a, b in zip(mstart, np.r_[mstart[1:], T.size])]) * 1e-3
    mrange = mmeans.max(0) - mmeans.min(0)
    log("2014 monthly means: spread (max minus min of 12 monthly means) median %.4f m, max %.4f m (station %d, %s)" % (
        np.median(mrange), mrange.max(), sel[int(np.argmax(mrange))], sea[int(np.argmax(mrange))]))

    # 3a. time-base tests (largest-tide station, hourly samples to save memory)
    from utide._time_conversion import _normalize_time as _nt
    tb = {}
    tb["ordinal_2014_01_01"] = float(_nt(np.array([T0_2014]))[0]); tb["ordinal_expected"] = dt.date(2014, 1, 1).toordinal()
    astro, _ = ut_astron(_nt(np.array([np.datetime64("2000-01-01T12:00", "m")])))
    got = {"s": astro[1, 0] * 360 % 360, "h": astro[2, 0] * 360 % 360, "p": astro[3, 0] * 360 % 360, "N": -astro[4, 0] * 360 % 360}
    ref = {"s": 218.3165, "h": 280.4665, "p": 83.3532, "N": 125.0445}
    tb["j2000_mean_longitudes_deg"] = {k: round(float(v), 4) for k, v in got.items()}
    tb["j2000_max_abs_err_deg"] = float(max(abs((got[k] - ref[k] + 180) % 360 - 180) for k in ref))
    u_t = raw[:, jt].astype(np.float64) * 1e-3; Th = T[::6]
    cA = fit(Th, u_t[::6], lat[jt], OPTS)
    days = (Th - T0_2014).astype("timedelta64[m]").astype(np.float64) / 1440.0
    cB = fit(days, u_t[::6], lat[jt], OPTS, epoch="2014-01-01")
    aA, gA = amp_phase(cA, list(cA.name)); aB, gB = amp_phase(cB, list(cA.name))
    tb["datetime64_vs_epoch_days_max_dA_m"] = float(np.abs(aA - aB).max()); tb["datetime64_vs_epoch_days_max_dg_deg"] = float(np.abs((gA - gB + 180) % 360 - 180).max())
    rec_t = recon(T, cA); rec_s = recon(T + np.timedelta64(60, "m"), cA)
    tb["reproduction_rmse_m"] = rms(rec_t - u_t); tb["reproduction_expl_var"] = float(1 - (rec_t - u_t).var() / u_t.var())
    tb["shifted_1h_rmse_m"] = rms(rec_s - u_t); tb["series_std_m"] = float(u_t.std())
    tb["ok"] = bool(tb["ordinal_2014_01_01"] == tb["ordinal_expected"] and tb["j2000_max_abs_err_deg"] < 0.01 and tb["datetime64_vs_epoch_days_max_dA_m"] < 1e-9
                    and tb["reproduction_rmse_m"] < 0.05 * tb["series_std_m"] and tb["shifted_1h_rmse_m"] > 5 * tb["reproduction_rmse_m"])
    log("time-base tests (station %d): %s" % (sel[jt], json.dumps(tb)))
    assert tb["ok"], tb
    names_full = [str(cA.name[i]) for i in np.argsort(cA["aux"]["frq"])]

    # 3b. nodal factor conventions and equivalence of the vectorized reconstruction with utide.reconstruct
    nod = nodal_convention_test()
    log("nodal factor tests: %s" % json.dumps(nod))
    assert nod["ok"], nod
    li, cc = coef_order(cA, names_full); mk = np.datetime64("1987-03", "M")
    tm = np.arange(mk.astype("datetime64[m]"), (mk + np.timedelta64(1, "M")).astype("datetime64[m]"), STEP); hu = utide.reconstruct(tm, cA, verbose=False).h
    pe, _, kept = engine_dmax(li, [lat[jt]], [cA.mean], cc[None, :], mk.astype("datetime64[D]"), (mk + np.timedelta64(1, "M")).astype("datetime64[D]"), keep_month=mk)
    p14, _, _ = engine_dmax(li, [lat[jt]], [cA.mean], cc[None, :], T0_2014.astype("datetime64[D]"), T1_2014.astype("datetime64[D]"))
    engine_test = {"station_index": int(sel[jt]), "month": str(mk), "max_abs_10min_m": float(np.abs(kept[0][:, 0] - hu).max()),
                   "max_abs_dmax_m": float(np.abs(pe[:, 0] - dmax(hu)).max()), "max_abs_dmax_2014_m": float(np.abs(p14[:, 0] - dmax(rec_t)).max())}
    engine_test["ok"] = bool(max(engine_test["max_abs_10min_m"], engine_test["max_abs_dmax_m"], engine_test["max_abs_dmax_2014_m"]) < 1e-6)
    log("engine test (vectorized reconstruction against utide.reconstruct): %s" % json.dumps(engine_test))
    assert engine_test["ok"], engine_test

    # 3c. sampling timing test in a fresh worker process
    ctx = mp.get_context("spawn")
    with ctx.Pool(1, initializer=_init_worker, initargs=(T, OPTS)) as pool:
        tp = pool.apply(timing_probe, ((float(lat[jt]), raw[:, jt].copy()),))
    avail_phys, avail_commit = mem_avail_mb(); budget = 0.75 * min(avail_phys, avail_commit)
    if not np.isfinite(budget): budget = 4000.0
    cpu = os.cpu_count() or 4; proj = {}
    for s in ("10min", "hourly"):
        per = tp[s + "_fit_s"] + 2 * tp[s + "_halffits_s"] + 3 * tp[s + "_recon2014_s"] + tp["predict_1yr_s"]
        pk = tp[s + "_peak_mb"] if np.isfinite(tp[s + "_peak_mb"]) else 1000.0
        nw = max(1, min(A.max_workers, cpu - 2, int(budget // max(pk, 1.0))))
        proj[s] = {"per_station_s": round(per, 2), "workers": nw, "wall_min": round(per * sel.size / nw / 60.0, 1), "peak_mb": round(tp[s + "_peak_mb"], 0)}
    dA = np.abs(np.array(tp["10min_A"]) - np.array(tp["hourly_A"])); dg = np.abs((np.array(tp["10min_g"]) - np.array(tp["hourly_g"]) + 180) % 360 - 180)
    big = np.array(tp["10min_A"]) >= 0.005
    equiv = bool(dA.max() <= 5e-4 and (dg[big].max() if big.any() else 0.0) <= 1.0 and abs(tp["10min_rmse10_m"] - tp["hourly_rmse10_m"]) <= 5e-4
                 and abs(tp["10min_dmax_rmse_m"] - tp["hourly_dmax_rmse_m"]) <= 5e-4)
    slower = proj["10min"]["wall_min"] > 1.25 * proj["hourly"]["wall_min"]
    auto_choice = "hourly" if (equiv and slower) else "10min"
    choice = A.sampling if A.sampling != "auto" else auto_choice
    step = 6 if choice == "hourly" else 1
    sampling_test = {"station_index": int(sel[jt]), "probe": {k: (np.round(v, 5).tolist() if isinstance(v, list) else round(float(v), 5)) for k, v in tp.items()},
                     "harm": HARM, "max_dA_m": float(dA.max()), "max_dg_deg_where_A_ge_5mm": float(dg[big].max()) if big.any() else 0.0,
                     "equivalent": equiv, "avail_phys_mb": round(avail_phys), "avail_commit_mb": round(avail_commit), "memory_budget_mb": round(budget),
                     "cpu": cpu, "projection": proj, "projection_formula": "fit + 2 x half-year fits (plain and inferred) + 3 x 2014 reconstruction + check year; the vectorized 1980 to 2024 prediction is common to both samplings and excluded",
                     "wall_10min_more_than_25pct_longer": bool(slower), "auto_decision": auto_choice, "requested": A.sampling, "decision": choice}
    log("sampling test: %s" % json.dumps(sampling_test))
    log("sampling decision: %s samples (requested %s; the auto rule gives %s: hourly equivalent to 10-minute %s, projected wall clock 10-minute %.1f min with %d workers, hourly %.1f min with %d workers)%s" % (
        choice, A.sampling, auto_choice, equiv, proj["10min"]["wall_min"], proj["10min"]["workers"], proj["hourly"]["wall_min"], proj["hourly"]["workers"],
        "; forced on the command line to keep the fits of the reviewed run unchanged" if A.sampling != "auto" and choice != auto_choice else ""))

    # 3d. synthetic test of the MF/MM nodal correction
    syn = lp_synthetic_test(OPTS, step)
    log("MF/MM nodal correction synthetic test: %s" % json.dumps(syn))
    assert syn["ok"], syn

    # 3e. constituent-set sensitivity: Rayleigh criterion 0.99 (adds the constituents that need 365.24 days) at the largest-tide station of each sea
    sens = []
    for s_ in ["Black Sea", "Marmara", "Aegean", "Mediterranean"]:
        idx = np.where(sea == s_)[0]
        if idx.size == 0: continue
        j = int(idx[np.argmax(std[idx])]); u_j = raw[:, j].astype(np.float64) * 1e-3
        c1_ = fit(T[::step], u_j[::step], lat[j], OPTS); c2_ = fit(T[::step], u_j[::step], lat[j], OPTS, Rayleigh_min=0.99)
        added = [str(n) for n in c2_.name if n not in set(c1_.name)]; aa, _ = amp_phase(c2_, added)
        sens.append({"sea": s_, "station_index": int(sel[j]), "std_m": round(float(std[j]), 4), "n_const": [len(c1_.name), len(c2_.name)],
                     "rmse10_m": [round(rms(recon(T, c1_) - u_j), 5), round(rms(recon(T, c2_) - u_j), 5)],
                     "added_amp_m": {n: round(float(a), 4) for n, a in zip(added, aa)}})
    log("constituent sensitivity (Rayleigh %.2f vs 0.99): %s" % (A.rayleigh, json.dumps(sens)))
    max_added = max([max(d_["added_amp_m"].values()) for d_ in sens if d_["added_amp_m"]] or [0.0])
    max_drmse = max([abs(d_["rmse10_m"][0] - d_["rmse10_m"][1]) for d_ in sens] or [0.0])
    const_decision = "Rayleigh %.2f used (%d constituents); at the largest-tide station of each sea the constituents added at Rayleigh 0.99 reach %.4f m and change the in-sample 10-minute RMSE by at most %.4f m%s" % (
        A.rayleigh, len(names_full), max_added, max_drmse, "; WARNING: above 5 mm, consider --rayleigh 0.99" if max_added > 0.005 else "")
    log("constituent decision: %s" % const_decision)
    if A.test_only:
        log("=== test only: stopped after the tests (%.1f min)" % ((time.time() - t_run) / 60)); return

    # 4. per-station fits, skill and the UTide check year
    if A.stations.strip():
        want = [int(x) for x in A.stations.split(",") if x.strip()]
        missing = [s_ for s_ in want if s_ not in set(sel.tolist())]
        assert not missing, "stations not in the set: %s" % missing
        order = np.array([int(np.where(sel == s_)[0][0]) for s_ in want])
    else:
        order = np.arange(sel.size) if not trial else np.argsort(-std)[:A.limit]
    ns = int(order.size)
    dates = np.arange(D0, D1, dtype="datetime64[D]"); assert dates.size == 16437
    nw = A.workers if A.workers > 0 else proj[choice]["workers"]
    nw = max(1, min(nw, ns))
    log("run: %d stations, %s samples, %d worker processes (available memory %.0f MB physical, %.0f MB commit)" % (ns, choice, nw, *mem_avail_mb()))
    col = {int(j): k for k, j in enumerate(order)}
    raw_dmax = np.full((365, ns), np.nan); ins_dmax = np.full((365, ns), np.nan); chk_dmax = np.full((365, ns), np.nan)
    metrics = [None] * ns; cA_all = np.full((ns, len(names_full)), np.nan); cG_all = np.full((ns, len(names_full)), np.nan)
    mean_all = np.full(ns, np.nan); lat_fit = np.full(ns, np.nan)
    state = {"lind": None, "h1": None, "h2": None}; secs, peaks, errors = [], [], []
    t0 = time.time(); last = t0

    def take(res):
        k = col[res["j"]]; raw_dmax[:, k] = res["raw_dmax"]; ins_dmax[:, k] = res["insample_dmax"]; chk_dmax[:, k] = res["check_dmax"]; metrics[k] = res["metrics"]
        assert sorted(res["names"]) == sorted(names_full), "constituent list differs at station %d" % sel[res["j"]]
        a, g, li_ = dict(zip(res["names"], res["A"])), dict(zip(res["names"], res["g"])), dict(zip(res["names"], res["lind"]))
        cA_all[k] = [a[n] for n in names_full]; cG_all[k] = [g[n] for n in names_full]; mean_all[k] = res["mean"]; lat_fit[k] = res["lat_fit"]
        lc = np.array([li_[n] for n in names_full], dtype=int)
        if state["lind"] is None: state["lind"], state["h1"], state["h2"] = lc, res["names_h1"], res["names_h2"]
        assert np.array_equal(lc, state["lind"]) and res["names_h1"] == state["h1"] and res["names_h2"] == state["h2"]
        secs.append(res["seconds"]); peaks.append(res["peak_mb"])

    tasks = ((int(j), float(lat[j]), raw[:, j].copy(), step) for j in order)
    with ctx.Pool(nw, initializer=_init_worker, initargs=(T, OPTS), maxtasksperchild=40) as pool:
        for n_done, res in enumerate(pool.imap_unordered(process_station, tasks, chunksize=1), 1):
            if "error" in res: errors.append(res); log("station %d failed in worker: %s" % (sel[res["j"]], res["error"].strip().splitlines()[-1]))
            else: take(res)
            if time.time() - last > 60 or n_done == ns:
                el = time.time() - t0; last = time.time()
                log("progress: %d of %d stations, %.1f min elapsed, about %.1f min left, median %.1f s per station, peak worker memory %.0f MB" % (
                    n_done, ns, el / 60, el / n_done * (ns - n_done) / 60, np.median(secs) if secs else float("nan"), np.nanmax(peaks) if peaks else float("nan")))
    if errors:
        _init_worker(T, OPTS)
        for e in errors:
            log("retrying station %d in the main process" % sel[e["j"]])
            res = process_station((e["j"], float(lat[e["j"]]), raw[:, e["j"]].copy(), step))
            if "error" in res: log("=== failed: station %d: %s" % (sel[e["j"]], res["error"])); sys.exit(2)
            take(res)
    assert all(m is not None for m in metrics) and np.isfinite(ins_dmax).all() and np.isfinite(chk_dmax).all() and np.isfinite(cA_all).all()
    t_loop = time.time() - t0
    s_idx, s_lon, s_lat, s_sea = sel[order], lon[order], lat[order], sea[order]
    names_h1, names_h2, lind_common = state["h1"], state["h2"], state["lind"]
    log("fits done: %.1f min, median %.1f s per station, peak worker memory %.0f MB" % (t_loop / 60, np.median(secs), np.nanmax(peaks)))

    # 5. 1980 to 2024 prediction with the vectorized reconstruction: plain (UTide factors) and with MF/MM nodal factors (primary)
    phf = lp_nodal_phi(node_longitude(_normalize_time(T[::step]))); eff = {n: complex(phf[n].mean()) for n in LP_CORR}
    lp_ratio = lp_ratio_nodes(D0, D1, eff); lp_cols = [names_full.index(n) for n in LP_CORR]
    c_all = cA_all * np.exp(-1j * np.deg2rad(cG_all))
    chunks = [np.arange(ns)[i:i + CHUNK] for i in range(0, ns, CHUNK)]
    nw2 = max(1, min(nw, len(chunks), int(budget // 1200)))
    tide_plain = np.full((dates.size, ns), np.nan); tide_corr = np.full((dates.size, ns), np.nan); t1 = time.time(); csecs, cpeaks = [], []
    tasks2 = ({"cols": cols, "lind": lind_common, "lat": lat_fit[cols], "mean": mean_all[cols], "c": c_all[cols], "lp_cols": lp_cols, "lp_ratio": lp_ratio} for cols in chunks)
    with ctx.Pool(nw2) as pool:
        for res in pool.imap_unordered(predict_chunk, tasks2, chunksize=1):
            if "error" in res:
                log("=== failed: prediction chunk %s: %s" % (res["cols"].tolist(), res["error"])); raise RuntimeError("prediction chunk failed")
            tide_plain[:, res["cols"]] = res["plain"]; tide_corr[:, res["cols"]] = res["corr"]; csecs.append(res["seconds"]); cpeaks.append(res["peak_mb"])
    assert np.isfinite(tide_plain).all() and np.isfinite(tide_corr).all()
    t_pred = time.time() - t1
    log("prediction: %d chunks of up to %d stations, %d workers, %.1f min, median %.1f s per chunk, peak worker memory %.0f MB" % (
        len(chunks), CHUNK, nw2, t_pred / 60, np.median(csecs), np.nanmax(cpeaks)))

    # 5b. checks of the prediction and size of the MF/MM correction
    i14 = slice(int((np.datetime64("2014-01-01", "D") - D0).astype(int)), int((np.datetime64("2015-01-01", "D") - D0).astype(int)))
    ick = slice(int((np.datetime64("%d-01-01" % CHECK_YEAR, "D") - D0).astype(int)), int((np.datetime64("%d-01-01" % (CHECK_YEAR + 1), "D") - D0).astype(int)))
    yrs = dates.astype("datetime64[Y]").astype(int) + 1970; uy = np.arange(1980, 2025)
    cosN_y = np.array([np.cos(node_longitude(_normalize_time(np.arange(np.datetime64("%d-01-01" % y, "D"), np.datetime64("%d-01-01" % (y + 1), "D"), np.timedelta64(5, "D")).astype("datetime64[m]")))).mean() for y in uy])
    high_years = uy[cosN_y >= HIGH_NODE_COSN]; hi = np.isin(yrs, high_years)
    dcorr = tide_corr - tide_plain
    prev_maxabs = np.full(ns, np.nan); prev_check = "not done: %s missing" % A.prev_npz
    if os.path.exists(A.prev_npz):
        with np.load(A.prev_npz, allow_pickle=True) as z:
            zi = z["station_index"].astype(np.int64); zd = z["dates"].astype("datetime64[D]")
            if np.array_equal(zd, dates) and set(s_idx.tolist()) <= set(zi.tolist()):
                pos = {int(s): i for i, s in enumerate(zi)}; pc = [pos[int(s)] for s in s_idx]
                prev = z["tide_dmax"][:, pc].astype(np.float64); prev_maxabs = np.abs(tide_plain - prev).max(0); del prev
                prev_check = "plain prediction against %s (UTide monthly reconstruct, float32): max abs %.2e m" % (A.prev_npz, prev_maxabs.max())
            else:
                prev_check = "not done: stations or dates of %s differ" % A.prev_npz
    for k in range(ns):
        m = metrics[k]
        m["pred2014_vs_insample_maxabs_m"] = float(np.abs(tide_plain[i14, k] - ins_dmax[:, k]).max())
        m["engine_vs_utide_check_year_dmax_maxabs_m"] = float(np.abs(tide_plain[ick, k] - chk_dmax[:, k]).max())
        m["engine_plain_vs_prev_file_maxabs_m"] = float(prev_maxabs[k])
        m["insample_dmax_rmse_lpcorr_m"] = rms(tide_corr[i14, k] - raw_dmax[:, k]); m["insample_dmax_bias_lpcorr_m"] = float(np.mean(tide_corr[i14, k] - raw_dmax[:, k]))
        m["lp_MF_amp_m"] = float(cA_all[k, names_full.index("MF")]); m["lp_MM_amp_m"] = float(cA_all[k, names_full.index("MM")])
        m["lp_nodal_corr_dmax_maxabs_m"] = float(np.abs(dcorr[:, k]).max()); m["lp_nodal_corr_dmax_rms_high_node_m"] = rms(dcorr[hi, k])
        m["lp_nodal_corr_dmax_maxabs_2014_m"] = float(np.abs(dcorr[i14, k]).max())
    eng_max = {"pred2014_vs_insample": max(m["pred2014_vs_insample_maxabs_m"] for m in metrics),
               "check_year": max(m["engine_vs_utide_check_year_dmax_maxabs_m"] for m in metrics), "prev_file": float(np.nanmax(prev_maxabs)) if np.isfinite(prev_maxabs).any() else None}
    log("prediction checks (max abs over stations, m): 2014 against the UTide in-sample reconstruction %.2e; %d against monthly utide.reconstruct %.2e; %s" % (
        eng_max["pred2014_vs_insample"], CHECK_YEAR, eng_max["check_year"], prev_check))
    assert eng_max["pred2014_vs_insample"] < 1e-6 and eng_max["check_year"] < 1e-6 and (eng_max["prev_file"] is None or eng_max["prev_file"] < 1e-6), eng_max
    lp_amp = {n: {"median_m": round(float(np.median(cA_all[:, names_full.index(n)])), 5), "max_m": round(float(cA_all[:, names_full.index(n)].max()), 5)} for n in LP_CORR + LP_UNCORR}
    kmax = np.unravel_index(int(np.argmax(np.abs(dcorr))), dcorr.shape)
    rms_hi = np.sqrt(np.mean(dcorr[hi] ** 2, axis=0)); rms_all = np.sqrt(np.mean(dcorr ** 2, axis=0))
    lp_summary = {"eff_2014_abs_arg_deg": {n: [round(abs(v), 4), round(float(np.rad2deg(np.angle(v))), 2)] for n, v in eff.items()},
                  "high_node_years_rule": "annual mean cos N >= %.1f (MF f >= 1.25)" % HIGH_NODE_COSN, "high_node_years": high_years.tolist(),
                  "corr_minus_plain_dmax_maxabs_m": round(float(np.abs(dcorr).max()), 5), "maxabs_at": {"station_index": int(s_idx[kmax[1]]), "sea": str(s_sea[kmax[1]]), "date": str(dates[kmax[0]])},
                  "station_rms_high_node_years_median_m": round(float(np.median(rms_hi)), 5), "station_rms_high_node_years_max_m": round(float(rms_hi.max()), 5),
                  "station_rms_all_years_median_m": round(float(np.median(rms_all)), 5), "maxabs_2014_m": round(float(np.abs(dcorr[i14]).max()), 5),
                  "by_sea_station_maxabs_median_m": {s_: round(float(np.median(np.abs(dcorr[:, s_sea == s_]).max(0))), 5) for s_ in ["Black Sea", "Marmara", "Aegean", "Mediterranean"] if (s_sea == s_).any()},
                  "amplitudes": lp_amp, "uncorrected_msf_msm_bound_m": round(0.26 * max(lp_amp["MSF"]["max_m"], lp_amp["MSM"]["max_m"]), 5),
                  "insample_dmax_rmse_median_plain_m": round(float(np.median([m["insample_dmax_rmse_m"] for m in metrics])), 6),
                  "insample_dmax_rmse_median_corrected_m": round(float(np.median([m["insample_dmax_rmse_lpcorr_m"] for m in metrics])), 6)}
    log("MF/MM nodal correction: %s" % json.dumps(lp_summary))
    td = tide_corr

    # 6. consistency with the v3 reanalysis (on the corrected tide; key medians also for the plain tide)
    waited = 0.0
    while cache67 is None and waited < A.wait_cache_min * 60:
        time.sleep(30); waited += 30; cache67 = find_cache67()
    if cache67 is None:
        log("=== failed: v3 cache still missing after %.0f min" % (waited / 60)); sys.exit(3)
    with np.load(cache67, allow_pickle=True) as c:
        assert np.array_equal(c["station_index"].astype(np.int64), sel), "station_index differs from the script 67 cache"
        assert np.array_equal(lon.astype(np.float32), c["lon"]) and np.array_equal(lat.astype(np.float32), c["lat"]), "lon/lat differ from the script 67 cache"
        assert np.array_equal(c["dates"].astype("datetime64[D]"), dates), "dates differ from the script 67 cache"
        surge = c["surge_dmax"][:, order].astype(np.float64); twl = c["twl_dmax"][:, order].astype(np.float64)
    station_check = "station_index, lon, lat and dates equal to %s" % cache67
    log("station check at the consistency step: %s" % station_check)
    resid = twl - surge; rd = raw_dmax; cm = mean_all; V = {}
    V["v3_corr_1980_2024"] = corr(td, resid); V["v3_corr_2014"] = corr(td[i14], resid[i14]); V["v3_corr_2014_rawtide"] = corr(rd, resid[i14])
    bound = twl <= td + surge + MARGIN; bound_plain = twl <= tide_plain + surge + MARGIN
    V["v3_share_bound_1980_2024"] = bound.mean(0); V["v3_share_bound_2014"] = bound[i14].mean(0)
    V["v3_share_bound_2014_rawtide"] = (twl[i14] <= rd + surge[i14] + MARGIN).mean(0)
    off = resid - td
    V["v3_offset_median_1980_2024_m"] = np.median(off, axis=0); V["v3_offset_median_2014_m"] = np.median(off[i14], axis=0)
    # bound controls, 2014
    tw14, sg14, td14, a14, b14 = twl[i14], surge[i14], td[i14], i14.start, i14.stop
    V["v3_share_bound_2014_mean_level_only"] = (tw14 <= cm[None, :] + sg14 + MARGIN).mean(0)
    V["v3_share_bound_2014_shift7d"] = np.maximum((tw14 <= td[a14 - 7:b14 - 7] + sg14 + MARGIN).mean(0), (tw14 <= td[a14 + 7:b14 + 7] + sg14 + MARGIN).mean(0))
    V["v3_share_bound_2014_zero_mean_tide"] = (tw14 <= td14 - cm[None, :] + sg14 + MARGIN).mean(0)
    V["v3_offset_median_2014_zero_mean_tide_m"] = np.median(resid[i14] - (td14 - cm[None, :]), axis=0)
    V["v3_bound_informative"] = ((V["v3_share_bound_2014_mean_level_only"] <= BOUND_INFORMATIVE) & (V["v3_share_bound_2014_shift7d"] <= BOUND_INFORMATIVE)).astype(int)
    # annual anomalies and mean level
    ta, ra, sa = annual_anomaly(td, yrs), annual_anomaly(resid, yrs), annual_anomaly(surge, yrs)
    V["v3_corr_1980_2024_annual_means_removed"] = corr(ta, ra)
    V["v3_corr_1980_2024_annual_means_removed_utide_plain"] = corr(annual_anomaly(tide_plain, yrs), ra)
    ny = np.bincount(yrs - 1980, minlength=uy.size); k14 = int(np.where(uy == 2014)[0][0])
    off_y = np.stack([np.median(off[yrs == y], axis=0) for y in uy])
    lvl_y = np.stack([np.median(resid[yrs == y] - (td[yrs == y] - cm[None, :]), axis=0) for y in uy])
    bound_adj = twl <= td + np.repeat(off_y - off_y[k14], ny, axis=0) + surge + MARGIN
    V["v3_share_bound_1980_2024_level_adjusted"] = bound_adj.mean(0)
    V["v3_level_trend_mm_per_yr"] = np.polyfit(uy.astype(float), off_y, 1)[0] * 1000.0
    prox_y = np.empty((uy.size, ns))
    for iy, y in enumerate(uy):
        my = yrs == y; low = surge[my] <= np.quantile(surge[my], 0.25, axis=0)
        prox_y[iy] = np.where(low, twl[my], 0.0).sum(0) / low.sum(0)
    V["v3_level_proxy_trend_mm_per_yr"] = np.polyfit(uy.astype(float), prox_y, 1)[0] * 1000.0
    V["v3_level_trend_proxy_minus_offset_mm_per_yr"] = V["v3_level_proxy_trend_mm_per_yr"] - V["v3_level_trend_mm_per_yr"]
    V["v3_level_proxy_annual_corr"] = corr(prox_y, off_y)
    bound_tr = twl <= td + np.repeat(np.outer(uy - 2014.0, V["v3_level_proxy_trend_mm_per_yr"] * 1e-3), ny, axis=0) + surge + MARGIN
    V["v3_share_bound_1980_2024_level_adjusted_proxy_trend"] = bound_tr.mean(0)
    # lag test
    lagc = {}
    for name, (x, y) in {"raw": (td, resid), "annual_means_removed": (ta, ra), "first_difference": (np.diff(td, axis=0), np.diff(resid, axis=0))}.items():
        lagc[name] = lag_corr(x, y); V["v3_peak_lag_%s_d" % name] = LAGS[np.argmax(lagc[name], axis=0)]
    lagc["2014_rawtide"] = lag_corr(rd, resid[i14]); lagc["2014_predicted"] = lag_corr(td[i14], resid[i14])
    V["v3_peak_lag_2014_rawtide_d"] = LAGS[np.argmax(lagc["2014_rawtide"], axis=0)]; V["v3_peak_lag_2014_predicted_d"] = LAGS[np.argmax(lagc["2014_predicted"], axis=0)]
    i0 = int(np.where(LAGS == 0)[0][0])
    V["v3_corr_first_difference_lag0"] = lagc["first_difference"][i0]; V["v3_corr_first_difference_peak"] = lagc["first_difference"].max(0)
    lagfd, lag14 = V["v3_peak_lag_first_difference_d"], V["v3_peak_lag_2014_rawtide_d"]
    timing_flag = ["" if l == 0 else ("v3 lag %+d d, same with raw v1 2014 tide" % l if l14 == l else "v3 lag %+d d, not reproduced by raw v1 2014 tide" % l)
                   for l, l14 in zip(lagfd.tolist(), lag14.tolist())]
    # disagreement columns
    tstd = np.array([m["tide_std_2014_m"] for m in metrics]); surge_dd = np.diff(surge, axis=0).std(0)
    V["surge_day_to_day_std_m"] = surge_dd; V["tide_to_surge_ratio"] = tstd / surge_dd
    V["surge_on_tide_slope"] = (ta * sa).sum(0) / (ta * ta).sum(0)
    dS = np.abs(np.diff(surge, axis=0)); medS = np.median(dS, axis=0); infr = np.full((1, ns), np.inf)
    calm = (np.vstack([infr, dS]) <= medS) & (np.vstack([dS, infr]) <= medS)
    V["v3_corr_calm_days"] = corr_masked(ta, ra, calm); V["v3_calm_day_share"] = calm.mean(0)
    V["v3_corr_low_surge_days"] = corr_masked(ta, ra, sa <= np.quantile(sa, 1.0 / 3.0, axis=0))
    tdays = (dates - dates[0]).astype(np.float64); mnames = list(MOD_PERIODS); per = [MOD_PERIODS[n] for n in mnames]
    At, Pt = harmonic_amps(ta, tdays, per); As, _ = harmonic_amps(sa, tdays, per); Ar, Pr = harmonic_amps(ra, tdays, per)
    for i, n in enumerate(mnames): V["dmax_mod_%s_amp_m" % n] = At[i]
    dom_t = [mnames[i] for i in np.argmax(At, axis=0)]; dom_r = [mnames[i] for i in np.argmax(Ar, axis=0)]
    V["dmax_mod_peak_period_d"] = peak_period(ta); V["v3_resid_mod_peak_period_d"] = peak_period(ra)
    iS = mnames.index("MSf")
    V["msf_amp_ratio_surge_to_tide"] = As[iS] / At[iS]; V["msf_amp_ratio_resid_to_tide"] = Ar[iS] / At[iS]
    V["msf_lag_resid_days"] = ((Pr[iS] - Pt[iS] + np.pi) % (2 * np.pi) - np.pi) / (2 * np.pi) * MOD_PERIODS["MSf"]
    # node-cycle test: Mf-band amplitude of the annual-anomaly daily maximum in high-node over low-node years (corrected tide, plain tide, v3 resid)
    low_years = uy[cosN_y <= -HIGH_NODE_COSN]; mh, ml = np.isin(yrs, high_years), np.isin(yrs, low_years); iMf = mnames.index("Mf")
    for nm_, x_ in (("tide", ta), ("tide_utide_plain", annual_anomaly(tide_plain, yrs)), ("v3_resid", ra)):
        ah_, _ = harmonic_amps(x_[mh], tdays[mh], per); al_, _ = harmonic_amps(x_[ml], tdays[ml], per)
        V["mf_node_ratio_%s" % nm_] = ah_[iMf] / al_[iMf]
        if nm_ != "tide_utide_plain": V["mf_band_amp_low_node_%s_m" % nm_] = al_[iMf]
    V["mf_node_v3_closer_to_corrected"] = (np.abs(V["mf_node_ratio_v3_resid"] - V["mf_node_ratio_tide"]) < np.abs(V["mf_node_ratio_v3_resid"] - V["mf_node_ratio_tide_utide_plain"])).astype(int)
    hA = cA_all[:, [names_full.index(n) for n in HARM]]; hG = cG_all[:, [names_full.index(n) for n in HARM]]
    V["form_factor"] = (hA[:, 3] + hA[:, 4]) / (hA[:, 0] + hA[:, 1])
    flag = V["v3_corr_1980_2024_annual_means_removed"] < CORR_FLAG; V["v3_disagreement_flag"] = flag.astype(int)
    reason = [("tidal residual in v3 surge" if sl >= SLOPE_TIDAL else ("daily-max definition, low tide-to-surge ratio" if rt < RATIO_LOW else "unexplained")) if f else ""
              for f, sl, rt in zip(flag.tolist(), V["surge_on_tide_slope"].tolist(), V["tide_to_surge_ratio"].tolist())]
    for k in range(ns):
        for key, arr in V.items(): metrics[k][key] = arr[k].item()
        metrics[k].update({"v3_timing_flag": timing_flag[k], "v3_disagreement_reason": reason[k], "dmax_mod_dominant": dom_t[k], "v3_resid_mod_dominant": dom_r[k]})
    # by year and plain-tide reference
    v3_by_year = {}
    for iy, y in enumerate(uy):
        my = yrs == y
        v3_by_year[int(y)] = {"corr_median": round(float(np.median(corr(td[my], resid[my]))), 4), "corr_median_utide_plain": round(float(np.median(corr(tide_plain[my], resid[my]))), 4),
                              "offset_median_m": round(float(np.median(off_y[iy])), 4), "level_offset_zero_mean_tide_median_m": round(float(np.median(lvl_y[iy])), 4),
                              "level_proxy_minus_2014_median_m": round(float(np.median(prox_y[iy] - prox_y[k14])), 4),
                              "share_bound_median": round(float(np.median(bound[my].mean(0))), 4),
                              "share_bound_level_adjusted_median": round(float(np.median(bound_adj[my].mean(0))), 4),
                              "share_bound_level_adjusted_proxy_trend_median": round(float(np.median(bound_tr[my].mean(0))), 4)}
    plain_ref = {"v3_corr_1980_2024_median": round(float(np.median(corr(tide_plain, resid))), 4), "v3_corr_2014_median": round(float(np.median(corr(tide_plain[i14], resid[i14]))), 4),
                 "v3_corr_annual_means_removed_median": round(float(np.median(V["v3_corr_1980_2024_annual_means_removed_utide_plain"])), 4),
                 "v3_share_bound_1980_2024_median": round(float(np.median(bound_plain.mean(0))), 4)}
    del bound, bound_plain, bound_adj, bound_tr, calm, dS, off

    # 7. summaries
    SEAS = ["Black Sea", "Marmara", "Aegean", "Mediterranean"]
    base_keys = ["tide_std_2014_m", "mean_2014_m", "insample_rmse_10min_m", "insample_expl_var", "insample_dmax_rmse_m", "insample_dmax_bias_m", "insample_dmax_rmse_lpcorr_m",
                 "insample_dmax_bias_lpcorr_m", "oos_h1_to_h2_dmax_rmse_m", "oos_h2_to_h1_dmax_rmse_m", "oos_dmax_rmse_m", "oos_infer_h1_to_h2_dmax_rmse_m",
                 "oos_infer_h2_to_h1_dmax_rmse_m", "oos_infer_dmax_rmse_m", "pred2014_vs_insample_maxabs_m", "engine_vs_utide_check_year_dmax_maxabs_m",
                 "engine_plain_vs_prev_file_maxabs_m", "lp_MF_amp_m", "lp_MM_amp_m", "lp_nodal_corr_dmax_maxabs_m", "lp_nodal_corr_dmax_rms_high_node_m", "lp_nodal_corr_dmax_maxabs_2014_m"]
    keys = base_keys + list(V.keys())
    M = {k: np.array([m[k] for m in metrics], dtype=float) for k in keys}
    isea = {s_: s_sea == s_ for s_ in SEAS if (s_sea == s_).any()}

    def st(k):
        return {"median": float(np.nanmedian(M[k])), "min": float(np.nanmin(M[k])), "max": float(np.nanmax(M[k]))} if np.isfinite(M[k]).any() else None

    def med(k, ii):
        return round(float(np.nanmedian(M[k][ii])), 4) if ii.any() and np.isfinite(M[k][ii]).any() else None

    def worst(k, n=5, low=True):
        if not np.isfinite(M[k]).any(): return []
        ii = np.argsort(M[k] if low else -M[k])[:n]
        return [{"station_index": int(s_idx[i]), "lon": round(float(s_lon[i]), 3), "lat": round(float(s_lat[i]), 3), "sea": str(s_sea[i]),
                 "value": round(float(M[k][i]), 5), "M2_amp_m": round(float(hA[i, 0]), 4)} for i in ii]

    def ranges(v):
        v = sorted(int(x) for x in v); out = []
        for x in v:
            if out and x == out[-1][1] + 1: out[-1][1] = x
            else: out.append([x, x])
        return ", ".join(str(a) if a == b else "%d to %d" % (a, b) for a, b in out)

    def fmt_sea(d): return ", ".join("%s %.2f" % (k_, v_) for k_, v_ in d.items())

    summary = {k: st(k) for k in keys}
    by_sea = {}
    for s_, ii in isea.items():
        by_sea[s_] = {"n": int(ii.sum()), "M2_amp_median_m": float(np.median(hA[ii, 0])), "K1_amp_median_m": float(np.median(hA[ii, 3]))}
        by_sea[s_].update({k + "_median": med(k, ii) for k in keys})
    worst_lists = {"insample_dmax_rmse_highest": worst("insample_dmax_rmse_m", low=False), "oos_dmax_rmse_highest": worst("oos_dmax_rmse_m", low=False),
                   "oos_infer_dmax_rmse_highest": worst("oos_infer_dmax_rmse_m", low=False), "v3_corr_1980_2024_lowest": worst("v3_corr_1980_2024"),
                   "v3_corr_2014_lowest": worst("v3_corr_2014"), "v3_corr_annual_means_removed_lowest": worst("v3_corr_1980_2024_annual_means_removed"),
                   "v3_share_bound_1980_2024_lowest": worst("v3_share_bound_1980_2024"), "v3_share_bound_level_adjusted_lowest": worst("v3_share_bound_1980_2024_level_adjusted"),
                   "v3_share_bound_level_adjusted_proxy_trend_lowest": worst("v3_share_bound_1980_2024_level_adjusted_proxy_trend"),
                   "lp_nodal_corr_dmax_maxabs_highest": worst("lp_nodal_corr_dmax_maxabs_m", low=False)}
    nz = np.where(lagfd != 0)[0]
    lag_summary = {"convention": "corr(tide_dmax[t], resid[t + L]), resid = twl_dmax - surge_dmax, L in days; positive L: v3 later than the tide",
                   "count_by_peak_lag": {name: {str(int(l)): int((V["v3_peak_lag_%s_d" % name] == l).sum()) for l in LAGS} for name in ["raw", "annual_means_removed", "first_difference", "2014_rawtide", "2014_predicted"]},
                   "median_corr_by_lag": {name: {str(int(l)): round(float(v), 4) for l, v in zip(LAGS, np.median(cc_, axis=1))} for name, cc_ in lagc.items()},
                   "n_nonzero_first_difference": int(nz.size), "n_reproduced_by_raw_2014_tide": int((lag14[nz] == lagfd[nz]).sum()),
                   "stations_nonzero_first_difference": [{"station_index": int(s_idx[i]), "sea": str(s_sea[i]), "lag_first_difference_d": int(lagfd[i]), "lag_2014_rawtide_d": int(lag14[i]),
                                                          "lag_raw_d": int(V["v3_peak_lag_raw_d"][i]), "lag_annual_means_removed_d": int(V["v3_peak_lag_annual_means_removed_d"][i])} for i in nz]}
    bkeys = ["v3_share_bound_2014", "v3_share_bound_2014_rawtide", "v3_share_bound_2014_mean_level_only", "v3_share_bound_2014_shift7d", "v3_share_bound_2014_zero_mean_tide", "v3_offset_median_2014_zero_mean_tide_m"]
    inf_share = {s_: float(V["v3_bound_informative"][ii].mean()) for s_, ii in isea.items()}
    bound_summary = {"median_all": {k: round(float(np.median(V[k])), 4) for k in bkeys}, "by_sea_median": {k: {s_: med(k, ii) for s_, ii in isea.items()} for k in bkeys},
                     "informative_by_sea": {s_: "%d of %d" % (int(V["v3_bound_informative"][ii].sum()), int(ii.sum())) for s_, ii in isea.items()},
                     "rule": "informative where the mean-level-only share and the 7-day shifted share are both <= %.2f" % BOUND_INFORMATIVE}
    lkeys = ["v3_level_trend_mm_per_yr", "v3_level_proxy_trend_mm_per_yr", "v3_level_trend_proxy_minus_offset_mm_per_yr", "v3_level_proxy_annual_corr",
             "v3_share_bound_1980_2024_level_adjusted", "v3_share_bound_1980_2024_level_adjusted_proxy_trend"]
    level_summary = {k: st(k) for k in lkeys}
    retention = M["mf_band_amp_low_node_v3_resid_m"] / M["mf_band_amp_low_node_tide_m"]; closer = M["mf_node_v3_closer_to_corrected"] > 0.5
    discrim = (retention >= 0.7) & (retention <= 1.3) & (np.abs(M["mf_node_ratio_tide"] - M["mf_node_ratio_tide_utide_plain"]) >= 0.2)
    amr_change = M["v3_corr_1980_2024_annual_means_removed"] - M["v3_corr_1980_2024_annual_means_removed_utide_plain"]
    node_summary = {"high_node_years": high_years.tolist(), "low_node_years": low_years.tolist(), "band_period_d": MOD_PERIODS["Mf"],
                    "by_sea_median": {k: {s_: med(k, ii) for s_, ii in isea.items()} for k in ["mf_node_ratio_tide", "mf_node_ratio_tide_utide_plain", "mf_node_ratio_v3_resid"]},
                    "v3_retention_by_sea_median": {s_: round(float(np.median(retention[ii])), 3) for s_, ii in isea.items()},
                    "closer_to_corrected": [int(closer.sum()), ns], "discriminating_closer_to_corrected": [int((closer & discrim).sum()), int(discrim.sum())],
                    "discriminating_by_sea": {s_: "%d of %d" % (int((closer & discrim & ii).sum()), int((discrim & ii).sum())) for s_, ii in isea.items()},
                    "amr_corr_change_corrected_minus_plain_by_sea_median": {s_: round(float(np.median(amr_change[ii])), 4) for s_, ii in isea.items()}}
    node_summary["sea_closer"] = {s_: ("corrected" if abs(node_summary["by_sea_median"]["mf_node_ratio_v3_resid"][s_] - node_summary["by_sea_median"]["mf_node_ratio_tide"][s_])
                                       < abs(node_summary["by_sea_median"]["mf_node_ratio_v3_resid"][s_] - node_summary["by_sea_median"]["mf_node_ratio_tide_utide_plain"][s_]) else "plain")
                                  for s_ in isea}
    dkeys = ["v3_corr_1980_2024_annual_means_removed", "v3_corr_2014", "v3_corr_2014_rawtide", "tide_std_2014_m", "surge_day_to_day_std_m", "tide_to_surge_ratio", "surge_on_tide_slope",
             "v3_corr_calm_days", "v3_corr_low_surge_days", "msf_amp_ratio_surge_to_tide", "msf_amp_ratio_resid_to_tide", "msf_lag_resid_days"]
    reason_arr = np.array(reason, dtype=object); groups = {}
    for r_ in sorted(set(reason) - {""}):
        ii = reason_arr == r_
        groups[r_] = {"n": int(ii.sum()), "by_sea": {s_: int((ii & jj).sum()) for s_, jj in isea.items() if (ii & jj).any()}, "stations": [int(s) for s in s_idx[ii]],
                      "lon_range": [round(float(s_lon[ii].min()), 3), round(float(s_lon[ii].max()), 3)], "lat_range": [round(float(s_lat[ii].min()), 3), round(float(s_lat[ii].max()), 3)],
                      "medians": {k: med(k, ii) for k in dkeys}}
    ref_unflagged = {s_: {"n": int((ii & ~flag).sum()), "medians": {k: med(k, ii & ~flag) for k in dkeys}} for s_, ii in isea.items()}
    dis_summary = {"rule": "flag where v3_corr_1980_2024_annual_means_removed < %.1f; reason 'tidal residual in v3 surge' if surge_on_tide_slope >= %.1f, else 'daily-max definition, low tide-to-surge ratio' if tide_to_surge_ratio < %.1f, else 'unexplained'" % (CORR_FLAG, SLOPE_TIDAL, RATIO_LOW),
                   "n_flagged": int(flag.sum()), "groups": groups, "unflagged_by_sea": ref_unflagged, "n_unflagged_ratio_below_1": int(((M["tide_to_surge_ratio"] < RATIO_LOW) & ~flag).sum())}
    dom_arr = np.array(dom_t, dtype=object); pp = M["dmax_mod_peak_period_d"]
    mod_summary = {"dominant_count": {n: int((dom_arr == n).sum()) for n in mnames}, "resid_dominant_count": {n: int(sum(d == n for d in dom_r)) for n in mnames},
                   "agree_tide_resid": int(sum(a == b for a, b in zip(dom_t, dom_r))), "non_MSf_by_sea": {s_: {n: int(((dom_arr == n) & ii).sum()) for n in mnames if n != "MSf"} for s_, ii in isea.items()},
                   "peak_period_class_count": {"near_13.66": int((np.abs(pp - 13.66) < 0.1).sum()), "near_14.77": int((np.abs(pp - 14.77) < 0.1).sum()), "near_27.55": int((np.abs(pp - 27.55) < 0.2).sum())}}
    g_ae = (dom_arr == "Mf") & (s_sea == "Aegean")
    if g_ae.any():
        mod_summary["aegean_Mf_group"] = {"n": int(g_ae.sum()), "stations": [int(s) for s in s_idx[g_ae]], "lon_range": [round(float(s_lon[g_ae].min()), 2), round(float(s_lon[g_ae].max()), 2)],
                                          "lat_range": [round(float(s_lat[g_ae].min()), 2), round(float(s_lat[g_ae].max()), 2)],
                                          "form_factor_range": [round(float(M["form_factor"][g_ae].min()), 2), round(float(M["form_factor"][g_ae].max()), 2)],
                                          "M2_K1_O1_median_m": [round(float(np.median(hA[g_ae, k])), 4) for k in (0, 3, 4)]}
    cy = sorted(v3_by_year.items()); ylo = min(cy, key=lambda kv: kv[1]["corr_median"]); yhi = max(cy, key=lambda kv: kv[1]["corr_median"])
    corr_year_sentence = "The per-year median correlation of the predicted daily maximum tide with twl_dmax - surge_dmax lies between %.2f (%d) and %.2f (%d)." % (ylo[1]["corr_median"], ylo[0], yhi[1]["corr_median"], yhi[0])
    last_full = None
    for y, v in cy:
        if v["share_bound_median"] >= 0.995: last_full = y
        else: break
    if last_full is None: bound_year_sentence = "The median unadjusted bound share is below 0.995 already in 1980."
    elif last_full >= 2024: bound_year_sentence = "The median unadjusted bound share rounds to 1.00 in every year from 1980 to 2024."
    else:
        bound_year_sentence = "The median unadjusted bound share rounds to 1.00 in every year from 1980 through %d, then %.2f in %d, %.2f in %d and %.2f in 2024." % (
            last_full, v3_by_year[last_full + 1]["share_bound_median"], last_full + 1, v3_by_year[min(last_full + 2, 2024)]["share_bound_median"], min(last_full + 2, 2024), v3_by_year[2024]["share_bound_median"])

    # 8. notes (plain-language interpretation stored in meta and log)
    mfr, mmr = nod["mf_f_range"], nod["mm_f_range"]
    notes = {}
    art = {"Black Sea": "the Black Sea", "Marmara": "the Sea of Marmara", "Aegean": "the Aegean", "Mediterranean": "the Mediterranean"}

    def join_words(lst, conj):
        return "" if not lst else (lst[0] if len(lst) == 1 else ", ".join(lst[:-1]) + " " + conj + " " + lst[-1])

    nsm = node_summary["by_sea_median"]
    near_p = [art[s_] for s_, v in node_summary["sea_closer"].items() if v == "plain"]; near_c = [art[s_] for s_, v in node_summary["sea_closer"].items() if v == "corrected"]
    v3_sentence = "By sea median, v3 is closer to the plain ratio in %s%s." % (join_words(near_p, "and") or "no sea", "" if not near_c else " and to the corrected ratio in %s" % join_words(near_c, "and"))
    notes["utide_long_period_nodal"] = (
        "UTide 0.4.0 leaves SSA MSM MM MSF MF without nodal factors (F = 1 and U = 0 at all times; its constants table has no satellites for them), so a plain UTide "
        "prediction keeps the 2014 amplitude and phase of MF and MM in every year, although the equilibrium MF factor ranges from %.2f to %.2f over the 18.6-year cycle "
        "(%.3f absorbed by the 2014 fit) and the MM factor from %.2f to %.2f. tide_dmax in this file multiplies the MF and MM terms by the standard factors relative to "
        "their 2014 mean. Effect on the daily maximum (corrected minus plain): at most %.1f mm (station %d, %s, %s); station RMS median %.2f mm and max %.2f mm in the "
        "high-node years %s; at most %.2f mm in 2014. Largest fitted amplitudes: MF %.1f mm, MM %.1f mm, SSA %.1f mm (solar, f = 1); MSF %.2f mm and MSM %.2f mm are "
        "left uncorrected (even a nodal swing of 26 percent, as for MM, would change them by at most %.2f mm). Synthetic test, daily-maximum RMSE in 1987: %.2f mm plain, "
        "%.2f mm corrected. Against the v3 reanalysis the correction changes the annual-anomaly correlation by a median of %s. A node-cycle test compares the Mf-band "
        "(13.66 d) amplitude of the annual-anomaly daily maximum in the high-node years with the low-node years %s: median ratio by sea %s for the corrected tide, %s for "
        "the plain tide and %s for v3 twl_dmax - surge_dmax (v3 keeps %s of the tide's low-node Mf-band amplitude). v3 is closer to the corrected ratio at %d of %d "
        "stations, and at %d of %d stations where the test discriminates (v3 keeps 0.7 to 1.3 of the amplitude and the two tide ratios differ by at least 0.2). %s The v3 "
        "daily maxima do not settle whether GTSM carries the modulation; fitting a second GTSM v1 model year (for example 2006, a high-node year, with script 66) would. "
        "Both series are stored: tide_dmax (corrected, primary) and tide_dmax_utide_plain (equal to the reviewed file %s to %.1e m).") % (
        mfr[0], mfr[1], lp_summary["eff_2014_abs_arg_deg"]["MF"][0], mmr[0], mmr[1], lp_summary["corr_minus_plain_dmax_maxabs_m"] * 1e3, lp_summary["maxabs_at"]["station_index"],
        lp_summary["maxabs_at"]["sea"], lp_summary["maxabs_at"]["date"], lp_summary["station_rms_high_node_years_median_m"] * 1e3, lp_summary["station_rms_high_node_years_max_m"] * 1e3,
        ranges(high_years), lp_summary["maxabs_2014_m"] * 1e3, lp_amp["MF"]["max_m"] * 1e3, lp_amp["MM"]["max_m"] * 1e3, lp_amp["SSA"]["max_m"] * 1e3, lp_amp["MSF"]["max_m"] * 1e3,
        lp_amp["MSM"]["max_m"] * 1e3, lp_summary["uncorrected_msf_msm_bound_m"] * 1e3, syn["years"]["1987"]["dmax_rmse_plain_m"] * 1e3, syn["years"]["1987"]["dmax_rmse_corrected_m"] * 1e3,
        ", ".join("%s %+.3f" % kv for kv in node_summary["amr_corr_change_corrected_minus_plain_by_sea_median"].items()),
        "(%s against %s)" % (ranges(high_years), ranges(node_summary["low_node_years"])), fmt_sea(nsm["mf_node_ratio_tide"]), fmt_sea(nsm["mf_node_ratio_tide_utide_plain"]),
        fmt_sea(nsm["mf_node_ratio_v3_resid"]), fmt_sea(node_summary["v3_retention_by_sea_median"]), node_summary["closer_to_corrected"][0], node_summary["closer_to_corrected"][1],
        node_summary["discriminating_closer_to_corrected"][0], node_summary["discriminating_closer_to_corrected"][1], v3_sentence, A.prev_npz,
        eng_max["prev_file"] if eng_max["prev_file"] is not None else float("nan"))
    nzl = lag_summary["stations_nonzero_first_difference"]
    rep = [d_ for d_ in nzl if d_["lag_2014_rawtide_d"] == d_["lag_first_difference_d"]]; nrep = [d_ for d_ in nzl if d_["lag_2014_rawtide_d"] != d_["lag_first_difference_d"]]

    def by_sea_ids(lst):
        g_ = {}
        for d_ in lst: g_.setdefault(d_["sea"], []).append(d_["station_index"])
        return "; ".join("%s %d: %s" % (s_, len(v), ranges(v)) for s_, v in g_.items()) or "none"

    gap = M["v3_corr_first_difference_peak"] - M["v3_corr_first_difference_lag0"]
    ix_rep = np.isin(s_idx, [d_["station_index"] for d_ in rep]); ix_nrep = np.isin(s_idx, [d_["station_index"] for d_ in nrep])
    lag_summary.update({"n_not_reproduced_by_raw_2014_tide": len(nrep),
                        "peak_minus_lag0_median_reproduced": round(float(np.median(gap[ix_rep])), 4) if ix_rep.any() else None,
                        "peak_minus_lag0_median_not_reproduced": round(float(np.median(gap[ix_nrep])), 4) if ix_nrep.any() else None})
    txt = ["Lag test, corr(tide_dmax[t], resid[t + L]) with resid = twl_dmax - surge_dmax and L in days: %d of %d stations peak at a nonzero lag in first differences." % (len(nzl), ns)]
    if rep:
        txt.append("At %d of them (%s) the raw 2014 GTSM v1 tide shows the same lag against the 2014 v3 residual, so there the lag reflects spring-neap timing differences "
                   "between the v1 tide and the v3 reanalysis, not a time-base error (the daily maxima are exact UTC days and the time-base tests pass)." % (len(rep), by_sea_ids(rep)))
    if nrep:
        txt.append("At the other %d (%s) the raw 2014 tide peaks at a different lag; there the gain of the peak over lag 0 has a median of %.3f (%s where reproduced) and the "
                   "annual-anomaly correlation a median of %.2f." % (len(nrep), by_sea_ids(nrep), lag_summary["peak_minus_lag0_median_not_reproduced"],
                                                                     "%.3f" % lag_summary["peak_minus_lag0_median_reproduced"] if rep else "none",
                                                                     float(np.median(M["v3_corr_1980_2024_annual_means_removed"][ix_nrep]))))
    txt.append("The median over stations peaks at lag 0 (first differences %.3f at 0, %.3f at +1). Do not use v3 phase agreement as validation where v3_timing_flag is set." % (
        lag_summary["median_corr_by_lag"]["first_difference"]["0"], lag_summary["median_corr_by_lag"]["first_difference"]["1"]))
    notes["lag_test"] = " ".join(txt)
    bsm = bound_summary["by_sea_median"]
    inf_yes = [art[s_] for s_, v in inf_share.items() if v >= 0.5]; inf_no = [art[s_] for s_, v in inf_share.items() if v < 0.5]
    notes["upper_bound"] = (
        "The bound twl_dmax <= tide_dmax + surge_dmax + 0.02 m holds on a median %.3f of 2014 days with the predicted tide, but it also holds with the tide replaced by its mean "
        "level only (median by sea: %s) and with the tide shifted by 7 days (%s). It can detect a wrong tide only where both controls fail on more than 5 percent of days "
        "(v3_bound_informative: %s), so it tests the tide mainly in %s%s; the correlation tests are the informative consistency check. The 2014 pass also relies on the mean "
        "level inside the v1 tide (coef_mean median %.1f cm): with a zero-mean tide the median share is %.2f (%s).") % (
        bound_summary["median_all"]["v3_share_bound_2014"], fmt_sea(bsm["v3_share_bound_2014_mean_level_only"]), fmt_sea(bsm["v3_share_bound_2014_shift7d"]),
        ", ".join("%s %s" % kv for kv in bound_summary["informative_by_sea"].items()), join_words(inf_yes, "and") or "none of the seas",
        (" and not in %s" % join_words(inf_no, "or")) if inf_no else "", float(np.median(cm)) * 100, bound_summary["median_all"]["v3_share_bound_2014_zero_mean_tide"],
        fmt_sea(bsm["v3_share_bound_2014_zero_mean_tide"]))
    ls = level_summary
    notes["level_adjusted_bound"] = (
        "v3_share_bound_1980_2024_level_adjusted raises the tide by each year's median of twl_dmax - surge_dmax - tide_dmax relative to 2014, the same offsets it is then tested "
        "against, so it is a diagnostic conditional on the v3 annual level (partly circular): it shows that the day-to-day spread is consistent, not that the absolute level is "
        "(median %.4f, min %.4f). Independent check without the tide: the annual mean of twl_dmax on days with surge_dmax at or below the within-year 25th percentile rises "
        "%.2f mm/yr (median; offset trend %.2f mm/yr; difference median %.2f, range %.2f to %.2f mm/yr; annual correlation with the offsets median %.2f). With the tide raised "
        "by that proxy's linear trend relative to 2014, the bound holds on a median %.4f of days (min %.4f).") % (
        ls["v3_share_bound_1980_2024_level_adjusted"]["median"], ls["v3_share_bound_1980_2024_level_adjusted"]["min"], ls["v3_level_proxy_trend_mm_per_yr"]["median"],
        ls["v3_level_trend_mm_per_yr"]["median"], ls["v3_level_trend_proxy_minus_offset_mm_per_yr"]["median"], ls["v3_level_trend_proxy_minus_offset_mm_per_yr"]["min"],
        ls["v3_level_trend_proxy_minus_offset_mm_per_yr"]["max"], ls["v3_level_proxy_annual_corr"]["median"], ls["v3_share_bound_1980_2024_level_adjusted_proxy_trend"]["median"],
        ls["v3_share_bound_1980_2024_level_adjusted_proxy_trend"]["min"])
    notes["mean_level_usage"] = (
        "tide_dmax contains the constant 2014 mean level of the GTSM v1 tide product (coef_mean median %.1f cm, range %.1f to %.1f cm; see sources.tide_variable_attributes), "
        "while the v3 total water level carries a time-varying mean sea level (offset trend median %.2f mm/yr). For a compound total water level use twl_dmax directly, or "
        "tide_dmax - coef_mean + surge_dmax + v3_level_offset_annual_m[year] (per-station annual median of twl_dmax - surge_dmax - (tide_dmax - coef_mean), stored in this file "
        "with level_years). Never use a zero-mean tide plus surge alone: it omits that level term, whose median over stations is %+.1f cm in 1980, %+.1f cm in 2014 and "
        "%+.1f cm in 2024.") % (
        float(np.median(cm)) * 100, float(cm.min()) * 100, float(cm.max()) * 100, ls["v3_level_trend_mm_per_yr"]["median"], v3_by_year[1980]["level_offset_zero_mean_tide_median_m"] * 100,
        v3_by_year[2014]["level_offset_zero_mean_tide_median_m"] * 100, v3_by_year[2024]["level_offset_zero_mean_tide_median_m"] * 100)
    dis = ["%d stations have an annual-anomaly correlation below %.1f (v3_disagreement_flag)." % (int(flag.sum()), CORR_FLAG)]
    gd, gt, gu = groups.get("daily-max definition, low tide-to-surge ratio"), groups.get("tidal residual in v3 surge"), groups.get("unexplained")
    if gd:
        q = gd["medians"]
        dis.append("Reason 'daily-max definition, low tide-to-surge ratio' (%d: %s; %.2f to %.2f E, %.2f to %.2f N): tide std %.1f cm against surge day-to-day std %.1f cm (ratio %.2f), "
                   "no tidal signal in the surge (slope %.2f, MSf amplitude ratio %.2f); correlation %.2f on calm days and %.2f on low-surge days against %.2f on all days; the raw "
                   "2014 v1 tide correlates like the prediction (%.2f against %.2f in 2014)." % (
                       gd["n"], ", ".join("%s %d" % kv for kv in gd["by_sea"].items()), gd["lon_range"][0], gd["lon_range"][1], gd["lat_range"][0], gd["lat_range"][1],
                       q["tide_std_2014_m"] * 100, q["surge_day_to_day_std_m"] * 100, q["tide_to_surge_ratio"], q["surge_on_tide_slope"], q["msf_amp_ratio_surge_to_tide"],
                       q["v3_corr_calm_days"], q["v3_corr_low_surge_days"], q["v3_corr_1980_2024_annual_means_removed"], q["v3_corr_2014_rawtide"], q["v3_corr_2014"]))
    if gt:
        q = gt["medians"]; same = (~flag) & np.isin(s_sea, list(gt["by_sea"]))
        dis.append("Reason 'tidal residual in v3 surge' (%d: %s): the v3 surge carries tidal signal (slope %.2f; %.2f at the unflagged stations of the same seas) and "
                   "twl_dmax - surge_dmax keeps %.2f of the tide's MSf amplitude, lagged %.1f d; the tide std there is only %.1f mm." % (
                       gt["n"], ", ".join("%s %d" % kv for kv in gt["by_sea"].items()), q["surge_on_tide_slope"], float(np.median(M["surge_on_tide_slope"][same])) if same.any() else float("nan"),
                       q["msf_amp_ratio_resid_to_tide"], q["msf_lag_resid_days"], q["tide_std_2014_m"] * 1000))
    if gu: dis.append("Reason 'unexplained': %d stations (%s)." % (gu["n"], ranges(gu["stations"])))
    dis.append("Neither reason is an error in the harmonic prediction. The reason attributes the low correlation at flagged stations only and does not predict it "
               "(a tide-to-surge ratio below 1 also occurs at %d unflagged stations)." % dis_summary["n_unflagged_ratio_below_1"])
    notes["v3_disagreement"] = " ".join(dis)
    dc = mod_summary["dominant_count"]
    mod_txt = ("The daily maximum tide is modulated mainly at MSf (14.77 d, spring-neap) at %d stations, at Mf (13.66 d, K1 and O1 beat) at %d%s and at Mm (27.55 d) at %d; "
               "twl_dmax - surge_dmax has the same dominant period at %d of %d stations, so the pattern is physical and spring-neap modulation does not dominate everywhere.") % (
        dc["MSf"], dc["Mf"], " (%s)" % ", ".join("%s %d" % (s_, v["Mf"]) for s_, v in mod_summary["non_MSf_by_sea"].items() if v["Mf"]) if dc["Mf"] else "", dc["Mm"],
        mod_summary["agree_tide_resid"], ns)
    if g_ae.any():
        gq = mod_summary["aegean_Mf_group"]
        mod_txt += (" The Mf group in the Aegean (%d stations, %.2f to %.2f E, %.2f to %.2f N) is diurnal-dominant: form factor %.2f to %.2f, K1 %.1f cm, O1 %.1f cm, "
                    "M2 %.1f cm (medians).") % (gq["n"], gq["lon_range"][0], gq["lon_range"][1], gq["lat_range"][0], gq["lat_range"][1], gq["form_factor_range"][0],
                                                gq["form_factor_range"][1], gq["M2_K1_O1_median_m"][1] * 100, gq["M2_K1_O1_median_m"][2] * 100, gq["M2_K1_O1_median_m"][0] * 100)
    notes["long_period_modulation"] = mod_txt
    notes["per_year_correlation"] = corr_year_sentence
    notes["bound_by_year"] = bound_year_sentence
    if "Marmara" in isea:
        ii = isea["Marmara"]
        notes["marmara"] = ("GTSM tides in the Sea of Marmara are tiny (2014 std %.1f to %.1f mm, M2 %.1f to %.1f mm): explained variance median %.2f (min %.2f) although the "
                            "10-minute RMSE is at most %.1f mm, and the 2014 correlation with twl_dmax - surge_dmax has median %.2f (min %.2f). Treat Marmara tide contributions "
                            "as negligible rather than well determined.") % (
            M["tide_std_2014_m"][ii].min() * 1e3, M["tide_std_2014_m"][ii].max() * 1e3, hA[ii, 0].min() * 1e3, hA[ii, 0].max() * 1e3, np.median(M["insample_expl_var"][ii]),
            M["insample_expl_var"][ii].min(), M["insample_rmse_10min_m"][ii].max() * 1e3, np.median(M["v3_corr_2014"][ii]), M["v3_corr_2014"][ii].min())
    notes["sampling"] = ("Fits use %s samples (requested %s). For this pipeline the auto rule gives %s: projected %.1f min with 10-minute fits against %.1f min with hourly fits; "
                         "hourly fits are %s to 10-minute fits (amplitudes within %.3f mm, phases within %.3f deg where A >= 5 mm, station %d)%s.") % (
        choice, A.sampling, auto_choice, proj["10min"]["wall_min"], proj["hourly"]["wall_min"], "equivalent" if equiv else "not equivalent", float(dA.max()) * 1e3,
        float(dg[big].max()) if big.any() else 0.0, sel[jt], "; 10-minute samples were kept so that the coefficients equal those of the reviewed run" if choice != auto_choice else "")
    notes["corrections_to_previous_report"] = [
        "The per-year median correlation in the reviewed run lies between 0.67 (1987) and 0.76 (2013), not between 0.68 and 0.75. This run: " + corr_year_sentence,
        "In the reviewed run the median unadjusted bound share rounds to 1.00 through 2018 (0.97 in 2019), not only through 2016. This run: " + bound_year_sentence,
        "Trial outputs did not go only to the scratch folder: the first trial (started 20:20:17) wrote cache/gtsm_tide_10min_2014_mouth_stations.npz into the project cache at "
        "20:20:48. That file holds all 379 stations and passed every check; the reviewed run and this run reuse it. From r2 on, trial runs write every output to the scratch folder.",
        "The log-format fix after the crashed trial of 20:18:46 was made without a _prev copy, and that crash left no traceback in the log. From r2 on, failures in main() are "
        "logged with the traceback; code/_prev/68_tide_harmonics_pre_reviewfix_2026-09-10.py is the pre-edit copy of this revision.",
        "The earlier advice to subtract coef_mean for a zero-mean tide is replaced by notes.mean_level_usage.",
        "The earlier statement that the 2014 bound pass supports the tide holds only where v3_bound_informative is 1 (notes.upper_bound)."]
    for k, v in notes.items():
        log("note %s: %s" % (k, v if isinstance(v, str) else " | ".join(v)))
    log("skill summary (median, min, max): %s" % json.dumps(summary))
    log("by sea (medians): %s" % json.dumps(by_sea))
    log("worst stations: %s" % json.dumps(worst_lists))
    log("v3 lag test: %s" % json.dumps(lag_summary))
    log("v3 bound controls: %s" % json.dumps(bound_summary))
    log("v3 level: %s" % json.dumps(level_summary))
    log("v3 node-cycle test: %s" % json.dumps(node_summary))
    log("v3 disagreement: %s" % json.dumps(dis_summary))
    log("long-period modulation: %s" % json.dumps(mod_summary))
    log("v3 plain-tide reference (medians): %s" % json.dumps(plain_ref))
    log("v3 by year (medians over stations): %s" % json.dumps(v3_by_year))

    # 9. outputs
    out_npz = fresh(out_cache + "/gtsm_tide_dmax_1980_2024.npz"); out_json = fresh(out_npz[:-4] + "_meta.json")
    out_csv = fresh(out_tables + "/tide_harmonics_skill_2014.csv")
    method = {"model": "utide %s solve; prediction with a vectorized form of utide.reconstruct" % utide.__version__,
              "fit_record": "2014-01-01T00:00 to 2014-12-31T23:50 UTC, GTSM v1 tide (historical)", "solve_options": dict(OPTS),
              "nodal": "UTide exact-time nodal and satellite corrections; MF and MM additionally multiplied by f exp(i u) / <f exp(i u)>_2014 (UTide has none for SSA MSM MM MSF MF)",
              "lp_nodal_formulas": "MF f = 1.0429 + 0.4135 cos N - 0.004 cos 2N, u = -23.74 sin N + 2.68 sin 2N - 0.38 sin 3N (deg); MM f = 1 - 0.130 cos N, u = 0; N = longitude of the lunar ascending node from UTide ut_astron; <.>_2014 = mean over the fit samples",
              "latitude": "station latitude", "time_base": "np.datetime64 UTC passed to UTide (days since 0000-12-31 internally)",
              "sampling": choice, "fit_samples": int(T[::step].size),
              "prediction": "10-minute steps 1980-01-01T00:00 to 2024-12-31T23:50: h = mean + Re sum A F exp(i (2 pi (U + V) - g)); V from UTide FUV at the exact times, F and U from UTide FUV at 00:00 UTC day nodes, linear in time; chunks of %d stations" % CHUNK,
              "tide_dmax": "MF/MM nodally corrected daily maximum (the UTide-only series is the reviewed file, reproduced as a check)",
              "daily_max": "maximum of the 144 10-minute values of each UTC calendar day", "units": "m, float32",
              "station_rule": "GTSM stations within %.0f km of a sea-like outlet (non-endorheic, nearest GTSM station within 50 km) of outlets_daily_merra2_v1d3.npz" % A.radius_km,
              "sea_rule": "Black Sea if lat >= 41.12, or lat >= 40.85 and lon >= 30.0; else Marmara if 40.0 <= lat < 41.12, 26.3 <= lon < 30.0 and lat < 40.04 + 0.81 (lon - 26.18); else Aegean if lon < 28.3; else Mediterranean",
              "out_of_sample": "fit January to June (predict July to December) and July to December (predict January to June), each with constit auto and the same Rayleigh criterion on its own length",
              "out_of_sample_infer": "as out_of_sample, with P1 inferred from K1 (amplitude ratio 0.331) and K2 from S2 (0.272), phase offsets 0, in both halves",
              "v3_resid": "resid = twl_dmax - surge_dmax (v3 reanalysis); all v3 diagnostics use the corrected tide_dmax",
              "v3_bound": "share of days with twl_dmax <= tide_dmax + surge_dmax + %.2f m; 2014 controls: mean level only (coef_mean), tide shifted by 7 days (larger share of the two directions), zero-mean tide; informative where both mean-level-only and shifted shares are <= %.2f" % (MARGIN, BOUND_INFORMATIVE),
              "v3_level": "offset = resid - tide_dmax, annual median per station; level_adjusted bound uses the station's own annual offsets relative to 2014 (conditional on the v3 annual level); proxy = annual mean of twl_dmax on days with surge_dmax <= within-year 25th percentile; level_adjusted_proxy_trend bound raises the tide by the proxy's linear trend times (year - 2014); v3_level_offset_annual_m = annual median of resid - (tide_dmax - coef_mean)",
              "v3_lag": lag_summary["convention"] + "; lags -3 to +3; variants raw, annual means removed, first differences (1980 to 2024) and 2014 with the raw v1 tide and with the prediction",
              "v3_disagreement": dis_summary["rule"] + "; tide_to_surge_ratio = 2014 10-minute tide std / std of the day-to-day change of surge_dmax; calm days: day-to-day surge change to both neighbours <= station median; low-surge days: annual-anomaly surge <= 33rd percentile; slope and MSf quantities on annual anomalies; msf_lag_resid_days positive when resid is later",
              "long_period_modulation": "joint least squares on annual-anomaly daily maxima at MSf 14.765294 d, Mf 13.660791 d, Mm 27.55455 d; dominant = largest amplitude; peak period = periodogram maximum between 10 and 35 days (4 times zero padding); form_factor = (K1 + O1) / (M2 + S2)",
              "high_node_years": lp_summary["high_node_years_rule"],
              "v3_node_cycle_test": "Mf-band (13.660791 d) amplitude from joint least squares (MSf, Mf, Mm) on annual-anomaly daily maxima restricted to high-node years (annual mean cos N >= 0.5) and to low-node years (<= -0.5); ratio high over low for tide_dmax, tide_dmax_utide_plain and resid; discriminating where v3 keeps 0.7 to 1.3 of the low-node amplitude and the two tide ratios differ by at least 0.2"}
    meta = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "script": "code/68_tide_harmonics.py", "revision": "r2 (review fixes, 10 Sep 2026)", "trial_limit": A.limit, "trial_stations": A.stations,
            "method": method, "notes": notes, "constituents_full_year": names_full, "constituents_h1": names_h1, "constituents_h2": names_h2,
            "time_checks": checks, "time_base_tests": tb, "nodal_factor_tests": nod, "engine_test": engine_test, "lp_synthetic_test": syn, "sampling_test": sampling_test,
            "constituent_sensitivity": sens, "constituent_decision": const_decision, "station_check": station_check, "n_stations": ns,
            "lp_nodal_correction": lp_summary, "prediction_checks": {"max_abs_m": eng_max, "prev_file": prev_check, "check_year": CHECK_YEAR},
            "v3_plain_tide_reference": plain_ref, "v3_lag_test": lag_summary, "v3_bound_controls": bound_summary, "v3_level": level_summary, "v3_node_cycle_test": node_summary, "v3_disagreement": dis_summary,
            "long_period_modulation": mod_summary, "v3_by_year": v3_by_year, "skill_summary": summary, "by_sea": by_sea, "worst_stations": worst_lists,
            "runtime_min": {"fits": round(t_loop / 60, 2), "prediction": round(t_pred / 60, 2), "total_to_outputs": round((time.time() - t_run) / 60, 2)},
            "workers": {"fits": nw, "prediction": nw2},
            "sources": {"tide_zips": [TIDE_ZIP % m_ for m_ in range(1, 13)], "tide_extract": ext_used, "outlets": OUTLETS, "v3_cache": cache67, "twl_coordinates": TWL_ZIP_1980,
                        "reviewed_prediction": A.prev_npz, "tide_variable_attributes": tide_attrs},
            "outputs": {"npz": out_npz, "meta_json": out_json, "skill_csv": out_csv, "log": LOG}}
    np.savez_compressed(out_npz, station_index=s_idx.astype(np.int32), lon=s_lon.astype(np.float32), lat=s_lat.astype(np.float32), sea=s_sea,
                        dates=dates, tide_dmax=td.astype(np.float32), tide_dmax_utide_plain=tide_plain.astype(np.float32), harm_names=np.array(HARM), harm_amp=hA.astype(np.float32), harm_phase=hG.astype(np.float32),
                        coef_names=np.array(names_full), coef_amp=cA_all.astype(np.float32), coef_phase=cG_all.astype(np.float32), coef_mean=cm.astype(np.float32),
                        lp_corr_names=np.array(LP_CORR), lp_eff_2014=np.array([eff[n] for n in LP_CORR]), level_years=uy.astype(np.int16),
                        v3_level_offset_annual_m=lvl_y.astype(np.float32), meta=json.dumps(meta, ensure_ascii=False))
    with open(out_json, "w", encoding="utf-8") as f: json.dump(meta, f, indent=1, ensure_ascii=False)
    cols = (["station_index", "lon", "lat", "sea", "tide_std_2014_m", "tide_range_2014_m", "mean_2014_m", "n_const"] + sum([[n + "_amp_m", n + "_phase_deg"] for n in HARM], []) +
            ["form_factor", "insample_rmse_10min_m", "insample_expl_var", "insample_dmax_rmse_m", "insample_dmax_bias_m", "insample_dmax_rmse_lpcorr_m", "insample_dmax_bias_lpcorr_m",
             "oos_h1_to_h2_dmax_rmse_m", "oos_h2_to_h1_dmax_rmse_m", "oos_dmax_rmse_m", "oos_h1_to_h2_rmse_10min_m", "oos_h2_to_h1_rmse_10min_m", "n_const_h1", "n_const_h2",
             "oos_infer_h1_to_h2_dmax_rmse_m", "oos_infer_h2_to_h1_dmax_rmse_m", "oos_infer_dmax_rmse_m",
             "pred2014_vs_insample_maxabs_m", "engine_vs_utide_check_year_dmax_maxabs_m", "engine_plain_vs_prev_file_maxabs_m",
             "lp_MF_amp_m", "lp_MM_amp_m", "lp_nodal_corr_dmax_maxabs_m", "lp_nodal_corr_dmax_rms_high_node_m", "lp_nodal_corr_dmax_maxabs_2014_m",
             "v3_corr_1980_2024", "v3_corr_2014", "v3_corr_2014_rawtide", "v3_corr_1980_2024_annual_means_removed", "v3_corr_1980_2024_annual_means_removed_utide_plain",
             "v3_share_bound_1980_2024", "v3_share_bound_2014", "v3_share_bound_2014_rawtide", "v3_share_bound_2014_mean_level_only", "v3_share_bound_2014_shift7d",
             "v3_share_bound_2014_zero_mean_tide", "v3_bound_informative", "v3_offset_median_1980_2024_m", "v3_offset_median_2014_m", "v3_offset_median_2014_zero_mean_tide_m",
             "v3_level_trend_mm_per_yr", "v3_level_proxy_trend_mm_per_yr", "v3_level_trend_proxy_minus_offset_mm_per_yr", "v3_level_proxy_annual_corr",
             "v3_share_bound_1980_2024_level_adjusted", "v3_share_bound_1980_2024_level_adjusted_proxy_trend",
             "v3_peak_lag_raw_d", "v3_peak_lag_annual_means_removed_d", "v3_peak_lag_first_difference_d", "v3_peak_lag_2014_rawtide_d", "v3_peak_lag_2014_predicted_d",
             "v3_corr_first_difference_lag0", "v3_corr_first_difference_peak", "v3_timing_flag",
             "tide_to_surge_ratio", "surge_day_to_day_std_m", "surge_on_tide_slope", "v3_corr_calm_days", "v3_calm_day_share", "v3_corr_low_surge_days",
             "msf_amp_ratio_surge_to_tide", "msf_amp_ratio_resid_to_tide", "msf_lag_resid_days", "v3_disagreement_flag", "v3_disagreement_reason",
             "dmax_mod_MSf_amp_m", "dmax_mod_Mf_amp_m", "dmax_mod_Mm_amp_m", "dmax_mod_dominant", "dmax_mod_peak_period_d", "v3_resid_mod_dominant", "v3_resid_mod_peak_period_d",
             "mf_node_ratio_tide", "mf_node_ratio_tide_utide_plain", "mf_node_ratio_v3_resid", "mf_band_amp_low_node_tide_m", "mf_band_amp_low_node_v3_resid_m",
             "mf_node_v3_closer_to_corrected"])
    int_cols = {"n_const", "n_const_h1", "n_const_h2", "v3_bound_informative", "v3_disagreement_flag", "mf_node_v3_closer_to_corrected"} | {c_ for c_ in cols if c_.startswith("v3_peak_lag_")}
    sci_cols = {"pred2014_vs_insample_maxabs_m", "engine_vs_utide_check_year_dmax_maxabs_m", "engine_plain_vs_prev_file_maxabs_m"}
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(cols)
        for i in range(ns):
            m = metrics[i]; row = [int(s_idx[i]), "%.3f" % s_lon[i], "%.3f" % s_lat[i], s_sea[i]]
            for c_ in cols[4:]:
                if c_.endswith("_amp_m") and c_[:-6] in HARM: row.append("%.5f" % hA[i, HARM.index(c_[:-6])])
                elif c_.endswith("_phase_deg") and c_[:-10] in HARM: row.append("%.2f" % hG[i, HARM.index(c_[:-10])])
                elif c_ in int_cols: row.append(int(m[c_]))
                elif isinstance(m[c_], str): row.append(m[c_])
                elif not np.isfinite(m[c_]): row.append("")
                else: row.append(("%.3e" if c_ in sci_cols else "%.6f") % m[c_])
            w.writerow(row)
    log("wrote %s, %s, %s" % (out_npz, out_json, out_csv))
    log("=== done: %s (%d days x %d stations, %s samples, %d constituents, MF/MM nodally corrected, %.1f min)" % (
        out_npz, dates.size, ns, choice, len(names_full), (time.time() - t_run) / 60))


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except BaseException:
        log("=== failed: unhandled exception in main(), traceback follows\n" + traceback.format_exc().rstrip())
        raise
