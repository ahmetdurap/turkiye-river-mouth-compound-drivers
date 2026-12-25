"""common_events.py  Shared helpers of the events module of p2lib (this study, compound flood drivers at the river mouths of Türkiye).

Purpose
  The small set of definitions that events.py shares with its callers without importing the modules built in parallel (inference,
  marginals_copulas, jrp, runner): the event constants, the calendar attribute contract that events.py reads (a copy of the script 75
  Calendar), the resampled calendar of a bootstrap replicate, and the normalised chain options read from a run configuration.

Spec sections implemented
  2.2 of the code design (water years, windows, Calendar with yi, start, length, pos, didx and lut); 3.6 and 4.1 (constants);
  4.3 (the water-year bootstrap index as in script 75, needed by events.extremal_index); 4.8 (the configuration fields the event chain
  reads: p, q_threshold, lag_lo, lag_hi, r_H, q_decluster, joint_count, adjustment).

Inputs
  None from disk.

Outputs
  None; definitions only.

Usage
  from p2lib.common_events import Calendar, resampled_calendar, chain_options, LAG_LO, LAG_HI
  cal = Calendar(water_year[w], month[w], day[w])        # arrays already restricted to the window's days (design 2.2)
  idx, ys = cal.boot_index(rng); cal_b = resampled_calendar(cal, idx, ys)

Copied code (source never edited): Calendar (with n1_index, n3_index, boot_index) from code/75_p2_compute_trial.py v2. The runner's
Calendar of inference.py carries the same attributes (design section 4); events.py only reads the attributes named in CALENDAR_ATTRS,
so either object serves.

Created 11 September 2026 (P2 code build, module events).
Revised 11 September 2026 (review fix; copy before the edit in code/_prev/p2lib_common_events_pre_reviewfix_2026-09-11.py):
ChainOptions asserts lag_lo <= 0 <= lag_hi, because the window maxima kernel of events.py is valid only for windows containing 0.
"""
from dataclasses import dataclass

import numpy as np

# ------------------------------------------------------------------------------------------------ constants (spec 3.6, 4.1, 4.2)
LAG_LO, LAG_HI = -3, 10                 # lag window (3.6, 4.1), lag = day of Q minus day of H
P_DEP = 0.95                            # primary dependence threshold (4.1)
R_H = 3                                 # runs declustering of H (4.1, D17)
HALF_PIT = 15                           # +-15 d day-of-year pool (4.1)
US_CHI = np.array([0.90, 0.95, 0.98])   # chi and chi-bar levels (4.2 item 5)
Q_EPS = 0.01                            # x = log(Q + Q_EPS Q_mean) (4.1)
EFOLD_LO, EFOLD_HI = 3, 10              # bounds of the e-folding run length (4.1 sensitivity S23)
CUM_LEAP = np.array([0, 31, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335], np.int64)   # leap-calendar day-of-year offsets
FEB29 = 59                              # leap-calendar day-of-year index of 29 February (design 2.2)

CALENDAR_ATTRS = ("nd", "ny", "yi", "start", "length", "didx", "month")   # what events.py reads from a calendar object


# ------------------------------------------------------------------------------------------------ calendar (copied from script 75)
class Calendar:
    """Window calendar: water years (1 September), day of the water year, leap-calendar day-of-year index (29 February = 59).
    Copied from code/75_p2_compute_trial.py v2 (class Calendar); design section 2.2. Build it on the window's contiguous days only.

    Attributes: wy (water year per day), month, day, nd, years, ny, yi (water-year index 0..ny-1 per day), didx (0..365), start
    (first day of each water year), length, pos (day within the water year), lut (ny x 366 day index, -1 where absent)."""

    def __init__(self, water_year, month, day):
        self.wy = np.asarray(water_year, np.int64)
        self.month = np.asarray(month, np.int64)
        self.day = np.asarray(day, np.int64)
        self.nd = self.wy.size
        self.years = np.unique(self.wy)
        self.ny = self.years.size
        self.yi = np.searchsorted(self.years, self.wy)
        assert np.all(np.diff(self.yi) >= 0), "water years must be contiguous and ascending"
        self.didx = CUM_LEAP[self.month - 1] + self.day - 1
        self.start = np.searchsorted(self.yi, np.arange(self.ny))
        self.length = np.diff(np.r_[self.start, self.nd])
        self.pos = np.arange(self.nd) - self.start[self.yi]
        self.lut = -np.ones((self.ny, 366), np.int64)
        self.lut[self.yi, self.didx] = np.arange(self.nd)

    def n1_index(self, rng):
        """N1 (spec 4.3): random derangement of the water years of H; 29 February copied from 28 February where the source lacks it,
        a source 29 February without a target is dropped. Copied from script 75."""
        while True:
            perm = rng.permutation(self.ny)
            if not np.any(perm == np.arange(self.ny)):
                break
        src = perm[self.yi]
        idx = self.lut[src, self.didx]
        miss = idx < 0
        if miss.any():
            idx[miss] = self.lut[src[miss], FEB29 - 1]
        return idx

    def n3_index(self, rng):
        """N3 (spec 4.3): one shift s drawn uniformly from the integers of [-45, -15] and [15, 45], circular within each water year.
        Copied from script 75."""
        s = int(rng.choice(np.r_[np.arange(-45, -14), np.arange(15, 46)]))
        return self.start[self.yi] + np.mod(self.pos - s, self.length[self.yi]), s

    def boot_index(self, rng):
        """Water-year bootstrap (spec 4.2, 4.3): all water years drawn with replacement and concatenated; returns (day index, years).
        Copied from script 75."""
        ys = rng.integers(0, self.ny, self.ny)
        return np.concatenate([np.arange(self.start[y], self.start[y] + self.length[y]) for y in ys]), ys


@dataclass(frozen=True)
class SimpleCalendar:
    """The calendar of a resampled replicate: the attributes of CALENDAR_ATTRS over the replicate's days (position-indexed water
    years for a bootstrap replicate) plus the drawn source years. Frozen; arrays are not copied."""
    nd: int
    ny: int
    yi: np.ndarray
    start: np.ndarray
    length: np.ndarray
    didx: np.ndarray
    month: np.ndarray
    years_drawn: np.ndarray


def resampled_calendar(cal, idx, ys=None):
    """Calendar of a bootstrap replicate built from the day index of cal.boot_index (design 2.2, 4.3): the drawn years become water
    years 0..ny-1 in draw order (the annual counts of a replicate are per drawn year position), didx and month follow the days.
    For N1 and N3 replicates the calendar is unchanged (H is permuted on the same days) and this function is not needed."""
    idx = np.asarray(idx, np.int64)
    if ys is None:
        # recover the year boundaries from the source day index: a new year starts where the source day is a water-year start
        starts = np.flatnonzero(np.isin(idx, cal.start))
        ys = cal.yi[idx[starts]]
    ys = np.asarray(ys, np.int64)
    length = cal.length[ys]
    assert length.sum() == idx.size, "boot index length must equal the summed lengths of the drawn years"
    start = np.r_[0, np.cumsum(length)[:-1]]
    yi = np.repeat(np.arange(ys.size), length)
    return SimpleCalendar(nd=idx.size, ny=ys.size, yi=yi, start=start, length=length, didx=np.asarray(cal.didx)[idx],
                          month=np.asarray(cal.month)[idx], years_drawn=ys)


# ------------------------------------------------------------------------------------------------ chain options (spec 4.8 fields)
_DECLUSTER = {"intervals": "intervals", "runs": "runs", "efolding": "efolding", "e-folding": "efolding", "efold": "efolding"}
_THRESHOLD = {"fixed": "fixed", "time_varying": "time_varying", "time-varying": "time_varying", "timevarying": "time_varying",
              "tv": "time_varying"}
_COUNT = {"nj": "NJ", "n_j": "NJ", "nsh": "NSH", "n_sh": "NSH"}
_ADJUST = {"pit": "pit", "zscore": "zscore", "z-score": "zscore", "z_score": "zscore", "z": "zscore"}


@dataclass(frozen=True)
class ChainOptions:
    """The configuration fields the event chain reads (design section 7 RunConfig; defaults = the primary configuration S00):
    p (dependence threshold), lag_lo and lag_hi (window; must contain 0, lo <= 0 <= hi, as every spec window does), r_H (runs
    declustering of H), q_decluster (intervals | runs | efolding), q_threshold (fixed | time_varying, S17), joint_count (NJ | NSH,
    S24), adjustment (pit | zscore, S25), half_window (PIT pool), us_chi (chi levels), r_Q_runs (run length when q_decluster == runs)."""
    p: float = P_DEP
    lag_lo: int = LAG_LO
    lag_hi: int = LAG_HI
    r_H: int = R_H
    q_decluster: str = "intervals"
    q_threshold: str = "fixed"
    joint_count: str = "NJ"
    adjustment: str = "pit"
    half_window: int = HALF_PIT
    us_chi: tuple = (0.90, 0.95, 0.98)
    r_Q_runs: int = R_H

    def __post_init__(self):
        assert 0.0 < self.p < 1.0, "p must lie in (0, 1)"
        assert self.lag_lo <= self.lag_hi, "lag window must be ordered"
        assert self.lag_lo <= 0 <= self.lag_hi, ("lag window must contain lag 0 (lo <= 0 <= hi): the window maxima kernel of events.py "
                                                 "is valid only there, and every spec window contains 0")
        assert self.r_H >= 1 and self.r_Q_runs >= 1 and self.half_window >= 0
        assert self.q_decluster in ("intervals", "runs", "efolding"), self.q_decluster
        assert self.q_threshold in ("fixed", "time_varying"), self.q_threshold
        assert self.joint_count in ("NJ", "NSH"), self.joint_count
        assert self.adjustment in ("pit", "zscore"), self.adjustment


def _get(cfg, name, default):
    if isinstance(cfg, dict):
        return cfg.get(name, default)
    return getattr(cfg, name, default)


def chain_options(cfg=None):
    """Normalise a run configuration (None = primary; a ChainOptions; a dict; or any object with the fields, such as the runner's
    RunConfig) into ChainOptions. Unknown fields are ignored; spellings of the string fields are normalised (see the tables above)."""
    if cfg is None:
        return ChainOptions()
    if isinstance(cfg, ChainOptions):
        return cfg
    d = ChainOptions()
    dec = str(_get(cfg, "q_decluster", d.q_decluster)).strip().lower()
    thr = str(_get(cfg, "q_threshold", d.q_threshold)).strip().lower()
    cnt = str(_get(cfg, "joint_count", d.joint_count)).strip().lower()
    adj = str(_get(cfg, "adjustment", d.adjustment)).strip().lower()
    return ChainOptions(p=float(_get(cfg, "p", d.p)), lag_lo=int(_get(cfg, "lag_lo", d.lag_lo)), lag_hi=int(_get(cfg, "lag_hi", d.lag_hi)),
                        r_H=int(_get(cfg, "r_H", d.r_H)), q_decluster=_DECLUSTER.get(dec, dec), q_threshold=_THRESHOLD.get(thr, thr),
                        joint_count=_COUNT.get(cnt, cnt.upper()), adjustment=_ADJUST.get(adj, adj),
                        half_window=int(_get(cfg, "half_window", d.half_window)),
                        us_chi=tuple(float(u) for u in _get(cfg, "us_chi", d.us_chi)), r_Q_runs=int(_get(cfg, "r_Q_runs", d.r_Q_runs)))
