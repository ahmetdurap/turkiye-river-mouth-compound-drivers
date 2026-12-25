"""p2lib  Library package of the this study analysis code (compound flood drivers at the river mouths of Türkiye).

Purpose
  Package marker and the shared constants of the P2 code design v1 (review/p2_code_design_v1.md, sections 1, 2 and 2.5 to 2.7).
  The modules events, inference, marginals_copulas, jrp and runner import nothing from each other at package import time; this file
  imports no submodule, so a broken or missing module never blocks the others.

Spec sections
  design_spec_paper2_2026-09-11_r6.md: 2.5 (windows), 3.6 (lag window), 4.1 (thresholds, declustering, PIT), 4.2 (chi levels), 4.3
  and 4.6 (replicate counts, D12), 4.9 and G1-5 (compute plan K1 levers, workers, chunks).

Inputs and outputs
  None; constants only. At import the package also sets the cache rules of the workspace for the whole process (below).

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  import p2lib; from p2lib import events

Schedule D9: the drivers hold the gate (runner.gate_real_data), which refuses a real series without --paper1-submitted. D9 itself is
met from 11 September 2026, the date the author reported the companion reconstruction submission (design_spec_paper2_2026-09-11_r7.md, recorded again
in r8; record p2_config.D9), so the gate is a flag check and no longer a block on the schedule.

Caches (records round, 14 September 2026; previous version code/_prev/p2lib_init_pre_r8records_2026-09-14.py)
  The test modules import p2lib.events before p2lib.runner, so numba's in-tree cache locator ran before runner had set
  NUMBA_CACHE_DIR and created code/p2lib/__pycache__ (with the .nbi and .nbc files of the first compile). Every submodule is imported
  after this file, so the rules now live here: sys.dont_write_bytecode is set, and NUMBA_CACHE_DIR and PYTHONPYCACHEPREFIX point at
  p2_config.NUMBA_CACHE and p2_config.PYCACHE_PREFIX (outside the workspace) before any submodule imports numba. The bytecode of this
  file itself can still be written when the interpreter was started without -B or PYTHONDONTWRITEBYTECODE, because Python writes it
  before the first line runs; the documented commands carry the flag.

Created 11 September 2026 (P2 code build).
"""
import os as _os
import sys as _sys

_sys.dont_write_bytecode = True                                   # no .pyc of the submodules inside the workspace
_CODE_DIR = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
if _CODE_DIR not in _sys.path:
    _sys.path.insert(0, _CODE_DIR)
import p2_config as _C  # noqa: E402

_os.environ.setdefault("NUMBA_CACHE_DIR", _C.NUMBA_CACHE)          # before p2lib.events imports numba (njit cache=True)
_os.environ.setdefault("PYTHONPYCACHEPREFIX", _C.PYCACHE_PREFIX)  # inherited by child interpreters
_os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

__version__ = "p2lib v1 (code design v1, 11 September 2026)"
SPEC_REVISION = "design_spec_paper2_2026-09-11_r6.md"
DESIGN = "review/p2_code_design_v1.md"

MASTER_SEED = 20260911                                   # design 2.5; recorded in every meta
PHASE = {"P2": 2, "P3": 3, "P4": 4, "BENCH": 9}           # spawn-key phase codes
KIND = {"OBS": 0, "N1": 1, "N2": 2, "N3": 3, "N3b": 4, "BOOT": 5, "INNER": 6, "INJECT": 7, "CV": 8, "CVM": 9, "PERM": 10,
        "TIEBREAK": 11}                                   # spawn-key kind codes

# windows (2.2): water year y from 1 September y to 31 August y + 1
W1_YEARS = (1981, 2023)                                  # 43 water years, 15,706 days
W2_YEARS = (1997, 2022)                                  # 26 water years, 9,496 days
W1_DAYS, W2_DAYS = 15706, 9496
CAL_YEARS = {"W1": (1982, 2023), "W2": (1998, 2022)}     # calendar-year sensitivity S05 (complete calendar years inside the window)

# events and dependence (3.6, 4.1, 4.2)
LAG_LO, LAG_HI = -3, 10                                  # lag window, positive when Q follows H
P_DEP = 0.95                                             # primary dependence threshold; 0.90 and 0.99 sensitivities
R_H = 3                                                  # runs declustering of H (1 and 5 d sensitivities)
HALF_PIT = 15                                            # +-15 d day-of-year pool of the PIT and z-score adjustments
US_CHI = (0.90, 0.95, 0.98)                              # chi and chi-bar levels
Q_EPS = 0.01                                             # x = log(Q + Q_EPS Q_mean)
EFOLD_LO, EFOLD_HI = 3, 10                               # bounds of the e-folding run length (S23)

# replicate counts (D12, 4.3, 4.6) and the K1 levers (G1-5, 4.9)
B_NULL, B_BOOT, B_SECONDARY, B_TNULL, N_INNER, B_PCVM, M_MULT, N_INJ, N_INJ_FULL = 999, 1000, 199, 199, 99, 500, 1000, 100, 10
LEVERS = ("p2_secondary_b199", "p3_qs_b199", "p3_tk_b199")
CV_CANDIDATES, CV_DRAWS = 20, 1000                       # marginal threshold grid p = 0.90 to 0.995 step 0.005
CV_PROBS = tuple(round(0.90 + 0.005 * k, 3) for k in range(CV_CANDIDATES))
WORKERS, CHUNK = 2, 100                                  # fixed pool of 2 spawn workers, 100 replicates per checkpoint chunk
RERUN_SHARE = 0.20
SEAS = ("Black Sea", "Marmara", "Aegean", "Mediterranean")
CONTRAST_SEAS = ("Black Sea", "Aegean", "Mediterranean")
