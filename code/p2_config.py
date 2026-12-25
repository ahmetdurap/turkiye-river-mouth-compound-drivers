"""p2_config.py  Paths and shared constants for all this study code (compound flood drivers at the river mouths of Türkiye).

Purpose
  The single configuration file of the design spec r3 (section 0: "Paths come from one configuration file"). Every this study script takes
  its paths from here. companion reconstruction inputs (HydroSHEDS root), the DAO archive (Coastal Flooding), the catalogue study files and the MERRA2_LND
  land mask are read in place and never written. Registered paths are checked for existence by check_paths(); planned outputs are listed
  in OUTPUTS and are not checked (they may not exist yet).

Inputs
  None. Only os.path.exists is called, on demand.

Outputs
  None on import. Run as a script it checks every registered path and year pattern, prints one line per path and appends a timestamped
  log to logs/p2_config.log.

Usage
  import sys; sys.path.insert(0, "<P2_ROOT>/code")
  import p2_config as C
  C.require("P1_OUTLETS_MERRA2", "CACHE67")   # raises FileNotFoundError when a listed path is missing
  path = C.fresh(C.OUTPUTS["OUTLETS_MASTER"])  # never overwrite: returns the name or a free _r2, _r3 ... variant
  python code/p2_config.py [--strict]          # exit code 1 when a required path is missing (--strict: also optional ones)

Decisions
  G0 (11 September 2026): the author accepted D1 to D21 of the spec r3 section 9; scripts copy G0 into their output meta.

Created 11 September 2026 (task P1a).
Revised 11 September 2026 (G1 fix round; previous version code/_prev/p2_config_pre_outputsreg_2026-09-11.py): OUTPUTS registers
tables/p2_outlets_master_v2.csv and tables/p2_mean_level_check_v1.csv (built by scripts 73 and 76 from C.TABLES) with their metas, and
the outputs of the G1 fix round (tide p99 rerun, compute trial v2, spec r4, fix-round facts and decision sheet, v2 review documents,
P0 provenance folder). No registered input path changed.
Revised 11 September 2026 (G1 decisions, author reply "accept"; previous version code/_prev/p2_config_pre_g1decisions_2026-09-11.py):
the G1 record G1 (decisions G1-1 to G1-6, the approved land-mask copy, the two open items, D9) for output metas; the land mask points at
the this study loader code/p2_coastmask.py and the byte copies in data/landmask (COASTMASK_PY, COASTMASK_EMODNET_TIF, COASTMASK_GEBCO_NC,
LANDMASK_DIR, LANDMASK_MANIFEST; the originals stay registered as optional COASTMASK_*_ORIGINAL), with the helper load_landmask();
M2L_COASTMASK_PY and M2L_COASTMASK_CACHE are unchanged (scripts 70 and 73 read them). OUTPUTS registers master table v3, mouth series v2,
the compute plan code/p2_compute_plan_g1.json, script 78 records, spec r5 and the round folder code/g1_decisions_2026-09-11.
Revised 11 September 2026 (G1 re-check fixes; previous version code/_prev/p2_config_pre_g1recheck_2026-09-11.py, copied before the edit
because code/_prev/p2_config_pre_g1decisions_2026-09-11.py of the earlier edit is never overwritten): COASTMASK_EMODNET_TIF and
COASTMASK_GEBCO_NC point at the original files again, as before the G1 decisions round, because only the copy of the two files was
approved and code/73_p2_lagoon_candidates.py reads COASTMASK_EMODNET_TIF; the byte copies in data/landmask keep their own names
COASTMASK_EMODNET_TIF_COPY and COASTMASK_GEBCO_NC_COPY, with LANDMASK_SOURCE_DEFAULT, LANDMASK_SOURCE_KEYS and landmask_paths() naming
the source the loader reads. The record G1R holds the re-check round, the choices awaiting the author's confirmation and the open items;
G1 keeps the author's decisions unchanged. OUTPUTS registers master table v4, spec r6 and the r6 land-mask check file.
Revised 14 September 2026 (records round; previous version code/_prev/p2_config_pre_r8records_2026-09-14.py): SCRATCH can be named
by the environment variable P2_SCRATCH, so a later session uses its own scratch folder (refused inside the workspace); without the
variable nothing changes. OUTPUTS registers spec r8, the log of the round and code/p2lib/tests/pytest.ini.
Revised 14 September 2026 (verification-fix round; previous version code/_prev/p2_config_pre_verifyfix_2026-09-14.py): OUTPUTS
registers the Mann-Kendall calibration v2 (record, csv, script folder), spec r9 with its writer folder and the log of the round. No
input path and no constant changed.
Revised 14 September 2026 (readiness record v2; previous version code/_prev/p2_config_pre_codereadyv2_2026-09-14.py): OUTPUTS
registers compute plan v4 (the author's inner-null count recorded) with its writer folder, the readiness record v2, its log and the
copy of README.md taken before its Status update. No input path and no constant changed.
Revised 25 September 2026 (gate G2; previous version code/_prev/p2_config_prev_g2planv5.py): OUTPUTS registers compute plan v5
(COMPUTE_PLAN_G1_V5, beside V1 to V4, which are kept: the author's inner-null count of gate G2, 1,000 of 1,000, recorded in
inner_null_schedule.author_decision), its writer code/108_p2_plan_v5_inner_null_author.py with the log of that script, spec r11 (the
Gate G2 decision), the note review/erratum_plan_v4_inner_null_resolved_2026-09-25.md and the P3 command file
code/run_real_p3_2026-09-25.cmd. No input path and no constant changed.
"""
import os as _os  # repository paths, see README.md
_P2 = (_os.environ.get("P2_ROOT") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))).replace("\\", "/")
_P1 = (_os.environ.get("P1_ROOT") or _P2 + "/external/paper1").replace("\\", "/")
_DAO = (_os.environ.get("DAO_ROOT") or _P2 + "/external/surge_archive").replace("\\", "/")
_UC = (_os.environ.get("UC_ROOT") or _P2 + "/external/catalogue").replace("\\", "/")
_ADANA = (_os.environ.get("ADANA_ROOT") or _P2 + "/external/hydrobasins_src").replace("\\", "/")
_M2L = (_os.environ.get("M2L_ROOT") or _P2 + "/external/merra2_land").replace("\\", "/")
_EXT = (_os.environ.get("EXTERNAL_ROOT") or _P2 + "/external").replace("\\", "/")
import os
import sys
import time

# ------------------------------------------------------------------------------------------------ roots
HOME = _EXT                                                     # third-party and companion inputs (see README)
P1 = _P1
P2 = _P2
DAO = _DAO
UC = _UC
M2L = _M2L
ADANA = _ADANA
SCRATCH_SESSION_2026_09 = __import__("tempfile").gettempdir() + "/p2_scratch"
# Records round of 14 September 2026 (previous version code/_prev/p2_config_pre_r8records_2026-09-14.py): a later session names its
# own scratch folder through the environment variable P2_SCRATCH; without it SCRATCH is the session folder of the September 2026
# build, as before. The folder must lie outside the workspace and must not contain it, because every file under SCRATCH counts as
# synthetic by path in p2lib.runner (the SHA-256 check of the registered real series still applies there).
SCRATCH = (os.environ.get("P2_SCRATCH") or SCRATCH_SESSION_2026_09).replace("\\", "/").rstrip("/")
_scr_n, _p2_n = os.path.normcase(os.path.abspath(SCRATCH)), os.path.normcase(os.path.abspath(P2))
if _scr_n == _p2_n or _scr_n.startswith(_p2_n + os.sep) or _p2_n.startswith(_scr_n + os.sep):
    raise ValueError("P2_SCRATCH must lie outside the this study workspace and must not contain it: %s" % SCRATCH)
SCRATCH_SOURCE = "environment variable P2_SCRATCH" if os.environ.get("P2_SCRATCH") else "p2_config.SCRATCH_SESSION_2026_09"

G0 = {"date": "2026-09-11", "spec": "design_spec_paper2_2026-09-11_r3.md", "decisions": "D1 to D21 accepted as proposed (section 9)",
      "schedule_D9": "P0 and P1 run now; P2 onward only after the author reports that companion reconstruction has been submitted"}
G1 = {"date": "2026-09-11", "author_reply": "accept", "spec": "design_spec_paper2_2026-09-11_r5.md, section G1 decisions (11 September 2026)",
      "G1-1": "lagoon mouths: Seyhan 20681925 and Gediz 20644244 stay in set A (their lagoon evidence is one or two mask pixels on only one of "
              "the two grids); Köyceğiz 20680532 stays excluded from set A; a sensitivity variant excludes Seyhan and Gediz from set A; every "
              "other mouth has no lagoon exclusion",
      "G1-2": "water-body rule confirmed as implemented in code/70_p2_outlets_master.py (same r2 sea label, water path at most 2 x straight "
              "distance + 10 km)",
      "G1-3": "İzmit 20597551: surge S and total water level TWL only in set B tables; no new tide script version; TWLd, ST, STcorr and the "
              "level term stay unavailable there (P1 station 27606 and P2 station 6475 are outside the r2 tide cache)",
      "G1-4": "level term L_y per water year (1 September to 31 August) instead of per calendar year, written as a new series file (v1 kept), "
              "with the same spike screen and the same four G1 assertions",
      "G1-5": "compute plan K1: secondary statistics at B = 199 through the levers p2_secondary_b199, p3_qs_b199 and p3_tk_b199 as defined in "
              "tables/p2_compute_trial_v2_meta.json; primary nulls and bootstraps at the spec counts; CV threshold grid unchanged (20 "
              "candidates, 1,000 draws); 20 % rerun share of screened sensitivities as in the central scenario; a fixed pool of 2 worker "
              "processes; projected 37.3 h at the minimum measured speed-up, within the 48 h limit of spec 4.9 (code/p2_compute_plan_g1.json)",
      "G1-6": "code/provenance_p0_2026-09-11 and code/g1_fix_round_2026-09-11 stay dated folders without script numbers; the 846 U+2013 or "
              "U+2014 characters inside the unmodified third-party source copies in the provenance folder are accepted as an exception to "
              "the no-dash rule",
      "landmask_copy": "approved as non-destructive: the land-mask input files of MERRA2_LND/coastmask.py (EMODnet DTM 230 m mosaic, GEBCO_2026 "
                       "subset) copied into data/landmask, originals never moved or edited; loader code/p2_coastmask.py",
      "open_not_decided": ["reading of the 1 cm criterion in spec 3.2 (a)", "monthly mean sea level sensitivity"],
      "schedule_D9": "no P2 or later analysis (no dependence statistic, copula or return period) until the author reports the companion reconstruction submission"}
# G1 re-check of the G1 decisions round (11 September 2026). No new author decision: the round fixes five points of the re-check and lists
# the choices that await confirmation. G1 above keeps the author's wording unchanged.
G1R = {"date": "2026-09-11", "round": "G1 re-check fixes", "spec": "design_spec_paper2_2026-09-11_r6.md, section Revision r6",
       "author_decision": "none; G1-1 to G1-6 and the land-mask copy stay as accepted on 11 September 2026",
       "fixes": {
           "R1": "master table v4 (tables/p2_outlets_master_v4.csv, v3 kept) adds the marker column lagoon_sens_excluded_from_set_a, 1 at "
                 "Seyhan 20681925 and Gediz 20644244 and 0 at every other mouth; the v3 column set_a_sens_lagoon_excluded keeps its meaning, "
                 "membership of set A in the lagoon sensitivity variant (57 mouths)",
           "R2": "the two implementation choices of G1-4 (L_ref over water years 2020 to 2023; the L_y of the partial water years 1979 and "
                 "2024) are marked provisional in spec 3.2 and listed as awaiting confirmation, with their diagnostics",
           "R3": "the spec passages that r5 left in the wording of open items are rewritten in r6 (2.4, 3.5, 4.1, D1, the heading of the G1 "
                 "list in section 9, two risk rows of section 10)",
           "R4": "COASTMASK_EMODNET_TIF and COASTMASK_GEBCO_NC point at the originals again (only copying the two files was approved); the "
                 "copies keep the names COASTMASK_EMODNET_TIF_COPY and COASTMASK_GEBCO_NC_COPY as the archive",
           "R5": "code/p2_coastmask.py takes both input paths from this file (landmask_paths) instead of building them from the folder name"},
       "awaiting_confirmation": [
           "L_ref is the mean L_y over water years 2020 to 2023 (water years 2019 to 2023 would shift it by a median 2.25 mm, maximum 3.20 mm)",
           "days of the partial water years 1979 and 2024 take the L_y of 1980 and 2023 (both periods lie outside W1 and W2)",
           "the membership reading of set_a_sens_lagoon_excluded, now made explicit by the v4 marker column",
           "the land-mask key restore (R4) and the loader source default 'original' (R5), if the author instead wants this study scripts to read "
           "the copies",
           "the names of the G1 decisions round that G1-6 does not cover: the numbered script 78 and the dated folder "
           "code/g1_decisions_2026-09-11 (writers of r5 and r6, re-check script)"],
       "open_not_decided": ["reading of the 1 cm criterion in spec 3.2 (a)", "monthly mean sea level sensitivity"],
       "schedule_D9": "unchanged: no P2 or later analysis until the author reports the companion reconstruction submission"}
# Schedule D9 as it stands (record added 12 September 2026, blocking-item round B6). The schedule_D9 lines of G0, G1 and G1R above
# are the state at those gates and are kept unchanged; this record is the current one and is written into every output meta by
# p2lib.runner.base_meta, so no output claims that D9 still blocks the run.
D9 = {"status": "met",
      "reported": "2026-09-11",
      "reported_by": "the author, who reported that companion reconstruction was submitted",
      "spec": "design_spec_paper2_2026-09-11_r7.md, section 'companion reconstruction submission and D9' (11 September 2026)",
      "consequence": "phases P2 onward may run; the drivers 79, 80 and 81 are called with --paper1-submitted 2026-09-11 and record "
                     "that date in every output meta through the D9 gate record",
      "earlier_records": "G0, G1 and G1R above carry the schedule as it stood at those gates (P2 onward only after the submission "
                         "is reported); they are historical and are not rewritten",
      "code_build_note": "the P2 to P4 analysis code was built, audited and benched while the flag was withheld, so every test and "
                         "bench of 11 and 12 September 2026 ran on synthetic data only; that is a property of those runs, not a "
                         "block on the real run",
      "date_confirmation": "the date the drivers receive is the author's reported date; a different submission date changes only "
                           "the value of --paper1-submitted and of paper1_submitted in the metas"}

# ------------------------------------------------------------------------------------------------ registry
# name -> (path, kind "dir" or "file", required True/False, group)
PATHS = {}


def _reg(name, path, kind="file", required=True, group=""):
    assert name not in PATHS, "duplicate path name %s" % name
    PATHS[name] = (path, kind, required, group)
    globals()[name] = path
    return path


# this study folders and documents
g = "this study folder"
_reg("P2_ROOT", P2, "dir", True, g)
for _n, _sub in (("CODE", "code"), ("CODE_PREV", "code/_prev"), ("DATA", "data"), ("DATA_GTSM", "data/gtsm"),
                 ("DATA_GTSM_TIDE10", "data/gtsm/tide_10min"), ("CACHE", "cache"), ("TABLES", "tables"), ("FIGURES", "figures"),
                 ("MANUSCRIPT", "manuscript"), ("LITERATURE", "literature"), ("LOGS", "logs"), ("REVIEW", "review")):
    _reg(_n, P2 + "/" + _sub, "dir", True, g)
# Durable synthetic bench root (audit fix, 12 September 2026): the outputs of code/82_p2_synthetic_bench.py and the synthetic series
# that must survive the session, beside the session root p2lib.runner.BENCH_ROOT (SCRATCH/p2bench, which disappears with the session).
# Synthetic outputs only; p2lib.runner refuses tables/ for a synthetic input whatever the root.
_reg("BENCH", P2 + "/bench", "dir", False, g)
g = "this study document"
_reg("README", P2 + "/README.md", "file", True, g)
_reg("SPEC_R3", P2 + "/design_spec_paper2_2026-09-11_r3.md", "file", True, g)
_reg("JOURNAL_RULES", P2 + "/review/journal_author_rules_2026-09-11_r2.md", "file", True, g)

# this study scripts and caches already built (scripts 64 to 68)
g = "this study script"
_reg("SCRIPT67", P2 + "/code/67_cache_gtsm_mouth_stations.py", "file", True, g)
_reg("SCRIPT68", P2 + "/code/68_tide_harmonics.py", "file", True, g)
g = "this study cache"
_reg("CACHE67", P2 + "/cache/gtsm_mouth_stations_daily_1980_2024.npz", "file", True, g)     # 16,437 days x 379 stations, 77 outlets
_reg("TIDE10_2014", P2 + "/cache/gtsm_tide_10min_2014_mouth_stations.npz", "file", True, g)
_reg("TIDE_R2", P2 + "/cache/gtsm_tide_dmax_1980_2024_r2.npz", "file", True, g)             # default key tide_dmax_utide_plain
_reg("TIDE_R2_META", P2 + "/cache/gtsm_tide_dmax_1980_2024_r2_meta.json", "file", True, g)
_reg("TIDE_R1", P2 + "/cache/gtsm_tide_dmax_1980_2024.npz", "file", True, g)
_reg("TIDE_R1_META", P2 + "/cache/gtsm_tide_dmax_1980_2024_meta.json", "file", True, g)
_reg("TIDE_SKILL_R2", P2 + "/tables/tide_harmonics_skill_2014_r2.csv", "file", True, g)
_reg("TIDE_SKILL_R1", P2 + "/tables/tide_harmonics_skill_2014.csv", "file", True, g)
TIDE_KEY_DEFAULT = "tide_dmax_utide_plain"                      # spec 3.3; tide_dmax (nodally corrected) is the sensitivity series
TIDE_KEY_SENSITIVITY = "tide_dmax"

# GTSM raw archives (yearly zips of 12 monthly netCDF members; 43,119 stations, identical coordinates across products)
# name -> (pattern, first year, last year, group)
PATTERNS = {
    "GTSM_SURGE_ZIP_P2": (P2 + "/data/gtsm/surge_dmax_%d.zip", 1980, 2005, "this study raw GTSM"),
    "GTSM_TWL_ZIP": (P2 + "/data/gtsm/twl_dmax_%d.zip", 1980, 2024, "this study raw GTSM"),
    "GTSM_TIDE10_ZIP": (P2 + "/data/gtsm/tide_10min/tide_10min_2014_%02d.zip", 1, 12, "this study raw GTSM (months of 2014)"),
    "GTSM_SURGE_ZIP_DAO": (DAO + "/gtsm/surge_dmax_%d.zip", 2006, 2024, "DAO archive (read only)"),
}
for _n, (_p, _a, _b, _g) in PATTERNS.items():
    globals()[_n] = _p


def surge_zip(year):
    """Surge daily maximum zip of a year: this study download for 1980 to 2005, DAO archive for 2006 to 2024."""
    assert 1980 <= year <= 2024, year
    return (GTSM_SURGE_ZIP_P2 if year <= 2005 else GTSM_SURGE_ZIP_DAO) % year


def twl_zip(year):
    assert 1980 <= year <= 2024, year
    return GTSM_TWL_ZIP % year


# companion reconstruction inputs read in place (HydroSHEDS root, never written)
g = "companion reconstruction (read only)"
_reg("P1_ROOT", P1, "dir", True, g)
_reg("P1_OUTLETS_MERRA2", P1 + "/cache/outlets_daily_merra2_v1d3.npz", "file", True, g)      # 125 outlets >= 500 km2, 1980-01-01 on
_reg("P1_OUTLETS_ERA5", P1 + "/cache/outlets_daily_era5_v1d3.npz", "file", True, g)          # same outlet order, 1996-01-01 on
_reg("P1_GLOFAS_NPY", P1 + "/cache/glofas_paired_v1.npy", "file", True, g)                   # 6,554 pairs x 17,167 days (1979 to 2025)
_reg("P1_GLOFAS_INDEX", P1 + "/cache/glofas_paired_v1_index.npz", "file", True, g)           # hyriv, cell, dist_km, filled mask
_reg("P1_GLOFAS_PAIRS_CSV", P1 + "/tables/glofas_pairs_v1_v4.csv", "file", True, g)          # pairing table (penalised rule) behind the index
_reg("P1_GLOFAS_PAIRING_SUMMARY", P1 + "/tables/glofas_pairing_summary_v3.json", "file", False, g)
_reg("P1_GLOFAS_UPAREA", P1 + "/data/glofas/uparea_glofas_v4_0.nc", "file", False, g)
_reg("P1_DAMS_BBOX", P1 + "/data/dams/dams_bbox.csv", "file", True, g)                       # GDW v1.0 plus Wikipedia supplement, bbox
_reg("P1_DAMS_TR", P1 + "/data/dams/dams_tr.csv", "file", True, g)
_reg("P1_RESERVOIR_REACHES", P1 + "/data/dams/reaches_in_reservoirs.csv", "file", True, g)
_reg("P1_DAMS_SUMMARY", P1 + "/tables/04_dams_summary.json", "file", False, g)
_reg("P1_GDW_BARRIERS_SHP", P1 + "/data/dams/GDW_v1_0_shp/GDW_barriers_v1_0.shp", "file", False, g)
_reg("P1_GDW_RESERVOIRS_SHP", P1 + "/data/dams/GDW_v1_0_shp/GDW_reservoirs_v1_0.shp", "file", False, g)
_reg("P1_HYRIV_ATTRS", P1 + "/hydrorivers_tr_bbox_attrs.csv", "file", True, g)               # HydroRIVERS attributes incl. DIS_AV_CMS
_reg("P1_HYRIV_SHP", P1 + "/HydroRIVERS_v10_eu_shp/HydroRIVERS_v10_eu.shp", "file", True, g)  # HydroRIVERS geometry (Europe tile)
_reg("P1_HYRIV_SHX", P1 + "/HydroRIVERS_v10_eu_shp/HydroRIVERS_v10_eu.shx", "file", True, g)
_reg("P1_HYRIV_DBF", P1 + "/HydroRIVERS_v10_eu_shp/HydroRIVERS_v10_eu.dbf", "file", True, g)
_reg("P1_REACHES_NPZ", P1 + "/reaches_tr_bbox.npz", "file", True, g)                         # reach chords (x0, y0, x1, y1) and topology
_reg("P1_REACH_TABLE", P1 + "/cache/reach_table.npz", "file", True, g)                       # network table with idx_down, x_dn, y_dn
_reg("P1_FLOODFREQ_MERRA2", P1 + "/cache/products/floodfreq_merra2_v1d3.npz", "file", True, g)  # dam_flag, dam_cap_up_km3, dam_n_up
_reg("P1_ROUTED_MERRA2", P1 + "/cache/routed/Q_merra2_v1d3.npy", "file", False, g)           # only if a re-export is ever approved
_reg("P1_ROUTED_MERRA2_INDEX", P1 + "/cache/routed/Q_merra2_v1d3_index.npz", "file", False, g)
_reg("P1_ROUTED_ERA5", P1 + "/cache/routed/Q_era5_v1d3.npy", "file", False, g)
_reg("P1_ROUTED_ERA5_INDEX", P1 + "/cache/routed/Q_era5_v1d3_index.npz", "file", False, g)
_reg("P1_EVENTS_REACHES", P1 + "/cache/events_reaches.csv", "file", True, g)                 # 1,993 events (1,994 rows with seed S1)
_reg("P1_HEADLINE_CHANCE", P1 + "/code/63_headline_chance_v1d3.py", "file", True, g)
_reg("P1_MAP_HELPERS", P1 + "/code/map_helpers.py", "file", True, g)
_reg("P1_SPEC", P1 + "/design_spec_2026-09-08.md", "file", True, g)
_reg("P1_BRAINSTORM", P1 + "/brainstorm_river_flood_model_2026-09-08.md", "file", True, g)

# DAO archive and products (read only)
g = "DAO (read only)"
_reg("DAO_ROOT", DAO, "dir", True, g)
_reg("DAO_GTSM", DAO + "/gtsm", "dir", True, g)                                              # surge_dmax_2006..2024.zip
_reg("DAO_OUT", DAO + "/outputs/dao", "dir", True, g)
_reg("DAO_PAIRED_SERIES", DAO + "/outputs/dao/paired_coastal_series.npz", "file", True, g)  # pts (99 points) and basins_v2 labels
_reg("DAO_GTSM_AT_POINTS", DAO + "/outputs/dao/gtsm_at_points.npz", "file", False, g)
_reg("DAO_GESLA_NPZ", DAO + "/outputs/dao/surge_gesla_v2.npz", "file", True, g)              # 15 gauges, daily non-tidal residuals
_reg("DAO_GESLA_JSON", DAO + "/outputs/dao/surge_gesla_v2.json", "file", True, g)            # gauge lat, lon, basin, span
_reg("DAO_SURGE_GTSM_JSON", DAO + "/outputs/dao/surge_gtsm_v2.json", "file", False, g)
_reg("DAO_GESLA_TURKEY", DAO + "/gesla_turkey", "dir", False, g)
_reg("DAO_GESLA_ALL_ZIP", DAO + "/GESLA4.1_ALL.zip", "file", False, g)
_reg("DAO_CODEC", DAO + "/codec/CODEC_amax_ERA5_1979_2017_coor_mask_GUM_RPS.nc", "file", False, g)
_reg("DAO_DEPENDENCE_V2", DAO + "/outputs/dao/scripts/analysis_dependence_v2.py", "file", True, g)  # reference only (spec 4.5)
_reg("DAO_GEBCO_COAST", DAO + "/outputs/dao/gebco_coast.npz", "file", False, g)

# catalogue study (read only)
g = "catalogue study (read only)"
_reg("UC_ROOT", UC, "dir", True, g)
_reg("UC_EVENTS", UC + "/cache/events.csv", "file", False, g)
_reg("UC_GTSM_DAILY", UC + "/cache/gtsm_daily.npz", "file", True, g)                         # all coastal stations, surge 2006 to 2024
_reg("UC_MANUSCRIPT", UC + "/manuscript", "dir", False, g)

# MERRA2_LND: coast mask module and TFID flood inventory (read only)
g = "MERRA2_LND (read only)"
_reg("M2L_ROOT", M2L, "dir", True, g)
_reg("M2L_COASTMASK_PY", M2L + "/coastmask.py", "file", True, g)
_reg("M2L_COASTMASK_CACHE", M2L + "/cache_coastmask.npz", "file", True, g)                   # EMODnet 230 m over GEBCO, GEBCO 15 arcsec grid
_reg("M2L_TFID_CSV", M2L + "/feds/Flood-Event-Data-Specification-master/Dataset/TR Flood Event Inventory.csv", "file", True, g)
_reg("M2L_HEADLINE_SEED", M2L + "/headline_events_seed.csv", "file", False, g)
# Inputs of MERRA2_LND/coastmask.py, read in place. r6 restore (G1 re-check, 11 September 2026): COASTMASK_EMODNET_TIF and COASTMASK_GEBCO_NC
# name the originals again, as before the G1 decisions round, because only copying the two files was approved; script 73 reads the first one.
EMODNET_TIF_PATH = HOME + "/bathymetry/emodnet/data/emodnet_dtm_230m.tif"
GEBCO_NC_PATH = HOME + "/bathymetry/gebco/_to_delete/_pylibs/gebco_2026_n48.678_s33.64_w23.741_e45.92.nc"
_reg("COASTMASK_EMODNET_TIF", EMODNET_TIF_PATH, "file", False, g)                              # EMODnet DTM 230 m mosaic (original)
_reg("COASTMASK_GEBCO_NC", GEBCO_NC_PATH, "file", False, g)                                    # GEBCO_2026 subset (original)
_reg("COASTMASK_EMODNET_TIF_ORIGINAL", EMODNET_TIF_PATH, "file", False, g)                     # same path under the name script 78 reads
_reg("COASTMASK_GEBCO_NC_ORIGINAL", GEBCO_NC_PATH, "file", False, g)
COASTMASK_BBOX = dict(west=24.4, east=45.0, south=33.8, north=48.4)                            # key of the cached mask (no rebuild needed)

# this study land mask (G1 decisions round, 11 September 2026): byte copies of the coastmask.py inputs and the adapted this study loader.
# The copies are the archive of the two inputs; which of the two sources the loader reads is set by LANDMASK_SOURCE_DEFAULT (r6).
g = "this study land mask"
_reg("LANDMASK_DIR", P2 + "/data/landmask", "dir", True, g)
_reg("LANDMASK_MANIFEST", P2 + "/data/landmask/MANIFEST.csv", "file", True, g)                 # SHA-256 of originals and copies (script 78)
_reg("COASTMASK_PY", P2 + "/code/p2_coastmask.py", "file", True, g)                             # load_mask, coast_segments, check_straits
_reg("COASTMASK_EMODNET_TIF_COPY", P2 + "/data/landmask/emodnet_dtm_230m.tif", "file", True, g)  # EMODnet DTM 230 m mosaic (byte copy)
_reg("COASTMASK_GEBCO_NC_COPY", P2 + "/data/landmask/gebco_2026_n48.678_s33.64_w23.741_e45.92.nc", "file", True, g)  # GEBCO_2026 subset (byte copy)
LANDMASK_SOURCE_DEFAULT = "original"                                                            # r6: the loader reads the registered originals
LANDMASK_SOURCE_KEYS = {"original": ("COASTMASK_GEBCO_NC", "COASTMASK_EMODNET_TIF"),
                        "copy": ("COASTMASK_GEBCO_NC_COPY", "COASTMASK_EMODNET_TIF_COPY")}

# Other read-only work
_reg("ADANA_ROOT", ADANA, "dir", False, "catchment data folder (read only)")
_reg("SCRATCH_DIR", SCRATCH, "dir", False, "session scratch (script 68 temporary files)")
# Bytecode and numba caches of the P2 code go here, never inside the workspace (audit fix, 12 September 2026): p2lib.runner
# sets NUMBA_CACHE_DIR to this folder and PYTHONDONTWRITEBYTECODE for itself and for every worker process.
# B7 (12 September 2026): TOOL_CACHE_ROOT falls back to the machine temporary folder when the session scratch folder no longer
# exists, so a later session still writes its caches outside the workspace; PYCACHE_PREFIX is the PYTHONPYCACHEPREFIX target.
import tempfile as _tempfile  # noqa: E402

TOOL_CACHE_ROOT = SCRATCH if os.path.isdir(SCRATCH) else _tempfile.gettempdir().replace("\\", "/") + "/p2_tool_caches"
_reg("NUMBA_CACHE", TOOL_CACHE_ROOT + "/numba_cache", "dir", False, "session scratch (numba cache of the P2 drivers)")
_reg("PYCACHE_PREFIX", TOOL_CACHE_ROOT + "/pycache", "dir", False, "session scratch (bytecode cache prefix of the P2 drivers)")

# ------------------------------------------------------------------------------------------------ planned this study outputs (not checked)
OUTPUTS = {
    "OUTLETS_MASTER": P2 + "/tables/p2_outlets_master_v1.csv",
    "OUTLETS_MASTER_META": P2 + "/tables/p2_outlets_master_v1_meta.json",
    "OUTLETS_MASTER_V2": P2 + "/tables/p2_outlets_master_v2.csv",                 # script 73 (P1c): v1 with lagoon_candidate_p1c filled
    "OUTLETS_MASTER_V2_META": P2 + "/tables/p2_outlets_master_v2_meta.json",
    "EXTRA_STATIONS": P2 + "/cache/p2_extra_stations_daily_1980_2024_v1.npz",
    "MOUTH_SERIES": P2 + "/cache/p2_mouth_series_v1.npz",
    "TIDE_P99": P2 + "/tables/p2_tide_p99_v1.csv",                                # the table that H4a, Table 2 and the figures quote (spec 3.3)
    "TIDE_P99_R2": P2 + "/tables/p2_tide_p99_v1_r2.csv",                          # script 72 rerun, G1 fix round: computed float32 check in the meta
    "LAGOON_CANDIDATES": P2 + "/tables/p2_lagoon_candidates_v1.csv",
    "GESLA_GAUGES": P2 + "/tables/p2_gesla_gauges_v1.csv",
    "MEAN_LEVEL_CHECK": P2 + "/tables/p2_mean_level_check_v1.csv",                # script 76 (P1c)
    "MEAN_LEVEL_CHECK_META": P2 + "/tables/p2_mean_level_check_v1_meta.json",
    "COMPUTE_TRIAL_LOG": P2 + "/logs/p2_compute_trial_v1.log",
    "COMPUTE_TRIAL_CSV": P2 + "/tables/p2_compute_trial_v1.csv",
    "COMPUTE_TRIAL_LOG_V2": P2 + "/logs/p2_compute_trial_v2.log",                 # script 75 v2, G1 fix round
    "COMPUTE_TRIAL_V2": P2 + "/tables/p2_compute_trial_v2.csv",
    "SPEC_R4": P2 + "/design_spec_paper2_2026-09-11_r4.md",                       # G1 fix round revision of the spec (r3 kept unchanged)
    "G1_FIX_CODE": P2 + "/code/g1_fix_round_2026-09-11",                          # unnumbered fix-round scripts (numbers not assigned)
    "G1_FIX_FACTS": P2 + "/review/g1_fix_facts_2026-09-11_v1.json",
    "G1_AUTHOR_DECISIONS": P2 + "/review/g1_author_decisions_2026-09-11_v1.md",
    "POOL_REPORT_V2": P2 + "/literature/p2_pool_report_v2.md",
    "OVERLAP_TABLE_V2": P2 + "/review/overlap_table_p2_v2.md",
    "TEMPLATE_NOTES_V2": P2 + "/review/journal_word_template_notes_v2.md",
    "PROVENANCE_P0": P2 + "/code/provenance_p0_2026-09-11",                       # byte copies of the P0 scratch helpers and their inputs
    # G1 decisions round (11 September 2026)
    "OUTLETS_MASTER_V3": P2 + "/tables/p2_outlets_master_v3.csv",                 # script 77: lagoon_decision_g1 filled, lagoon sensitivity set A
    "OUTLETS_MASTER_V3_META": P2 + "/tables/p2_outlets_master_v3_meta.json",
    "MOUTH_SERIES_META": P2 + "/cache/p2_mouth_series_v1_meta.json",
    "MOUTH_SERIES_V2": P2 + "/cache/p2_mouth_series_v2.npz",                      # script 71 --level-years water (G1-4); v1 kept
    "MOUTH_SERIES_V2_META": P2 + "/cache/p2_mouth_series_v2_meta.json",
    "COMPUTE_TRIAL_V2_META": P2 + "/tables/p2_compute_trial_v2_meta.json",
    "COMPUTE_PLAN_G1": P2 + "/code/p2_compute_plan_g1.json",                      # script 77: compute plan K1 (G1-5)
    "LANDMASK_CHECKS": P2 + "/data/landmask/landmask_checks_v1.json",             # script 78: copy and loader check
    "LANDMASK_CHECKS_CONFIG": P2 + "/data/landmask/landmask_checks_config_v1.json",  # script 78 --verify-config
    "SPEC_R5": P2 + "/design_spec_paper2_2026-09-11_r5.md",                       # G1 decisions revision of the spec (r4 kept unchanged)
    "G1_DECISIONS_CODE": P2 + "/code/g1_decisions_2026-09-11",                    # unnumbered scripts of the G1 decisions round (spec r5 writer)
    # G1 re-check fixes (11 September 2026)
    "OUTLETS_MASTER_V4": P2 + "/tables/p2_outlets_master_v4.csv",                 # v3 with the marker column lagoon_sens_excluded_from_set_a
    "OUTLETS_MASTER_V4_META": P2 + "/tables/p2_outlets_master_v4_meta.json",
    "LANDMASK_CHECKS_V2": P2 + "/data/landmask/landmask_checks_v2.json",          # r6: loader from both sources, restored keys, scripts 70 and 73
    "SPEC_R6": P2 + "/design_spec_paper2_2026-09-11_r6.md",                       # G1 re-check revision of the spec (r5 kept unchanged)
    # Figure style layer (11 September 2026, D9 round; previous version code/_prev/p2_config_pre_figstyle_2026-09-11.py; OUTPUTS block only)
    "P2_FIGSTYLE": P2 + "/code/p2_figstyle.py",                                  # widths, fonts, palettes, marker conventions, notes writer
    "P2_MAP_HELPERS": P2 + "/code/p2_map_helpers.py",                            # basemap without borders, legend zones, pixel-level checks, export
    "P2_CVD": P2 + "/code/p2_cvd.py",                                            # colour-vision simulation (Machado et al. 2009) and CIEDE2000
    "SCRIPT83": P2 + "/code/83_p2_fig_checks.py",                                # figure folder checker, csv report
    "COAST_CACHE_V1": P2 + "/cache/p2_coast_box_v1.npz",                         # p2_map_helpers.load_coast: mask and coast segments of the figure box
    "RIVER_LINES_V1": P2 + "/cache/p2_river_lines_v1.npz",                       # p2_map_helpers.load_rivers: HydroRIVERS polylines of the figure box
    "FIG_CHECKS_LOG": P2 + "/logs/83_p2_fig_checks.log",
    # Figure 2 (11 September 2026, D9 figure batch; previous version code/_prev/p2_config_pre_fig02_2026-09-11.py; OUTPUTS block only)
    "SCRIPT85": P2 + "/code/85_p2_fig02_water_level_components.py",             # figure 2: level term, surge and tide trends, tide p99 map
    "FIG02_VALUES": P2 + "/tables/p2_fig02_water_level_components_values_v1.csv",   # every number drawn in figure 2 (long table)
    "FIG02_VALUES_META": P2 + "/tables/p2_fig02_water_level_components_values_v1_meta.json",
    "FIG02_PNG": P2 + "/figures/fig02_water_level_components_v1.png",            # 300 dpi, 12 cm wide
    "FIG02_PDF": P2 + "/figures/fig02_water_level_components_v1.pdf",            # vector, land raster at 300 dpi, Arial embedded
    "FIG02_NOTES": P2 + "/figures/fig02_water_level_components_v1_notes.md",     # factual content note (no caption)
    "FIG02_LOG": P2 + "/logs/85_p2_fig02_water_level_components.log",
    # Figure 2 v2 (same day; previous version code/_prev/p2_config_pre_fig02v2_2026-09-11.py): the current version; v1 kept (its 45° E tick label
    # touched the outer frame stroke), the script now asserts that every text stays clear of the frame band
    "FIG02_VALUES_V2": P2 + "/tables/p2_fig02_water_level_components_values_v2.csv",
    "FIG02_VALUES_V2_META": P2 + "/tables/p2_fig02_water_level_components_values_v2_meta.json",
    "FIG02_PNG_V2": P2 + "/figures/fig02_water_level_components_v2.png",
    "FIG02_PDF_V2": P2 + "/figures/fig02_water_level_components_v2.pdf",
    "FIG02_NOTES_V2": P2 + "/figures/fig02_water_level_components_v2_notes.md",
    # Figure 2 v3 (same day; previous version code/_prev/p2_config_pre_fig02v3_2026-09-11.py; script 85 before the change in
    # code/_prev/85_p2_fig02_water_level_components_pre_v3_2026-09-11.py): the current version; panel (b) as the slope chart of the figure task
    # (v1 and v2, a strip plot of the slopes, kept)
    "FIG02_VALUES_V3": P2 + "/tables/p2_fig02_water_level_components_values_v3.csv",
    "FIG02_VALUES_V3_META": P2 + "/tables/p2_fig02_water_level_components_values_v3_meta.json",
    "FIG02_PNG_V3": P2 + "/figures/fig02_water_level_components_v3.png",
    "FIG02_PDF_V3": P2 + "/figures/fig02_water_level_components_v3.pdf",
    "FIG02_NOTES_V3": P2 + "/figures/fig02_water_level_components_v3_notes.md",
    "FIG02_CHECKS_V3": P2 + "/review/p2_fig_checks_fig02_v3.csv",                  # script 83 report of the three v3 files (0 fail, 0 warn)
    # Supplement figure, pairing map and spike screen (11 September 2026, D9 figure batch; previous version code/_prev/p2_config_pre_fig86_2026-09-11.py; OUTPUTS block only)
    "SCRIPT86": P2 + "/code/86_p2_figS_pairing_and_screen.py",                  # supplement: set B pairing map (a) and the spike screen windows (b)
    "FIGS_PAIRING_SCREEN_PNG": P2 + "/figures/figS_pairing_and_screen_v1.png",  # 300 dpi, 12 cm, two panels
    "FIGS_PAIRING_SCREEN_PDF": P2 + "/figures/figS_pairing_and_screen_v1.pdf",  # vector, land raster at 300 dpi, Arial embedded, 167 KB
    "FIGS_PAIRING_SCREEN_NOTES": P2 + "/figures/figS_pairing_and_screen_v1_notes.md",   # factual content note written by script 86 (no caption)
    "FIGS_PAIRING_SCREEN_CHECKS": P2 + "/review/p2_fig_checks_figS_pairing_and_screen_v1.csv",  # script 83 report of the figures folder after the export
    "FIG86_LOG": P2 + "/logs/86_p2_figS_pairing_and_screen.log",
    # Supplement figure v2 (same day; previous version code/_prev/p2_config_pre_fig86v2_2026-09-11.py; script 86 before the change in
    # code/_prev/86_p2_figS_pairing_and_screen_pre_v2_2026-09-11.py): the current version, with zoom windows of the two re-paired mouths,
    # distance classes and the earlier layout date form (v1 kept)
    "FIGS_PAIRING_SCREEN_PNG_V2": P2 + "/figures/figS_pairing_and_screen_v2.png",   # 300 dpi, 1417 x 1646 px, 12.00 x 13.94 cm
    "FIGS_PAIRING_SCREEN_PDF_V2": P2 + "/figures/figS_pairing_and_screen_v2.pdf",   # vector, three land rasters at 300 dpi, Arial embedded, 197,392 bytes
    "FIGS_PAIRING_SCREEN_NOTES_V2": P2 + "/figures/figS_pairing_and_screen_v2_notes.md",   # factual content note written by script 86 (no caption)
    "FIGS_PAIRING_SCREEN_CHECKS_V2": P2 + "/review/p2_fig_checks_figS_pairing_and_screen_v2.csv",   # script 83 report of the three v2 files (0 fail, 0 warn)
    # Supplement workflow diagram (11 September 2026, D9 round; script 87; previous version code/_prev/p2_config_pre_figSworkflow_2026-09-11.py; OUTPUTS block only)
    "SCRIPT87": P2 + "/code/87_p2_figS_workflow.py",                             # figS_workflow: the this study chain as a flowchart at 12 cm
    "FIGS_WORKFLOW_PNG": P2 + "/figures/figS_workflow_v1.png",                   # 300 dpi, 1417 x 2253 px, 12.00 x 19.08 cm
    "FIGS_WORKFLOW_PDF": P2 + "/figures/figS_workflow_v1.pdf",                   # vector, Arial embedded, 71,177 bytes
    "FIGS_WORKFLOW_NOTES": P2 + "/figures/figS_workflow_v1_notes.md",            # factual content note (no caption)
    "FIGS_WORKFLOW_LOG": P2 + "/logs/87_p2_figS_workflow.log",
    # Figure 1 (11 September 2026, D9 figure batch; previous version code/_prev/p2_config_pre_fig01v2reg_2026-09-11.py; OUTPUTS block only). Script 84
    # before its v2 revision: code/_prev/84_p2_fig01_study_area_pre_v2_2026-09-11.py
    "SCRIPT84": P2 + "/code/84_p2_fig01_study_area.py",                            # figure 1: mouths by upland area and flags (a), paired stations (b)
    "FIG01_PNG": P2 + "/figures/fig01_study_area_v1.png",                          # v1 kept: short sea label Marmara on land, key Candidate station
    "FIG01_PDF": P2 + "/figures/fig01_study_area_v1.pdf",
    "FIG01_NOTES": P2 + "/figures/fig01_study_area_v1_notes.md",
    "FIG01_PNG_V2": P2 + "/figures/fig01_study_area_v2.png",                       # current: 300 dpi, 12.00 x 11.42 cm, Sea of Marmara in full, key Station within 25 km
    "FIG01_PDF_V2": P2 + "/figures/fig01_study_area_v2.pdf",                       # vector, land raster at 300 dpi, Arial embedded, 654,269 bytes
    "FIG01_NOTES_V2": P2 + "/figures/fig01_study_area_v2_notes.md",                # factual content note written by script 84 (no caption)
    "FIG01_CHECKS_V2": P2 + "/review/p2_fig_checks_fig01_v2.csv",                  # script 83 report of the three v2 files (0 fail, 0 warn)
    "FIG01_LOG": P2 + "/logs/84_p2_fig01_study_area.log",
    # Figure fix round (11 September 2026; previous version code/_prev/p2_config_pre_figfix_2026-09-11.py; OUTPUTS block only): fig01 v3, fig02 v4,
    # figS_pairing_and_screen v3 and figS_workflow v2 are the current versions; every earlier version stays registered and on disk
    "FIG01_PNG_V3": P2 + "/figures/fig01_study_area_v3.png",                                # current: strip keys from 37.65° E, lagoon diamond from lagoon_flag_pre_g1, full sea names, open straits
    "FIG01_PDF_V3": P2 + "/figures/fig01_study_area_v3.pdf",                                # vector, land rasters at 300 dpi with the straits open, Arial embedded
    "FIG01_NOTES_V3": P2 + "/figures/fig01_study_area_v3_notes.md",                         # factual content note written by script 84 (no caption)
    "FIG01_CHECKS_V3": P2 + "/review/p2_fig_checks_fig01_v3.csv",                           # script 83 report of the three v3 files
    "FIG02_VALUES_V4": P2 + "/tables/p2_fig02_water_level_components_values_v4.csv",        # same rows as v3; figure v4 changed the drawing only
    "FIG02_VALUES_V4_META": P2 + "/tables/p2_fig02_water_level_components_values_v4_meta.json",
    "FIG02_PNG_V4": P2 + "/figures/fig02_water_level_components_v4.png",                    # current: thin lines 0.45 pt at 60 %, Sea of Marmara in full on the map, open straits
    "FIG02_PDF_V4": P2 + "/figures/fig02_water_level_components_v4.pdf",
    "FIG02_NOTES_V4": P2 + "/figures/fig02_water_level_components_v4_notes.md",
    "FIG02_CHECKS_V4": P2 + "/review/p2_fig_checks_fig02_v4.csv",                           # script 83 report of the three v4 files
    "FIGS_PAIRING_SCREEN_PNG_V3": P2 + "/figures/figS_pairing_and_screen_v3.png",           # current: ticks 26 to 44° E, key clearances, Qualifying station, white class edges, open straits
    "FIGS_PAIRING_SCREEN_PDF_V3": P2 + "/figures/figS_pairing_and_screen_v3.pdf",
    "FIGS_PAIRING_SCREEN_NOTES_V3": P2 + "/figures/figS_pairing_and_screen_v3_notes.md",
    "FIGS_PAIRING_SCREEN_CHECKS_V3": P2 + "/review/p2_fig_checks_figS_pairing_and_screen_v3.csv", # script 83 report of the three v3 files
    "FIGS_WORKFLOW_FACTS": P2 + "/tables/p2_figS_workflow_facts_v1.csv",                    # every number drawn in figS_workflow v2 (key, value, type, source, detail)
    "FIGS_WORKFLOW_PNG_V2": P2 + "/figures/figS_workflow_v2.png",                           # current: screen rule with the 0.5 m floor, colour-vision-safe fills, short box text
    "FIGS_WORKFLOW_PDF_V2": P2 + "/figures/figS_workflow_v2.pdf",
    "FIGS_WORKFLOW_NOTES_V2": P2 + "/figures/figS_workflow_v2_notes.md",
    "FIGS_WORKFLOW_CHECKS_V2": P2 + "/review/p2_fig_checks_figS_workflow_v2.csv",           # script 83 report of the three v2 files
    "P2_FIGSTYLE_PREV_FIGFIX": P2 + "/code/_prev/p2_figstyle_pre_figfix_2026-09-11.py",     # style layer before the lagoon flag fix
    "P2_MAP_HELPERS_PREV_FIGFIX": P2 + "/code/_prev/p2_map_helpers_pre_figfix_2026-09-11.py", # map helpers before the land raster and strait fix
    # Blocking-item round of the analysis code (12 September 2026; previous version code/_prev/p2_config_pre_blockingfix_2026-09-12.py)
    "COMPUTE_PLAN_G1_V2": P2 + "/code/p2_compute_plan_g1_v2_2026-09-12.json",     # plan K1 with the inner-null lever (B3); v1 kept unchanged
    "CODE_REPRO_AUDIT_V1": P2 + "/review/p2_code_repro_audit_v1.md",              # reproducibility and house-rules audit report (written 12 September)
    "MK_CALIBRATION_V1": P2 + "/review/p2_mann_kendall_calibration_v1.md",        # Monte Carlo calibration of the block bootstrap (B5)
    "MK_CALIBRATION_CSV_V1": P2 + "/review/p2_mann_kendall_calibration_v1.csv",   # the measured sizes behind that report
    "MK_CALIBRATION_CODE": P2 + "/code/mk_calibration_2026-09-12",                # byte copy of the calibration script (no script number)
    "BLOCKING_ITEMS_CLOSED": P2 + "/review/p2_code_blocking_items_closed_2026-09-12.md",   # the six items with their evidence
    "SPEC_R8_AMENDMENTS": P2 + "/review/p2_spec_r8_amendments_2026-09-12.md",     # the exact spec sentences revision r8 needs
    "BLOCKING_ITEMS_LOG": P2 + "/logs/p2_code_blocking_items_2026-09-12.log",     # timestamped log of the round
    # Records round (14 September 2026; previous version code/_prev/p2_config_pre_r8records_2026-09-14.py)
    "SPEC_R8": P2 + "/design_spec_paper2_2026-09-11_r8.md",                       # pre-run decisions and corrections revision (r7 kept unchanged)
    "SPEC_R8_CODE": P2 + "/code/spec_r8_2026-09-14",                              # writers of r8 and plan v3 (dated folder, no script number)
    "COMPUTE_PLAN_G1_V3": P2 + "/code/p2_compute_plan_g1_v3_2026-09-14.json",     # plan K1 with the inner-null cost measured again (v1, v2 kept)
    "R8_RECORDS_LOG": P2 + "/logs/p2_spec_r8_records_2026-09-14.log",             # timestamped log of the records round
    "PYTEST_INI_TESTS": P2 + "/code/p2lib/tests/pytest.ini",                      # keeps the pytest cache provider off for the plain command
    # Verification-fix round (14 September 2026; previous version code/_prev/p2_config_pre_verifyfix_2026-09-14.py)
    "MK_CALIBRATION_V2": P2 + "/review/p2_mann_kendall_calibration_v2.md",        # calibration record with the Wilks (1997) adaptive length (v1 kept)
    "MK_CALIBRATION_CSV_V2": P2 + "/review/p2_mann_kendall_calibration_v2.csv",   # the measurements of this round (sizes and paired differences)
    "MK_CALIBRATION_CODE_V3": P2 + "/code/mk_calibration_2026-09-14",             # calibration script v3 (dated folder, no script number)
    "SPEC_R9": P2 + "/design_spec_paper2_2026-09-11_r9.md",                       # verification corrections revision (r8 kept unchanged)
    "SPEC_R9_CODE": P2 + "/code/spec_r9_2026-09-14",                              # writer of r9 (dated folder, no script number)
    "VERIFY_FIXES_LOG": P2 + "/logs/p2_verify_fixes_2026-09-14.log",              # timestamped log of the verification-fix round
    # Readiness record v2 (14 September 2026; previous version code/_prev/p2_config_pre_codereadyv2_2026-09-14.py)
    "COMPUTE_PLAN_G1_V4": P2 + "/code/p2_compute_plan_g1_v4_2026-09-14.json",     # plan K1 v4: the author's inner-null count recorded (v1 to v3 kept)
    "COMPUTE_PLAN_G1_V5": P2 + "/code/p2_compute_plan_g1_v5_2026-09-25.json",     # gate G2 (25 September 2026): plan K1 v5, the author's count 1,000 (v1 to v4 kept)
    "CODE_READY_V2_CODE": P2 + "/code/codeready_v2_2026-09-14",                   # writer of plan v4 (dated folder, no script number)
    "CODE_READINESS_V2": P2 + "/review/p2_code_readiness_v2.md",                  # readiness record v2 (v1 kept unchanged)
    "CODE_READINESS_V2_LOG": P2 + "/logs/p2_code_readiness_v2.log",               # timestamped log of the readiness record v2 stage
    "README_PRE_CODEREADY_V2": P2 + "/review/README_pre_codeready_v2_2026-09-12.md",   # copy of README.md before the Status update
    # Gate G2 (25 September 2026; previous version code/_prev/p2_config_prev_g2planv5.py)
    "PLAN_V5_WRITER": P2 + "/code/108_p2_plan_v5_inner_null_author.py",           # writer of plan v5 (reads plan v4, never overwrites)
    "PLAN_V5_LOG": P2 + "/logs/108_p2_plan_v5_inner_null_author.log",             # timestamped log of the plan v5 writer
    "SPEC_R11": P2 + "/design_spec_paper2_2026-09-11_r11.md",                     # Gate G2 decision revision (r10 kept unchanged)
    "ERRATUM_PLAN_V4_RESOLVED": P2 + "/review/erratum_plan_v4_inner_null_resolved_2026-09-25.md",   # how the v4 label erratum was resolved
    "RUN_REAL_P3_CMD": P2 + "/code/run_real_p3_2026-09-25.cmd",                   # real P3 run (driver 80), started by the orchestrator only
}

# ------------------------------------------------------------------------------------------------ shared constants (spec r3)
N_STATIONS_GTSM = 43119
DATES_GTSM = ("1980-01-01", "2024-12-31")          # 16,437 UTC days
SPIKE_DATES = ("1997-04-22", "2001-01-27")         # spec 3.1 detected artefact dates (the screen itself is P1 work, not applied here)
EXPORT_UPLAND_MIN_KM2 = 500.0
SEA_LIKE_MAX_KM = 50.0                             # sea-like outlet: nearest GTSM station within 50 km (script 67)
PAIR_RADIUS_KM = 25.0                              # P3 radius and the distant-pairing threshold
EARTH_DIAMETER_KM = 12742.0                        # haversine of scripts 67 and 68
SEAS = ("Black Sea", "Marmara", "Aegean", "Mediterranean")


def sea_r2(lat, lon):
    """r2 coordinate rule of spec 2.4 (D2), identical to sea_of() in script 68."""
    if lat >= 41.12 or (lat >= 40.85 and lon >= 30.0):
        return "Black Sea"
    if 40.0 <= lat < 41.12 and 26.3 <= lon < 30.0 and lat < 40.04 + 0.81 * (lon - 26.18):
        return "Marmara"
    if lon < 28.3:
        return "Aegean"
    return "Mediterranean"


# ------------------------------------------------------------------------------------------------ helpers
def expand(name):
    """All paths of a year or month pattern."""
    p, a, b, _ = PATTERNS[name]
    return [p % k for k in range(a, b + 1)]


def check_paths(include_optional=True):
    """[(name, path, kind, required, group, exists)] for every registered path and every expanded pattern path."""
    rows = []
    for n, (p, kind, req, grp) in PATHS.items():
        if not req and not include_optional:
            continue
        ok = os.path.isdir(p) if kind == "dir" else os.path.isfile(p)
        rows.append((n, p, kind, req, grp, ok))
    for n, (_, a, b, grp) in PATTERNS.items():
        for p in expand(n):
            rows.append((n, p, "file", True, grp, os.path.isfile(p)))
    return rows


def require(*names):
    """Raise FileNotFoundError unless every named path (or every path of a named pattern) exists; return the paths."""
    out, missing = [], []
    for n in names:
        if n in PATTERNS:
            ps = expand(n)
            missing += [p for p in ps if not os.path.isfile(p)]; out.append(ps)
        else:
            p, kind, _, _ = PATHS[n]
            ok = os.path.isdir(p) if kind == "dir" else os.path.isfile(p)
            if not ok:
                missing.append(p)
            out.append(p)
    if missing:
        raise FileNotFoundError("missing this study inputs: %s" % missing)
    return out if len(out) != 1 else out[0]


def fresh(path):
    """House rule: never overwrite. Return path if free, else the first free <stem>_rN<ext> with N >= 2."""
    stem, ext = os.path.splitext(path); k = 2
    while os.path.exists(path):
        path = "%s_r%d%s" % (stem, k, ext); k += 1
    return path


def landmask_paths(source=None):
    """(source, gebco_nc, emodnet_tif) for source 'original' (default, LANDMASK_SOURCE_DEFAULT) or 'copy' (the archive in data/landmask).
    The two sources are byte-identical (data/landmask/MANIFEST.csv), so the mask does not depend on the choice (r6 check)."""
    s = LANDMASK_SOURCE_DEFAULT if source is None else source
    if s not in LANDMASK_SOURCE_KEYS:
        raise ValueError("land-mask source must be one of %s, not %r" % (sorted(LANDMASK_SOURCE_KEYS), s))
    kg, ke = LANDMASK_SOURCE_KEYS[s]
    return s, PATHS[kg][0], PATHS[ke][0]


def load_landmask(bbox=None, source=None):
    """Land mask of this study through the loader code/p2_coastmask.py: (glat, glon, land) for bbox, default COASTMASK_BBOX, built from the
    source of landmask_paths(source). For that box it equals the MERRA2_LND module and its cache (script 78,
    data/landmask/landmask_checks_v1.json; both sources rechecked in data/landmask/landmask_checks_v2.json)."""
    if CODE not in sys.path:
        sys.path.insert(0, CODE)
    import p2_coastmask
    return p2_coastmask.load_mask(COASTMASK_BBOX if bbox is None else bbox, source=source)


def logger(logfile):
    """Return log(msg): prints and appends '[YYYY-MM-DD HH:MM:SS] msg' to logfile (UTF-8)."""
    def log(msg):
        line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
        print(line, flush=True)
        with open(logfile, "a", encoding="utf-8") as f:
            f.write(line + "\n")
    return log


if __name__ == "__main__":
    strict = "--strict" in sys.argv
    log = logger(LOGS + "/p2_config.log")
    rows = check_paths()
    log("=== p2_config path check (%s)" % ("strict: optional paths count" if strict else "required paths count"))
    n_pat = {}
    for n, p, kind, req, grp, ok in rows:
        if n in PATTERNS:
            n_pat.setdefault(n, [0, 0]); n_pat[n][0] += 1; n_pat[n][1] += int(ok)
            if not ok:
                log("MISSING %-26s %s" % (n, p))
            continue
        log("%-7s %-8s %-26s %-44s %s" % ("ok" if ok else "MISSING", "required" if req else "optional", n, grp, p))
    for n, (tot, good) in n_pat.items():
        log("%-7s %-8s %-26s %d of %d files (%s)" % ("ok" if good == tot else "MISSING", "required", n, good, tot, PATTERNS[n][0]))
    bad_req = [r for r in rows if r[3] and not r[5]]
    bad_opt = [r for r in rows if not r[3] and not r[5]]
    log("=== done: %d paths checked, %d required missing, %d optional missing" % (len(rows), len(bad_req), len(bad_opt)))
    sys.exit(1 if (bad_req or (strict and bad_opt)) else 0)
