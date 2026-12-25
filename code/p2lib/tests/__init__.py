"""p2lib.tests  Test package of the this study library (compound flood drivers at the river mouths of Türkiye).

Purpose
  Package marker of the independent test modules of p2lib: test_events.py, test_inference.py, test_marginals_copulas.py,
  test_jrp.py and test_runner.py, with fixtures/ for small synthetic files and run_all_tests.py as the aggregate standalone entry
  point. This file imports nothing, so a broken test module never blocks the others.

Spec sections covered by the modules of this package
  4.1 and 4.2 (events, thresholds, declustering, one-to-one joint events, adjustments, lags, tau, chi; test_events.py), 4.3 and the
  count-based parts of 4.7 and RQ5 (nulls, local p, field tests, pooling, contrasts, power, trends; test_inference.py), 4.4 and 4.5
  (marginals, threshold selection, copulas, tail class, goodness of fit; test_marginals_copulas.py), 4.6 and the model-based part of
  4.7 (joint return periods, amplification, nonstationary POT; test_jrp.py), 4.8, 4.9, sections 0, 6 and 8 (grid, levers, seeds,
  chunks, gates, table schemas; test_runner.py).

Inputs
  None at import. The modules build their own synthetic series (test_runner.py through the generator of
  code/82_p2_synthetic_bench.py under runner.BENCH_ROOT_DEFAULT: the session scratch folder while it exists, else the durable root
  bench/ inside the workspace); the real series is opened only through p2lib.runner.inspect_structure, which returns keys, dtypes,
  shapes, mask sums and NaN counts and never a value.

Outputs
  None at import. The modules append their check lines to logs/p2lib_tests_<module>.log and write nothing under tables/.

Usage
  cd <P2_ROOT>
  PYTHONDONTWRITEBYTECODE=1 python -m pytest code/p2lib/tests -q -p no:cacheprovider
                                                         (the design's command; pytest 9.1.1 installed 12 September 2026.
                                                          The two flags keep pytest from writing .pyc files and a
                                                          .pytest_cache folder inside the workspace)
  python -B code/p2lib/tests/run_all_tests.py            (aggregate standalone runner, the fallback without pytest)
  python -B code/p2lib/tests/test_runner.py              (one module through its own standalone runner)
  pytest.ini beside this file sets addopts = -p no:cacheprovider, so the plain form python -m pytest code/p2lib/tests -q writes no
  .pytest_cache either; p2lib/__init__.py sets the no-bytecode and numba cache rules before any library module imports numba. The
  plain form still writes one file, code/p2lib/__pycache__/__init__.cpython-314.pyc, because Python writes the bytecode of the
  package before its first line runs; PYTHONDONTWRITEBYTECODE=1 (or python -B) prevents that, so the flagged form above stays the
  documented one. In a later session the same commands run unchanged; P2_SCRATCH may name that session's scratch folder.

Schedule D9: synthetic data only. No dependence statistic, copula, joint return period or validation statistic is computed on the
real series here, and no test writes into tables/. That is a property of the test suite and not a schedule block: D9 is met from
11 September 2026, the date the author reported the companion reconstruction submission (design_spec_paper2_2026-09-11_r7.md, recorded again in
r8; record p2_config.D9). The suite stays synthetic because a test needs a known truth.

Created 11 September 2026 (P2 code build); docstring completed 12 September 2026 (audit fix; previous version
code/_prev/p2lib_tests_init_pre_auditfix_2026-09-12.py); D9 wording and the pytest line updated in the blocking-item round of
12 September 2026 (previous version code/_prev/p2lib_tests_init_pre_blockingfix_2026-09-12.py); synthetic root, pytest.ini and
cache lines added in the records round of 14 September 2026 (previous version
code/_prev/p2lib_tests_init_pre_r8records_2026-09-14.py).
"""
