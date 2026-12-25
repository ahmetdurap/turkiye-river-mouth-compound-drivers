"""run_all_tests.py  Aggregate standalone runner of the p2lib test suite (this study, compound flood drivers at the river mouths of
Türkiye).

Purpose
  One reproducible command for the whole suite in an interpreter without pytest. The verification step of the code design
  (review/p2_code_design_v2.md section 10 item 1) names "python -m pytest code/p2lib/tests -q"; pytest is not installed in this
  interpreter (python 3.14.7 answers "No module named pytest") and installing it would change the interpreter, so this script runs
  each test module through the standalone runner that every module already carries, in a subprocess, and reports one summary. It is
  the second entry point named in the audit, kept beside the pytest form rather than replacing it: when pytest is installed later,
  the design's command works unchanged on the same test functions.

Spec sections covered
  The union of the modules it runs (4.1 to 4.9, sections 0, 6 and 8 through test_runner.py); this file itself implements no
  statistic.

Inputs
  code/p2lib/tests/test_events.py, test_inference.py, test_marginals_copulas.py, test_jrp.py, test_runner.py. Synthetic data only
  (a test needs a known truth; D9 itself is met, p2_config.D9 (wording of the records round, 14 September 2026; previous version in code/_prev)): the modules build their own series and open the real file only through runner.inspect_structure.

Outputs
  A summary on stdout and in logs/p2lib_tests_all.log (module, exit code, seconds, the tail of its own summary line). The modules
  keep writing their own logs/p2lib_tests_<module>.log. Nothing is written under tables/.

Usage
  cd <P2_ROOT>
  python -B code/p2lib/tests/run_all_tests.py [--modules runner,events] [--fast] [--timeout 7200]
  Exit code 0 when every module returns 0, else 1.

Created 12 September 2026 (audit fix round).
"""
import os
import sys

sys.dont_write_bytecode = True                                     # audit fix A3: no .pyc inside the workspace
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import argparse  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402

_CODE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _CODE not in sys.path:
    sys.path.insert(0, _CODE)
import p2_config as C  # noqa: E402

os.environ.setdefault("NUMBA_CACHE_DIR", C.NUMBA_CACHE)
os.makedirs(C.NUMBA_CACHE, exist_ok=True)

MODULES = ("events", "inference", "marginals_copulas", "jrp", "runner")
LOG = C.logger(C.LOGS + "/p2lib_tests_all.log")


def main(argv=None):
    ap = argparse.ArgumentParser(description="aggregate standalone runner of the p2lib tests (pytest not required)")
    ap.add_argument("--modules", default=",".join(MODULES))
    ap.add_argument("--fast", action="store_true", help="sets P2_FAST=1 for the modules that read it (test_inference.py)")
    ap.add_argument("--timeout", type=int, default=7200)
    args = ap.parse_args(sys.argv[1:] if argv is None else argv)
    names = [m.strip() for m in args.modules.split(",") if m.strip()]
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1", NUMBA_CACHE_DIR=C.NUMBA_CACHE)
    if args.fast:
        env["P2_FAST"] = "1"
    LOG("=== aggregate test run start: %s" % ", ".join(names))
    rows, failed = [], 0
    for name in names:
        path = os.path.join(C.CODE, "p2lib", "tests", "test_%s.py" % name)
        if not os.path.exists(path):
            LOG("test_%s.py not found; skipped" % name)
            continue
        t0 = time.time()
        p = subprocess.run([sys.executable, "-B", path], capture_output=True, text=True, env=env, cwd=C.P2, timeout=args.timeout)
        dt = time.time() - t0
        tail = [ln for ln in (p.stdout or "").strip().split("\n") if ln.strip()]
        summary = tail[-1] if tail else ""
        rows.append((name, p.returncode, dt, summary))
        failed += int(p.returncode != 0)
        LOG("test_%s.py: exit %d in %.1f s: %s" % (name, p.returncode, dt, summary))
        if p.returncode != 0:
            for ln in tail[-25:]:
                LOG("  test_%s.py: %s" % (name, ln))
    print("\n%-22s %-6s %-9s %s" % ("module", "exit", "seconds", "summary"))
    for name, rc, dt, summary in rows:
        print("%-22s %-6d %-9.1f %s" % (name, rc, dt, summary))
    LOG("=== aggregate test run done: %d modules, %d failed" % (len(rows), failed))
    print("\n%d modules, %d failed" % (len(rows), failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
