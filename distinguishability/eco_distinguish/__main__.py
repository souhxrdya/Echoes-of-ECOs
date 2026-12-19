"""python -m eco_distinguish {run, analyse, figures, check, cstar, cstar-record, cstar-pair, parity, dominance}

  run      compute every comparison with its uncertainty, the method variants, the source controls and the
           unknown-mass fit with its uncertainty (needs the stage-3 raw control runs in signatures/runs for a
           COMPLETE result; 25-30 minutes with --workers 7)
  analyse  recompute the derived findings of a stored results file from its own records
  figures  draw the figures from the stored results and the library (no raw runs needed)
  check    verify the stored results against the inputs, the code and a recomputation (fresh clone: nominal values;
           --raw also recomputes uncertainty records, which needs signatures/runs)
  cstar    locate C*, the GS compactness at which the dominant GS pole has WH 2.005's quality factor (pole
           only, from the frozen library's solver; writes results/cstar.json in under a minute)
  cstar-record  make the E0 record at C* with the library's own code: 11 time-domain runs (about 9 CPU-minutes),
           transfer validation, modes, reflection, catalogue entry and export (results/cstar-record/; raw runs
           in distinguishability/runs/, not tracked).  --rebuild instead runs afresh block B1's 44 jobs that stage 3
           re-ran (about 56 CPU-minutes), runs the same steps on their GS archives and compares them with the
           published GS 0.47 entry (results/cstar-record/rebuild-gs-0.47.json)
  cstar-pair  the pair (GS C*, WH 2.005) and its neighbours by the main study's computation, with the mass fitted,
           its profile, its variants and the rescaled amplitude ratios (results/cstar_pair.json; needs the
           record's raw block root and signatures/runs; about 4 minutes with --workers 7)
  --target 2.05, 2.0005 or 2.02  (cstar, cstar-record, cstar-pair) the same for that WH entry and its matched point
           C*(2.05), C*(2.0005) or C*(2.02): results/cstar-wh<r0>.json, results/cstar-record-wh<r0>/ (raw runs in
           distinguishability/runs/cstar-wh<r0>) and results/cstar_pair-wh<r0>.json
  parity   test the parity pattern of the four matched points at pole level, between and beyond the sampled WH
           throats, from the library's WH pole census and solver (results/parity.json; pole only; about
           20 minutes with --workers 8)
  dominance  which WH pole dominates the late response at seven throats between the sampled ones: the library's E0
           record at each, made with its own code (12 time-domain jobs, about 28 CPU-minutes, transfer validation,
           modes, catalogue entry and export; results/dominance/, raw runs in distinguishability/runs/dominance/),
           read with stage 3's analysis (results/dominance.json).  The chain is first validated on block B1's own
           archives against the published WH 2.0005 entry; no throat is run unless that passes.  --validate runs only
           the validation; --throat K makes one record (the command runs them side by side, two workers each)
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path


WORKER_THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")


def pin_worker_threads() -> dict:
    """Run the worker processes with single-threaded BLAS, as the stored results were computed, and return the setting
    they inherit.  OpenBLAS splits a dot product longer than 10,000 elements between threads, which changes its
    rounding.  Only the finest comparison grid (11,936 nodes) is that long, and where the objective is flat (the QH-BH
    valleys) the minimum located on it moves with that rounding: by at most 1.2e-12 M in tau with 2, 4 or 8 threads,
    measured on 2026-12-18; the nominal fits do not move.  Before, this setting came only from stage 2's library,
    which sets these variables when the raw-run audit imports it, so a fresh clone recomputed with every core.  numpy
    is imported first, so this process keeps its own threads and the variables bind only the workers it spawns.  A
    value already set is kept: check then allows for the difference (check._close_term)."""
    import numpy  # noqa: F401
    for key in WORKER_THREADS:
        os.environ.setdefault(key, "1")
    return {k: os.environ[k] for k in WORKER_THREADS}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m eco_distinguish", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    r.add_argument("--quick", action="store_true", help="a few pairs only (smoke test; needs --out)")
    r.add_argument("--allow-incomplete", action="store_true",
                   help="write a REFINEMENT_ONLY result when the raw control runs are missing (needs --out)")
    r.add_argument("--out", type=Path, default=None)
    an = sub.add_parser("analyse", help="recompute the derived findings of a stored results file in place")
    an.add_argument("--results", type=Path, default=None)
    f = sub.add_parser("figures")
    f.add_argument("--results", type=Path, default=None)
    f.add_argument("--out", type=Path, default=None)
    c = sub.add_parser("check")
    c.add_argument("--results", type=Path, default=None)
    c.add_argument("--raw", action="store_true", help="also recompute uncertainty records (needs signatures/runs)")
    c.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    cs = sub.add_parser("cstar", help="locate C* (RESULTS.md section 14) and write results/cstar.json")
    cs.add_argument("--out", type=Path, default=None)
    cr = sub.add_parser("cstar-record", help="make the E0 record at C* (results/cstar-record/)")
    cr.add_argument("--workers", type=int, default=4)
    cr.add_argument("--rebuild", action="store_true",
                    help="validate the steps on GS 0.47 instead (stage 3's B1 re-run against the published entry)")
    cp = sub.add_parser("cstar-pair", help="the pair (GS C*, WH 2.005) with the mass fitted (results/cstar_pair.json)")
    cp.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    cp.add_argument("--out", type=Path, default=None)
    pa = sub.add_parser("parity", help="the parity pattern at pole level (results/parity.json)")
    pa.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    pa.add_argument("--out", type=Path, default=None)
    do = sub.add_parser("dominance", help="the dominant WH pole between the sampled throats (results/dominance.json)")
    do.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    do.add_argument("--budget", type=float, default=14400., help="the library runner's budget per throat (s)")
    g = do.add_mutually_exclusive_group()
    g.add_argument("--validate", action="store_true", help="only the validation on block B1's WH 2.0005")
    g.add_argument("--throat", type=int, default=None, help="only the record at the parity grid's index K")
    for p in (cs, cr, cp):
        p.add_argument("--target", choices=("2.005", "2.05", "2.0005", "2.02"), default="2.005",
                       help="the WH entry whose dominant late Q is matched: 2.005 (C*, default), 2.05, 2.0005 or "
                            "2.02 (C*(2.05), C*(2.0005), C*(2.02))")
    a = ap.parse_args(argv)

    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    pin_worker_threads()
    if a.cmd == "run":
        from . import study
        study.run(workers=a.workers, out_file=a.out or study.RESULTS_FILE, quick=a.quick,
                  allow_incomplete=a.allow_incomplete)
        return 0
    if a.cmd == "analyse":
        from . import study
        study.reanalyse(a.results or study.RESULTS_FILE)
        return 0
    if a.cmd == "figures":
        from . import figures, study
        figures.make_all(a.results or study.RESULTS_FILE, a.out or figures.FIG_DIR)
        return 0
    if a.cmd == "check":
        from . import check, study
        ok = check.run(a.results or study.RESULTS_FILE, raw=a.raw, workers=a.workers)
        return 0 if ok else 1
    if a.cmd in ("cstar", "cstar-record", "cstar-pair"):
        from . import cstar
        t = cstar.TARGETS[a.target]
    if a.cmd == "cstar":
        cstar.write(a.out, t)
        return 0
    if a.cmd == "cstar-record":
        from . import cstar_record
        if a.rebuild and t != cstar.DEFAULT:
            ap.error("--rebuild validates the driver on GS 0.47 and serves every target; give it without --target")
        doc = cstar_record.rebuild(workers=a.workers) if a.rebuild else cstar_record.write(workers=a.workers, t=t)
        return 0 if doc.get("state") in ("PASS", "ACCEPTED_V1") else 1
    if a.cmd == "cstar-pair":
        from . import cstar_pair
        cstar_pair.write(workers=a.workers, out_file=a.out, t=t)
        return 0
    if a.cmd == "parity":
        from . import parity
        doc = parity.write(a.out, workers=a.workers)
        return 0 if all(v == "PASS" for v in doc["checks"].values()) else 1
    if a.cmd == "dominance":
        from . import dominance, whrecord
        if not dominance.b1_available():
            print("refused: " + dominance.NEEDS_B1, file=sys.stderr)
            return 1
        if a.throat is not None:
            if a.throat not in whrecord.GRID_K:
                ap.error(f"--throat takes one of {whrecord.GRID_K}")
            dominance.require_validation()
            whrecord.make_throat(a.throat, workers=a.workers, budget=a.budget)
            return 0
        if a.validate:
            return 0 if whrecord.validate(workers=a.workers)["state"] == "PASS" else 1
        dominance.write(workers=a.workers, budget=a.budget)
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
