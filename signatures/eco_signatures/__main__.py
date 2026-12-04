"""Signature analysis (stage 3): ``python -m eco_signatures <command> [--workers N]``.

  check      load and verify every library export (read-only adapter and the library's own audit; seconds)
  analyse    compute every entry's signatures -> results/signatures.json
  controls   targeted additions (not version 1), from results/signatures.json and the runs in signatures/runs:
             unlisted-pole root checks (rootcheck), source/observer controls (controls) and the packet-local
             analysis of the long QH record (qhlong) -> results/unlisted_poles.json, controls.json,
             qh_long_packets.json.  Refuses a signatures.json from other rules, version or code
  all        analyse, then controls: every stage-3 result regenerated from the raw inputs
  verify     regenerate the four results listed in COMPARED from the raw inputs into a temporary folder (``all``) and
             compare each with the stored file value by value (numbers to relative tolerance 1e-9; eco_signatures.
             compare); generation timestamps are excluded, and the sha256 of a compared file (which changes with its
             timestamp) is matched to its regenerated counterpart; exit status 1 on any difference

The atlas, its claims and the figures (stage 4) are built from these results by ``python -m eco_atlas``.
ECO_SIGNATURES_OUTPUT=<folder> writes results/ under <folder> instead (verify uses it).  Needs the repository
installed in editable mode (``python -m pip install -e .`` at the repository root).
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

COMMANDS = ("check", "analyse", "controls", "all", "verify")
STAGE4 = ("atlas", "figures")
COMPARED = ("signatures.json", "unlisted_poles.json", "controls.json", "qh_long_packets.json")


def _targeted(lib=None) -> None:
    from . import adapter, controls, paths, qhlong, rootcheck
    sig_path = paths.RESULTS / "signatures.json"
    raw = sig_path.read_bytes()
    rootcheck.run(sig_path)
    if lib is None:
        lib = adapter.load_library(run_library_audit=False, only=sorted(set(controls.B0.values())))
    controls.run(lib, json.loads(raw), hashlib.sha256(raw).hexdigest())
    qhlong.analyse()
    print("results/unlisted_poles.json, controls.json, qh_long_packets.json written")


def compared_files(stored: Path, regenerated: Path) -> list:
    """[(label, stored file, regenerated file)] of the stage-3 results that verify compares."""
    return [(f"results/{n}", Path(stored) / n, Path(regenerated) / n) for n in COMPARED]


def _verify(workers: int) -> int:
    from . import compare, paths
    tmp = Path(tempfile.mkdtemp(prefix="eco-signatures-verify-"))
    env = dict(os.environ, ECO_SIGNATURES_OUTPUT=str(tmp), PYTHONDONTWRITEBYTECODE="1")
    print(f"regenerating the stage-3 results from the raw inputs into {tmp}", flush=True)
    r = subprocess.run([sys.executable, "-m", "eco_signatures", "all", "--workers", str(workers)], env=env)
    if r.returncode:
        print(f"regeneration failed (exit status {r.returncode})")
        return 1
    bad = compare.compare_outputs(compared_files(paths.RESULTS, tmp / "results"))
    print("verify:", "every stored stage-3 result reproduces from the raw inputs" if not bad else
          f"{bad} file(s) differ")
    return 1 if bad else 0


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] in STAGE4:
        print(f"'{argv[0]}' is stage 4: python -m eco_atlas {argv[0]} (signature-atlas/)")
        return 2
    if not argv or argv[0] not in COMMANDS:
        print(__doc__)
        return 2
    from . import paths
    problems = paths.checkout_problems()
    if problems:
        print("cannot run:", *problems, sep="\n  ")
        return 2
    cmd = argv[0]
    workers = int(argv[argv.index("--workers") + 1]) if "--workers" in argv else 1
    if cmd == "verify":
        return _verify(workers)
    from . import adapter
    lib = None
    if cmd == "check":
        lib = adapter.load_library()
        for e in lib.entries.values():
            print(f"{e.entry_id:26s} {e.state:13s} {len(e.checks)} checks passed")
        print(lib.cross_checks)
        return 0
    if cmd in ("analyse", "all"):
        from . import signatures
        lib = adapter.load_library()
        signatures.analyse_library(lib, workers=workers)
        print("results/signatures.json written")
    if cmd in ("controls", "all"):
        _targeted(lib)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
