"""Repository layout and the write guard.

The analysis reads ``response-library/`` and never writes into it or into ``baseline/``.  Every output
goes through :func:`assert_writable`, which accepts only paths under ``signatures/results``,
``signature-atlas`` or an explicitly allowed extra root (tests use a temporary directory).
"""
from __future__ import annotations

from pathlib import Path

PACKAGE_ROOT = Path(__file__).resolve().parent
STAGE_ROOT = PACKAGE_ROOT.parent                    # signatures/
REPO_ROOT = STAGE_ROOT.parent                       # Echoes-of-ECOs/
LIBRARY_ROOT = REPO_ROOT / "response-library"
LIBRARY_RESULTS = LIBRARY_ROOT / "results"
CATALOGUE = LIBRARY_RESULTS / "catalogue.json"
ENTRIES_INDEX = LIBRARY_RESULTS / "entries-index.json"
ENTRIES_DIR = LIBRARY_RESULTS / "entries"
BASELINE = REPO_ROOT / "baseline"
RESULTS = STAGE_ROOT / "results"
ATLAS = REPO_ROOT / "signature-atlas"
EXTRA_RUNS = STAGE_ROOT / "runs"                    # targeted additional simulations (not version 1)

PROTECTED = (BASELINE, LIBRARY_ROOT)


class ForbiddenWrite(PermissionError):
    pass


def assert_writable(path, extra_roots=()) -> Path:
    """Return the resolved path if it may be written; raise ForbiddenWrite otherwise."""
    p = Path(path).resolve()
    for protected in PROTECTED:
        if p == protected.resolve() or protected.resolve() in p.parents:
            raise ForbiddenWrite(f"refusing to write under {protected}: {p}")
    allowed = [RESULTS, ATLAS, EXTRA_RUNS, *[Path(r) for r in extra_roots]]
    if not any(p == a.resolve() or a.resolve() in p.parents for a in allowed):
        raise ForbiddenWrite(f"refusing to write outside the analysis output folders: {p}")
    return p
