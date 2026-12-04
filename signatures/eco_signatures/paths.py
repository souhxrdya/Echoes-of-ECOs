"""Repository layout and the write guard.

The analysis reads ``response-library/`` and never writes into it or into ``baseline/``.  Every output
goes through :func:`assert_writable`, which accepts only paths under ``signatures/results``,
``signature-atlas`` or an explicitly allowed extra root (tests use a temporary directory).
"""
from __future__ import annotations

import os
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
# ECO_SIGNATURES_OUTPUT=<folder> redirects every output to <folder>/results and <folder>/signature-atlas
# (``python -m eco_signatures verify`` regenerates into a temporary folder this way); inputs never move.
_OUTPUT = os.environ.get("ECO_SIGNATURES_OUTPUT")
RESULTS = Path(_OUTPUT).resolve() / "results" if _OUTPUT else STAGE_ROOT / "results"
ATLAS = Path(_OUTPUT).resolve() / "signature-atlas" if _OUTPUT else REPO_ROOT / "signature-atlas"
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


SOURCE_HASH = ("sha256 of the LF-normalized source (CRLF replaced by LF before hashing; line-ending independent, "
               "paths.source_sha256): on a CRLF checkout the file's raw-bytes sha256 differs")


def source_sha256(path) -> str:
    """Line-ending independent sha256 of a source file (LF-normalized): git (core.autocrlf) converts line endings on
    checkout, so the same source checked out with LF or CRLF has one published identity."""
    import hashlib
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def source_sha256_variants(path) -> set:
    """sha256 of a source file as it is, with LF and with CRLF line endings: a recorded source hash names the same
    code when it is any of these (an edited source matches none)."""
    import hashlib
    raw = Path(path).read_bytes()
    lf = raw.replace(b"\r\n", b"\n")
    return {hashlib.sha256(x).hexdigest() for x in (raw, lf, lf.replace(b"\n", b"\r\n"))}


ANALYSIS_EXCLUDE = ("atlas.py", "figures.py", "__main__.py")


def code_sha256(exclude=ANALYSIS_EXCLUDE) -> str:
    """sha256 over the analysis modules' source (names and bytes, sorted); atlas, figures and the CLI excluded.
    Stored in every computed result so that a result produced by different analysis code is detected."""
    import hashlib
    h = hashlib.sha256()
    for p in sorted(PACKAGE_ROOT.glob("*.py")):
        if p.name in exclude:
            continue
        h.update(p.name.encode())
        h.update(p.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()
