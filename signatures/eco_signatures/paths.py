"""Repository layout and the write guard of the signature analysis (stage 3).

The analysis reads ``response-library/`` and never writes into it, into ``baseline/`` or into ``signature-atlas/``
(stage 4, built from these results by ``eco_atlas``).  Every output goes through :func:`assert_writable`, which
accepts only paths under ``signatures/results``, the targeted runs in ``signatures/runs`` or an explicitly allowed
extra root (tests use a temporary directory).  The paths are those of the repository checkout this package is
imported from (an editable install, ``python -m pip install -e .`` at the repository root); :func:`checkout_problems`
says when the frozen library would be imported from elsewhere.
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
ATLAS_STAGE = REPO_ROOT / "signature-atlas"         # stage 4 (eco_atlas): read-only for this stage
# ECO_SIGNATURES_OUTPUT=<folder> redirects every output to <folder>/results (``python -m eco_signatures verify``
# regenerates into a temporary folder this way); inputs never move.
_OUTPUT = os.environ.get("ECO_SIGNATURES_OUTPUT")
RESULTS = Path(_OUTPUT).resolve() / "results" if _OUTPUT else STAGE_ROOT / "results"
EXTRA_RUNS = STAGE_ROOT / "runs"                    # targeted additional simulations (not version 1)

PROTECTED = (BASELINE, LIBRARY_ROOT, ATLAS_STAGE)


class ForbiddenWrite(PermissionError):
    pass


def assert_writable(path, extra_roots=()) -> Path:
    """Return the resolved path if it may be written; raise ForbiddenWrite otherwise."""
    p = Path(path).resolve()
    for protected in PROTECTED:
        if p == protected.resolve() or protected.resolve() in p.parents:
            raise ForbiddenWrite(f"refusing to write under {protected}: {p}")
    allowed = [RESULTS, EXTRA_RUNS, *[Path(r) for r in extra_roots]]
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


ANALYSIS_EXCLUDE = ("__main__.py", "compare.py")


def code_sha256(exclude=ANALYSIS_EXCLUDE) -> str:
    """sha256 over the analysis modules' source (names and bytes, sorted); the command line (__main__.py) and the
    output comparison of ``verify`` (compare.py) excluded, as they compute nothing that is stored.  Stored in every
    computed result so that a result produced by different analysis code is detected (the atlas code of stage 4 is
    recorded separately by eco_atlas)."""
    import hashlib
    h = hashlib.sha256()
    for p in sorted(PACKAGE_ROOT.glob("*.py")):
        if p.name in exclude:
            continue
        h.update(p.name.encode())
        h.update(p.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def checkout_problems() -> list:
    """Why this checkout cannot run the analysis as published (empty list: it can): the frozen library's package must
    be importable and imported from this checkout's ``response-library/eco_library`` (another checkout's library
    would be read silently otherwise), and the library catalogue must be present."""
    import importlib.util
    try:
        spec = importlib.util.find_spec("eco_library")
    except (ImportError, ValueError) as e:
        spec, err = None, e
    else:
        err = None
    want = (LIBRARY_ROOT / "eco_library").resolve()
    if spec is None or not spec.origin:
        return [f"the response library's package eco_library is not importable ({err or 'not installed'}): from the "
                f"repository root run `python -m pip install -e .`"]
    got = Path(spec.origin).resolve().parent
    out = []
    if got != want:
        out.append(f"eco_library would be imported from {got}, not from this checkout's {want}: reinstall this "
                   f"checkout with `python -m pip install -e .` from {REPO_ROOT}")
    if not CATALOGUE.is_file():
        out.append(f"the library catalogue {CATALOGUE} is missing")
    return out
