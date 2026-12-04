"""Layout and write guard of the signature atlas (stage 4).

The atlas reads the stage-3 results (``eco_signatures.paths.RESULTS``, i.e. ``signatures/results``) and the raw inputs
they record, and writes only its own outputs: ``atlas.json``, ``atlas_entries.csv``, ``CLAIMS.md`` and ``figures/``
in ``signature-atlas/`` (or under ECO_ATLAS_OUTPUT).  :func:`assert_writable` refuses anything under ``baseline/``,
``response-library/`` or ``signatures/`` (the stage-3 code, results and raw runs) and anything that is not one of
those outputs (the atlas code and tests in this folder included).
"""
from __future__ import annotations

import os
from pathlib import Path

from eco_signatures import paths as stage3

PACKAGE_ROOT = Path(__file__).resolve().parent
ATLAS_ROOT = PACKAGE_ROOT.parent                    # signature-atlas/
# ECO_ATLAS_OUTPUT=<folder> writes the atlas outputs under <folder> instead (``python -m eco_atlas verify`` rebuilds
# into a temporary folder this way); the stage-3 inputs never move (ECO_SIGNATURES_OUTPUT redirects those).
_OUTPUT = os.environ.get("ECO_ATLAS_OUTPUT")
ATLAS = Path(_OUTPUT).resolve() if _OUTPUT else ATLAS_ROOT
OUTPUT_FILES = ("atlas.json", "atlas_entries.csv", "CLAIMS.md")
OUTPUT_DIRS = ("figures",)

ForbiddenWrite = stage3.ForbiddenWrite


def protected() -> tuple:
    """The folders stage 4 never writes under: the frozen baseline, the response library and all of stage 3."""
    return stage3.BASELINE, stage3.LIBRARY_ROOT, stage3.STAGE_ROOT


def assert_writable(path, extra_roots=()) -> Path:
    """Return the resolved path if it is an atlas output (or under an explicitly allowed extra root); raise
    ForbiddenWrite otherwise."""
    p = Path(path).resolve()
    for root in protected():
        r = Path(root).resolve()
        if p == r or r in p.parents:
            raise ForbiddenWrite(f"refusing to write under {root}: {p}")
    out = Path(ATLAS).resolve()
    dirs = [out / d for d in OUTPUT_DIRS] + [Path(r).resolve() for r in extra_roots]
    if p in [out / f for f in OUTPUT_FILES] or any(p == d or d in p.parents for d in dirs):
        return p
    raise ForbiddenWrite(f"refusing to write anything but the atlas outputs: {p}")


def checkout_problems() -> list:
    """Why this checkout cannot build the atlas as published (empty list: it can): the stage-3 package must be this
    checkout's (its results are the atlas's inputs), and so must the frozen library it reads."""
    want = (ATLAS_ROOT.parent / "signatures").resolve()
    out = []
    if Path(stage3.STAGE_ROOT).resolve() != want:
        out.append(f"eco_signatures is imported from {stage3.STAGE_ROOT}, not from this checkout's {want}: reinstall "
                   f"this checkout with `python -m pip install -e .` from {ATLAS_ROOT.parent}")
    return out + stage3.checkout_problems()
