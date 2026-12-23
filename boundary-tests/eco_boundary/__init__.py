"""Tests of what a waveform says about the inner boundary (see ../README.md)."""
from pathlib import Path
import sys

STUDY = Path(__file__).resolve().parents[1]
ROOT = STUDY.parent
RESULTS = STUDY / "results"


def use_library():
    """Put the frozen stage packages on the import path and check that this checkout is the one imported."""
    for name in ("response-library", "signatures", "distinguishability"):
        path = str(ROOT / name)
        if path not in sys.path:
            sys.path.insert(0, path)
    import eco_library
    if ROOT not in Path(eco_library.__file__).resolve().parents:
        raise RuntimeError(f"eco_library comes from another checkout: {eco_library.__file__}")
    return eco_library
