"""Comparison of regenerated outputs with the stored ones: the ``verify`` and ``compare DIR`` commands of both stages
(``python -m eco_signatures`` for the stage-3 results, ``python -m eco_atlas`` for the atlas) and the atlas's
read-only ``audit``.

JSON is compared value by value and CSV field by field (numbers to relative tolerance REL_TOL), text line by line,
and a figure PNG by its bytes, else by its decoded pixels, which must be equal.  Generation timestamps are excluded
(VOLATILE; lines containing "generated" in text), and the sha256 of a compared file, which changes with its
timestamp, is matched to its regenerated counterpart (hash pairs).  Nothing here is analysis: it computes no stored
value (left out of paths.code_sha256).
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import re
from pathlib import Path

VOLATILE = {"generated_utc"}
REL_TOL = 1e-9
HASH_MIN = 12                       # shortest hex prefix treated as an abbreviated file hash
HEX = re.compile(r"[0-9a-f]{%d,64}" % HASH_MIN)


def _same_hash(a: str, b: str, pairs) -> bool:
    """a (stored) and b (regenerated) are the hashes, or equal-length prefixes, of one compared file's two versions."""
    return len(b) >= HASH_MIN and len(a) == len(b) and any(r.startswith(b) and s.startswith(a) for s, r in pairs)


def _map_hashes(text: str, pairs) -> str:
    """Regenerated text with every (abbreviated) regenerated file hash replaced by the stored file's hash."""
    def sub(m):
        tok = m.group(0)
        hit = [s for s, r in pairs if r.startswith(tok)]
        return hit[0][:len(tok)] if hit else tok
    return HEX.sub(sub, text)


def _num(x: str):
    try:
        v = float(x)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def _close(a: float, b: float):
    """None when a and b agree to REL_TOL, else the relative difference."""
    if a == b:
        return None
    rel = abs(a - b) / max(abs(a), abs(b))
    return None if (math.isfinite(rel) and rel <= REL_TOL) else rel


def _diff(a, b, where: str, out: list, pairs=()) -> None:
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in VOLATILE:
                continue
            if k not in a or k not in b:
                out.append((f"{where}.{k}", "missing in " + ("stored" if k not in a else "regenerated"), None))
            else:
                _diff(a[k], b[k], f"{where}.{k}", out, pairs)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((where, f"length {len(a)} vs {len(b)}", None))
        for i, (x, y) in enumerate(zip(a, b)):
            _diff(x, y, f"{where}[{i}]", out, pairs)
    elif isinstance(a, float) or isinstance(b, float):
        if not (isinstance(a, (int, float)) and isinstance(b, (int, float))) or isinstance(a, bool) or isinstance(b, bool):
            out.append((where, f"{a!r} vs {b!r}", None))
        else:
            rel = _close(a, b)
            if rel is not None:
                out.append((where, f"{a!r} vs {b!r}", rel))
    elif isinstance(a, str) and isinstance(b, str) and a != b and _same_hash(a, b, pairs):
        return
    elif a != b or type(a) is not type(b):
        out.append((where, f"{a!r} vs {b!r}", None))


def _diff_csv(old: str, new: str, name: str, out: list, pairs=()) -> None:
    a, b = list(csv.reader(io.StringIO(old))), list(csv.reader(io.StringIO(_map_hashes(new, pairs))))
    if len(a) != len(b):
        out.append((name, f"{len(a)} vs {len(b)} rows", None))
    for i, (ra, rb) in enumerate(zip(a, b)):
        if len(ra) != len(rb):
            out.append((f"{name}:{i + 1}", f"{len(ra)} vs {len(rb)} fields", None))
            continue
        for j, (x, y) in enumerate(zip(ra, rb)):
            if x == y:
                continue
            nx, ny = _num(x), _num(y)
            rel = None if nx is None or ny is None else _close(nx, ny)
            if nx is None or ny is None or rel is not None:
                col = a[0][j] if j < len(a[0]) else str(j)
                out.append((f"{name}:{i + 1}:{col}", f"{x!r} vs {y!r}", rel))


def _diff_text(old: str, new: str, name: str, out: list, pairs=()) -> None:
    keep = lambda s: [x for x in s.splitlines() if "generated" not in x]
    a, b = keep(old), keep(_map_hashes(new, pairs))
    out += [(f"{name}:{i + 1}", f"{x!r} vs {y!r}", None) for i, (x, y) in enumerate(zip(a, b)) if x != y]
    if len(a) != len(b):
        out.append((name, f"{len(a)} vs {len(b)} lines", None))


def _diff_png(old: Path, new: Path, name: str, out: list) -> str:
    """A figure: identical bytes, else identical pixels (decoded RGBA arrays equal), else a difference (also when
    either file does not decode as an image)."""
    if old.read_bytes() == new.read_bytes():
        return "identical"
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import image
    try:
        a, b = image.imread(str(old)), image.imread(str(new))
    except Exception as exc:                 # noqa: BLE001 - a figure that does not decode differs
        out.append((name, f"not a readable image ({type(exc).__name__}: {exc})", None))
        return "unreadable"
    if a.shape != b.shape:
        out.append((name, f"image shape {a.shape} vs {b.shape}", None))
    elif not (a == b).all():
        out.append((name, f"{int((a != b).any(axis=-1).sum())} pixels differ", None))
    return "identical pixels (bytes differ)"


def compare_outputs(files, pairs=()) -> int:
    """Compare each (label, stored file, regenerated file) of ``files``; print one line per file (and up to 20
    differing values); return the number of files that differ (a missing file differs).  ``pairs``: further (stored
    sha256, regenerated sha256) of files that are not compared here but whose hashes the outputs record (the stage-3
    results of a rebuilt atlas, raw-run files that were regenerated: ``compare`` of either stage)."""
    files = [(label, Path(old), Path(new)) for label, old, new in files]
    pairs = {(hashlib.sha256(o.read_bytes()).hexdigest(), hashlib.sha256(r.read_bytes()).hexdigest())
             for _, o, r in files if o.exists() and r.exists()} | set(pairs)
    bad = 0
    for label, old, new in files:
        if not old.exists() or not new.exists():
            print(f"DIFFERENT {label}: {'stored' if not old.exists() else 'regenerated'} file missing")
            bad += 1
            continue
        out: list = []
        if label.endswith(".png"):
            how = _diff_png(old, new, label, out)
            print(f"DIFFERENT {label}: {out[0][1]}" if out else f"{how} {label}")
            bad += bool(out)
            continue
        ta, tb = old.read_text(encoding="utf8"), new.read_text(encoding="utf8")
        name = label.rsplit("/", 1)[-1]
        if label.endswith(".json"):
            _diff(json.loads(ta), json.loads(tb), name, out, pairs)
        elif label.endswith(".csv"):
            _diff_csv(ta, tb, name, out, pairs)
        else:
            _diff_text(ta, tb, name, out, pairs)
        if out:
            bad += 1
            print(f"DIFFERENT {label}: {len(out)} values")
            for w, what, rel in out[:20]:
                print(f"   {w}: {what}" + ("" if rel is None else f" (relative {rel:.3g})"))
        else:
            print(f"identical {label}")
    return bad
