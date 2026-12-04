"""Signature analysis and atlas: ``python -m eco_signatures <command> [--workers N]``, run from the signatures folder.

  check      load and verify every library export (read-only adapter; seconds)
  analyse    compute every entry's signatures -> results/signatures.json
  controls   targeted additions (not version 1), from results/signatures.json and the runs in signatures/runs:
             unlisted-pole root checks (rootcheck), source/observer controls (controls) and the packet-local
             analysis of the long QH record (qhlong) -> results/unlisted_poles.json, controls.json,
             qh_long_packets.json; then the atlas.  Refuses a signatures.json from other rules, version or code
  atlas      build ../signature-atlas/atlas.json, atlas_entries.csv and CLAIMS.md; refuses inputs that are stale
             with respect to each other, to the analysis code or to the raw runs (atlas.staleness)
  figures    draw ../signature-atlas/figures/*.png
  all        analyse, controls, atlas and figures: every output regenerated from the raw inputs
  verify     regenerate every output listed in COMPARED from the raw inputs into a temporary folder (``all``,
             figures included) and compare each with the stored file: JSON value by value and the CSV field by field
             (numbers to relative tolerance 1e-9), CLAIMS.md line by line, each figure PNG by its bytes (sha256; when
             the bytes differ, by its pixels, which must be equal); generation timestamps are excluded, and the
             sha256 of a compared file (which changes with its timestamp) is matched to its regenerated counterpart;
             atlas.json and figures_status.json record the code that drew them (atlas.py, figures.py), so an edit
             there is a difference; exit status 1 on any difference

ECO_SIGNATURES_OUTPUT=<folder> writes results/ and signature-atlas/ under <folder> instead (verify uses it).
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

COMMANDS = ("check", "analyse", "controls", "atlas", "figures", "all", "verify")
VOLATILE = {"generated_utc"}
FIGURE_FILES = ("fig1_residuals.png", "fig2_modes_complex_plane.png", "fig3_cavity.png", "fig4_late_spectra.png",
                "fig5_qh.png", "fig6_bs.png", "fig7_trends.png", "fig8_controls.png", "fig9_qh_long.png")
COMPARED = (("results", "signatures.json"), ("results", "unlisted_poles.json"), ("results", "controls.json"),
            ("results", "qh_long_packets.json"), ("signature-atlas", "atlas.json"),
            ("signature-atlas", "atlas_entries.csv"), ("signature-atlas", "CLAIMS.md"),
            ("signature-atlas", "figures/figures_status.json"),
            *(("signature-atlas", f"figures/{n}") for n in FIGURE_FILES))
REL_TOL = 1e-9
HASH_MIN = 12                       # shortest hex prefix treated as an abbreviated file hash
HEX = re.compile(r"[0-9a-f]{%d,64}" % HASH_MIN)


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
    """A figure: identical bytes, else identical pixels (decoded RGBA arrays equal), else a difference."""
    if old.read_bytes() == new.read_bytes():
        return "identical"
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import image
    a, b = image.imread(str(old)), image.imread(str(new))
    if a.shape != b.shape:
        out.append((name, f"image shape {a.shape} vs {b.shape}", None))
    elif not (a == b).all():
        out.append((name, f"{int((a != b).any(axis=-1).sum())} pixels differ", None))
    return "identical pixels (bytes differ)"


def compare_outputs(stored_root: dict, regen_root: Path) -> int:
    """Compare every COMPARED file under ``stored_root[folder]`` with ``regen_root/folder``; print; count differences."""
    files = {(f, n): (Path(stored_root[f]) / n, Path(regen_root) / f / n) for f, n in COMPARED}
    pairs = {(hashlib.sha256(o.read_bytes()).hexdigest(), hashlib.sha256(r.read_bytes()).hexdigest())
             for o, r in files.values() if o.exists() and r.exists()}
    bad = 0
    for (folder, name), (old, new) in files.items():
        if not old.exists() or not new.exists():
            print(f"DIFFERENT {folder}/{name}: {'stored' if not old.exists() else 'regenerated'} file missing")
            bad += 1
            continue
        out: list = []
        if name.endswith(".png"):
            how = _diff_png(old, new, name, out)
            print(f"DIFFERENT {folder}/{name}: {out[0][1]}" if out else f"{how} {folder}/{name}")
            bad += bool(out)
            continue
        ta, tb = old.read_text(encoding="utf8"), new.read_text(encoding="utf8")
        if name.endswith(".json"):
            _diff(json.loads(ta), json.loads(tb), name, out, pairs)
        elif name.endswith(".csv"):
            _diff_csv(ta, tb, name, out, pairs)
        else:
            _diff_text(ta, tb, name, out, pairs)
        if out:
            bad += 1
            print(f"DIFFERENT {folder}/{name}: {len(out)} values")
            for w, what, rel in out[:20]:
                print(f"   {w}: {what}" + ("" if rel is None else f" (relative {rel:.3g})"))
        else:
            print(f"identical {folder}/{name}")
    return bad


def _verify(workers: int) -> int:
    from . import paths
    tmp = Path(tempfile.mkdtemp(prefix="eco-signatures-verify-"))
    env = dict(os.environ, ECO_SIGNATURES_OUTPUT=str(tmp), PYTHONDONTWRITEBYTECODE="1")
    print(f"regenerating from the raw inputs into {tmp}")
    r = subprocess.run([sys.executable, "-m", "eco_signatures", "all", "--workers", str(workers)],
                       cwd=paths.STAGE_ROOT, env=env)
    if r.returncode:
        print(f"regeneration failed (exit status {r.returncode})")
        return 1
    bad = compare_outputs({"results": paths.RESULTS, "signature-atlas": paths.ATLAS}, tmp)
    print("verify:", "every stored output reproduces from the raw inputs" if not bad else f"{bad} file(s) differ")
    return 1 if bad else 0


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    if not argv or argv[0] not in COMMANDS:
        print(__doc__)
        return 2
    cmd = argv[0]
    workers = int(argv[argv.index("--workers") + 1]) if "--workers" in argv else 1
    figures_wanted = "--no-figures" not in argv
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
    if cmd in ("atlas", "all", "controls"):
        from . import atlas
        atlas.build()
        print("signature-atlas/atlas.json, atlas_entries.csv, CLAIMS.md written")
    if cmd == "figures" or (cmd == "all" and figures_wanted):
        from . import figures
        lib = lib or adapter.load_library(run_library_audit=False)
        for p in figures.make_all(lib):
            print(p.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
