"""Signature analysis and atlas: ``python -m eco_signatures <command>``, run from the signatures folder.

  check      load and verify every library export (read-only adapter; seconds)
  analyse    compute every entry's signatures -> results/signatures.json (about a minute)
  atlas      build ../signature-atlas/atlas.json, atlas_entries.csv and CLAIMS.md from the signatures
  figures    draw ../signature-atlas/figures/*.png
  controls   targeted additions (not version 1): unlisted-pole root checks, width/observer controls and the
             long QH record, from the runs in signatures/runs (see controls.py); then the atlas
  all        analyse, atlas and figures
"""
from __future__ import annotations

import sys


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] not in ("check", "analyse", "controls", "atlas", "figures", "all"):
        print(__doc__)
        return 2
    from . import adapter
    cmd = argv[0]
    if cmd == "check":
        lib = adapter.load_library()
        for e in lib.entries.values():
            print(f"{e.entry_id:26s} {e.state:13s} {len(e.checks)} checks passed")
        print(lib.cross_checks)
        return 0
    if cmd in ("analyse", "all"):
        from . import signatures
        lib = adapter.load_library()
        signatures.analyse_library(lib)
        print("results/signatures.json written")
    if cmd == "controls":
        from . import controls, rootcheck
        rootcheck.run()
        lib = adapter.load_library(run_library_audit=False)
        controls.run(lib)
        controls.run_qh_long(lib)
        print("results/unlisted_poles.json, controls.json, qh_long.json written")
    if cmd in ("atlas", "all", "controls"):
        from . import atlas
        atlas.build()
        print("signature-atlas/atlas.json, atlas_entries.csv, CLAIMS.md written")
    if cmd in ("figures", "all"):
        from . import figures
        lib = adapter.load_library(run_library_audit=False)
        for p in figures.make_all(lib):
            print(p.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
