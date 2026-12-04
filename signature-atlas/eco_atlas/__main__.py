"""Signature atlas (stage 4): ``python -m eco_atlas <command>``.

The atlas is built from the stage-3 results in signatures/results (``python -m eco_signatures all``); it accepts them
only when they come from the current rules, package version, analysis code and library and every raw input they
record exists and re-hashes to its recorded SHA-256 (atlas.staleness_report).

  check    report, per stage-3 result, whether it is consistent with the current code and raw inputs (the identity
           and staleness test the atlas applies); exit status 1 if any result is stale or missing
  atlas    build atlas.json, atlas_entries.csv and CLAIMS.md; refuses stale inputs (listing why) rather than
           computing from them
  figures  draw figures/*.png and figures/figures_status.json; refuses stale inputs, as atlas does
  all      atlas, then figures
  verify   rebuild the atlas and the figures from the stored stage-3 results into a temporary folder (``all``) and
           compare each output listed in COMPARED with the stored file: JSON value by value and the CSV field by field
           (numbers to relative tolerance 1e-9), CLAIMS.md line by line, each figure PNG by its bytes (sha256; when
           the bytes differ, by its pixels, which must be equal); generation timestamps are excluded; atlas.json and
           figures_status.json record the code that drew them (atlas.py, figures.py), so an edit there is a
           difference; exit status 1 on any difference
  audit    read-only check of the committed outputs that also runs without the raw runs (a fresh clone): the
           stage-3 results' identity and hash links, and the atlas rebuilt from them and compared as verify compares
           it, with absent raw-run files excused and reported (RAW_INPUTS_NOT_VERIFIED; eco_atlas.audit).  Without
           the long-QH records, fig9's pixels and remaining status-entry details are not verified, only its presence,
           DRAWN state and input hashes.  Exit status 1 on any failure, 0 otherwise (also when raw inputs were not verified)
  compare DIR
           build the atlas from DIR/results (``python -m eco_signatures all --output DIR``) into DIR/signature-atlas
           (``all``, strict) and compare it with the committed atlas as verify does, the committed stage-3 results'
           SHA-256 matched to DIR's

ECO_ATLAS_OUTPUT=<folder> writes the atlas outputs under <folder> instead (verify uses it); ECO_SIGNATURES_OUTPUT=
<folder> reads the stage-3 results from <folder>/results.  Needs the repository installed in editable mode
(``python -m pip install -e .`` at the repository root).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

COMMANDS = ("check", "atlas", "figures", "all", "verify", "audit", "compare")
FIGURE_FILES = ("fig1_residuals.png", "fig2_modes_complex_plane.png", "fig3_cavity.png", "fig4_late_spectra.png",
                "fig5_qh.png", "fig6_bs.png", "fig7_trends.png", "fig8_controls.png", "fig9_qh_long.png")
COMPARED = ("atlas.json", "atlas_entries.csv", "CLAIMS.md", "figures/figures_status.json",
            *(f"figures/{n}" for n in FIGURE_FILES))


def compared_files(stored: Path, regenerated: Path) -> list:
    """[(label, stored file, regenerated file)] of the atlas outputs that verify compares."""
    return [(f"signature-atlas/{n}", Path(stored) / n, Path(regenerated) / n) for n in COMPARED]


def _check() -> int:
    from eco_signatures import RULES_VERSION, __version__
    from eco_signatures import paths as stage3

    from . import atlas
    sig_path = stage3.RESULTS / "signatures.json"
    print(f"stage-3 results in {stage3.RESULTS}; current rules {RULES_VERSION}, version {__version__}, "
          f"analysis code {stage3.code_sha256()[:16]}")
    if not sig_path.is_file():
        print(f"MISSING  signatures.json: run python -m eco_signatures all")
        return 1
    sig = json.loads(sig_path.read_text(encoding="utf8"))
    targeted = {key: atlas._load(name)[0] for key, name in atlas.TARGETED}
    rep = atlas.staleness_report(sig, atlas._sha(sig_path), targeted)
    names = {"signatures": "signatures.json", **dict(atlas.TARGETED)}
    bad = 0
    for key, problems in rep.items():
        if key != "signatures" and targeted.get(key) is None:
            print(f"MISSING  {names[key]}: the atlas would mark the claims that read it UNTESTED")
            bad += 1
        elif problems:
            bad += 1
            print(f"STALE    {names[key]}: {len(problems)} problem(s)")
            for p in problems[:25]:
                print(f"    {p}")
            if len(problems) > 25:
                print(f"    ... and {len(problems) - 25} more")
        else:
            print(f"ok       {names[key]}")
    print("check:", "every stage-3 result is consistent with the current code and its raw inputs" if not bad else
          f"{bad} stage-3 result(s) missing or stale")
    return 1 if bad else 0


def _stale_inputs() -> list:
    """Why the stage-3 results may not be drawn from (empty: they may): the strict test atlas.build applies."""
    from . import atlas
    sig_path = atlas.RESULTS / "signatures.json"
    if not sig_path.is_file():
        return [f"{sig_path} is missing (python -m eco_signatures all)"]
    sig = json.loads(sig_path.read_text(encoding="utf8"))
    return atlas.staleness(sig, atlas._sha(sig_path), {key: atlas._load(name)[0] for key, name in atlas.TARGETED})


def _verify() -> int:
    from eco_signatures import compare

    from . import paths
    tmp = Path(tempfile.mkdtemp(prefix="eco-atlas-verify-"))
    env = dict(os.environ, ECO_ATLAS_OUTPUT=str(tmp), PYTHONDONTWRITEBYTECODE="1")
    print(f"rebuilding the atlas and the figures from the stored stage-3 results into {tmp}", flush=True)
    r = subprocess.run([sys.executable, "-m", "eco_atlas", "all"], env=env)
    if r.returncode:
        print(f"rebuild failed (exit status {r.returncode})")
        return 1
    bad = compare.compare_outputs(compared_files(paths.ATLAS, tmp))
    print("verify:", "every stored atlas output reproduces from the stage-3 results" if not bad else
          f"{bad} file(s) differ")
    return 1 if bad else 0


def _compare(directory) -> int:
    from eco_signatures import compare
    from eco_signatures import paths as stage3

    from . import audit, paths
    d = Path(directory).resolve()
    new, out = d / "results", d / "signature-atlas"
    if not all((new / n).is_file() for n in audit.STAGE3_FILES):
        print(f"{new} lacks some of {', '.join(audit.STAGE3_FILES)}: python -m eco_signatures all --output {directory}")
        return 2
    env = dict(os.environ, ECO_SIGNATURES_OUTPUT=str(d), ECO_ATLAS_OUTPUT=str(out), PYTHONDONTWRITEBYTECODE="1")
    print(f"building the atlas and the figures from {new} into {out}", flush=True)
    r = subprocess.run([sys.executable, "-m", "eco_atlas", "all"], env=env)
    if r.returncode:
        print(f"build failed (exit status {r.returncode})")
        return 1
    stored = stage3.STAGE_ROOT / "results"
    pairs = [(audit._sha(stored / n), audit._sha(new / n)) for n in audit.STAGE3_FILES if (stored / n).is_file()]
    bad = compare.compare_outputs(compared_files(paths.ATLAS_ROOT, out), pairs)
    print("compare:", f"{bad} file(s) differ" if bad else "every committed atlas output agrees with the atlas built "
          f"from {new}")
    return 1 if bad else 0


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    if not argv or argv[0] not in COMMANDS or len(argv) != (2 if argv[0] == "compare" else 1):
        print(__doc__)
        return 2
    from . import paths
    problems = paths.checkout_problems()
    if problems:
        print("cannot run:", *problems, sep="\n  ")
        return 2
    cmd = argv[0]
    if cmd == "check":
        return _check()
    if cmd == "verify":
        return _verify()
    if cmd == "audit":
        from . import audit
        return audit.audit()
    if cmd == "compare":
        return _compare(argv[1])
    if cmd in ("atlas", "all"):
        from . import atlas
        try:
            atlas.build()
        except atlas.StaleInputError as e:
            print("the atlas refuses stale stage-3 inputs (python -m eco_atlas check lists them):",
                  *str(e).split("; "), sep="\n  ")
            return 1
        print("atlas.json, atlas_entries.csv, CLAIMS.md written")
    if cmd == "figures":
        problems = _stale_inputs()
        if problems:
            print("the figures are not drawn from stale stage-3 inputs (python -m eco_atlas check lists them):",
                  *problems, sep="\n  ")
            return 1
    if cmd in ("figures", "all"):
        from eco_signatures import adapter

        from . import figures
        lib = adapter.load_library(run_library_audit=False)
        for p in figures.make_all(lib):
            print(p.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
