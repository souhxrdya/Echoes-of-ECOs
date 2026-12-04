"""Read-only audit of the committed outputs of stages 3 and 4: ``python -m eco_atlas audit``.

What a clone can check without the raw runs (signatures/runs, about 370 MB, not in Git):

1. The stage-3 results (signatures/results): the atlas's own staleness test (atlas.staleness_report): rules, package
   version and analysis code are the current ones, the library catalogue, exports and pole solver and the long-QH
   construction code are the ones recorded, and the results name one another by SHA-256.  A recorded raw-run file
   that is absent here is counted, not checked (RAW_INPUTS_NOT_VERIFIED); one that is present must re-hash to its
   recorded SHA-256; every other problem fails the audit.
2. The atlas (signature-atlas): atlas.json, atlas_entries.csv, CLAIMS.md, figures_status.json and the nine figures are
   rebuilt from the committed stage-3 results into a temporary folder by the atlas's own code, with those absent
   raw-run files excused and nothing else (atlas._input_problems, the one check of recorded inputs that the staleness
   test and QH-3's record-identity clause share, leaves them out), and compared with the committed files as
   ``python -m eco_atlas verify`` compares them (JSON value by value, text line by line, figures by bytes or else
   pixels).  fig9 is drawn from the long-QH records themselves (RAW_FIGURES); when they are absent it cannot be
   redrawn: its PNG and its figures_status.json entry are then not compared, its entry's input hashes are checked
   against the committed results, and the audit says so.

Exit status 0 when nothing failed.  RAW_INPUTS_NOT_VERIFIED is then printed whenever a recorded raw-run file was
absent: the committed outputs are consistent with one another and with the current code, but whether the stage-3
results follow from the raw runs is not checked (``python -m eco_signatures verify``, which needs them).  The strict
check of every command that builds (``check``, ``atlas``, ``figures``, ``all``, ``verify``) is unchanged: they refuse
absent raw inputs.  Nothing here writes outside a temporary folder.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

RAW = "signatures/runs/"
STAGE3_FILES = ("signatures.json", "unlisted_poles.json", "controls.json", "qh_long_packets.json")
RAW_FIGURES = {"fig9_qh_long.png": ("qh_long_packets.json", ("medium", "fine"))}   # figure: (its result, PROD levels)
NOT_VERIFIED, VERIFIED = "RAW_INPUTS_NOT_VERIFIED", "RAW_INPUTS_VERIFIED"
NL = "\n        "                              # separator of the indented problem lists
_ABSENT = re.compile(r"^(?:(?:signatures|controls|unlisted_poles|qh_long_packets)\.json: )?"
                     r"(signatures/runs/[^<>]+): recorded input missing$")


def absent_raw_run(problem: str):
    """The raw-run file named by a problem of atlas._input_problems (bare, or prefixed by its result's name as
    atlas.staleness_report lists it) that says only that this recorded file is absent; else None.  An absent library
    file, a path that leaves signatures/runs ('..'), a record without a hash, a changed file or any other problem is
    never excused."""
    m = _ABSENT.match(problem)
    return m.group(1) if m and ".." not in m.group(1).split("/") else None


def excusing_absent_raw_runs(input_problems):
    """atlas._input_problems without the problems absent_raw_run names (used only for the audit's rebuild)."""
    def tolerant(*args, **kwargs):
        return [p for p in input_problems(*args, **kwargs) if absent_raw_run(p) is None]
    return tolerant


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _rebuild_child() -> int:
    """The rebuild itself (run in a subprocess whose ECO_ATLAS_OUTPUT names a temporary folder): atlas.build and
    figures.make_all, with atlas._input_problems excusing absent raw-run files."""
    from eco_signatures import adapter

    from . import atlas, figures, paths
    if paths.ATLAS.resolve() == paths.ATLAS_ROOT.resolve():
        raise SystemExit("the audit rebuilds only into a separate folder (ECO_ATLAS_OUTPUT)")
    atlas._input_problems = excusing_absent_raw_runs(atlas._input_problems)
    atlas.build()
    figures.make_all(adapter.load_library(run_library_audit=False))
    return 0


def rebuild(dest: Path, results: Path = None) -> int:
    """Rebuild every atlas output into ``dest`` from the stage-3 results in ``results`` (default: the current ones)."""
    env = dict(os.environ, ECO_ATLAS_OUTPUT=str(dest), PYTHONDONTWRITEBYTECODE="1")
    if results is not None:
        env["ECO_SIGNATURES_OUTPUT"] = str(Path(results).resolve().parent)
    r = subprocess.run([sys.executable, "-c", "from eco_atlas import audit; raise SystemExit(audit._rebuild_child())"],
                       env=env, capture_output=True, text=True)
    if r.returncode:
        print(r.stdout + r.stderr)
    return r.returncode


def _shown(p: Path) -> str:
    from eco_signatures import paths
    try:
        return Path(p).resolve().relative_to(paths.REPO_ROOT).as_posix()
    except ValueError:
        return str(p)


def _stage3(results: Path, fails: list) -> tuple:
    """Print the stage-3 section; return (sig, targeted, absent raw-run files, recorded raw-run files)."""
    from eco_signatures import RULES_VERSION, __version__
    from eco_signatures import paths as stage3

    from . import atlas
    print(f"stage 3: the committed results in {_shown(results)}")
    data = {n: json.loads((results / n).read_text(encoding="utf8")) for n in STAGE3_FILES if (results / n).is_file()}
    missing = [n for n in STAGE3_FILES if n not in data]
    if missing:
        fails.append(f"stage-3 result(s) missing: {', '.join(missing)}")
        print(f"  FAIL  missing: {', '.join(missing)}")
        return None, None, [], set()
    sig = data["signatures.json"]
    targeted = {key: data[name] for key, name in atlas.TARGETED}
    rep = atlas.staleness_report(sig, atlas._sha(results / "signatures.json"), targeted)
    probs = [p for v in rep.values() for p in v]
    absent = sorted({absent_raw_run(p) for p in probs} - {None})
    other = [p for p in probs if absent_raw_run(p) is None]
    recorded = {f for f, _ in atlas._signatures_raw_records(sig)} | set(atlas._control_run_files(targeted["controls"]))
    recorded = {f for f in recorded | set(targeted["qh_long"].get("inputs") or {}) if f.startswith(RAW)}
    if other:
        fails += other
        print(f"  FAIL  {len(other)} problem(s):", *other[:25], sep=NL)
        if len(other) > 25:
            print(f"        ... and {len(other) - 25} more")
    else:
        print(f"  ok    rules {RULES_VERSION}, version {__version__} and analysis code {stage3.code_sha256()[:16]} are "
              "the current ones; the library catalogue, exports and pole solver and the long-QH construction code are "
              "the recorded ones; the four results name one another by SHA-256")
    present = len(recorded) - len(absent)
    print(f"  raw   {len(recorded)} raw-run files recorded: {len(absent)} absent here (signatures/runs is not in Git), "
          f"{present} present" + (" and checked against their recorded SHA-256" if not other else ""))
    return sig, targeted, absent, recorded


def _links(atlas_dir: Path, results: Path, fails: list) -> None:
    """Print and collect the hash links of the committed atlas: atlas.json and figures_status.json must name the
    committed stage-3 results by their SHA-256 and the current analysis, atlas and figure code, every figure listed
    there must exist, and every figure must name the committed result files it was drawn from."""
    from eco_signatures import paths as stage3

    from . import figures
    from .__main__ import FIGURE_FILES
    print(f"links: the atlas in {_shown(atlas_dir)} against these results and the current code")
    sha = {n: _sha(results / n) for n in STAGE3_FILES}
    probs = []
    try:
        a = json.loads((atlas_dir / "atlas.json").read_text(encoding="utf8"))
        st = json.loads((atlas_dir / "figures" / "figures_status.json").read_text(encoding="utf8"))
    except (OSError, ValueError) as exc:
        a, st = {}, {}
        probs.append(f"atlas.json or figures/figures_status.json unreadable ({type(exc).__name__}: {exc})")
    ins = a.get("inputs") or {}
    recorded = {"signatures.json": ins.get("signatures_sha256"), **(ins.get("targeted") or {})}
    probs += [f"atlas.json records {n} {str(recorded.get(n))[:12]}, committed {sha[n][:12]}"
              for n in STAGE3_FILES if recorded.get(n) != sha[n]]
    current = {"analysis_code_sha256": stage3.code_sha256(),
               "atlas_py_sha256_lf": stage3.source_sha256(Path(__file__).with_name("atlas.py"))}
    probs += [f"atlas.json {k} is not the current code's" for k, v in current.items() if ins.get(k) != v]
    if st and st.get("signatures_sha256") != sha["signatures.json"]:
        probs.append("figures_status.json records another signatures.json")
    probs += [f"figures_status.json {k} is not the current code's" for k, v in figures.drawn_by().items()
              if st and st.get(k) != v]
    for fig in FIGURE_FILES:
        entry = (st.get("figures") or {}).get(fig) or {}
        if st and not entry:
            probs.append(f"figures_status.json has no entry for {fig}")
        if not (atlas_dir / "figures" / fig).is_file():
            probs.append(f"figures/{fig} missing")
        probs += [f"figures_status.json {fig}: input {f} recorded as {str(h)[:12]}, committed {sha[f][:12]}"
                  for f, h in (entry.get("inputs") or {}).items() if f in sha and h != sha[f]]
    if probs:
        fails += probs
        print(f"  FAIL  {len(probs)} problem(s):", *probs[:25], sep=NL)
    else:
        print("  ok    atlas.json and figures_status.json name the committed stage-3 results by SHA-256 and the current "
              "analysis, atlas and figure code; all nine figures are present")


def audit(atlas_dir: Path = None, results: Path = None, rebuilt: Path = None) -> int:
    """Run the audit (module docstring); print the report; return 0 when nothing failed, else 1.  ``atlas_dir`` and
    ``results`` default to the current atlas and stage-3 folders; ``rebuilt``: a folder that already holds a rebuild
    from the committed stage-3 results (made here when None)."""
    from eco_signatures import compare, qhlong
    from eco_signatures import paths as stage3

    from . import paths
    from .__main__ import COMPARED, compared_files
    atlas_dir = Path(atlas_dir or paths.ATLAS)
    results = Path(results or stage3.RESULTS)
    fails = []
    sig, targeted, absent, recorded = _stage3(results, fails)
    if not fails:
        _links(atlas_dir, results, fails)
    if fails:
        print(f"audit: FAIL ({len(fails)} problem(s)); the atlas was not rebuilt")
        return 1
    tmp = None
    if rebuilt is None:
        tmp = rebuilt = Path(tempfile.mkdtemp(prefix="eco-atlas-audit-"))
        print(f"stage 4: rebuilding the atlas and the figures from these results into {tmp} (absent raw-run files "
              "excused, nothing else)", flush=True)
        if rebuild(rebuilt, results if results != stage3.RESULTS else None):
            print("audit: FAIL (the atlas could not be rebuilt from the committed stage-3 results)")
            return 1
    else:
        print(f"stage 4: comparing the atlas in {_shown(atlas_dir)} with the rebuild in {rebuilt}")
    runs = stage3.EXTRA_RUNS.relative_to(stage3.REPO_ROOT).as_posix() + "/"
    skip = {fig: fname for fig, (fname, levels) in RAW_FIGURES.items()
            if set(absent) & {runs + qhlong.PROD[lv].relative_to(stage3.EXTRA_RUNS).as_posix() for lv in levels}}
    files = [f for f in compared_files(atlas_dir, rebuilt) if f[0].rsplit("/", 1)[-1] not in skip]
    work = Path(tempfile.mkdtemp(prefix="eco-atlas-audit-status-"))
    try:
        for i, (lab, a, b) in enumerate(files):
            if skip and lab.endswith("figures_status.json") and a.is_file() and b.is_file():
                docs = [json.loads(x.read_text(encoding="utf8")) for x in (a, b)]
                for fig in skip:                        # the entries of figures not redrawn are not compared
                    if ((docs[0].get("figures") or {}).get(fig) or {}).get("state") != "DRAWN":
                        fails.append(f"figures_status.json {fig}: not DRAWN")
                    for d in docs:
                        (d.get("figures") or {}).pop(fig, None)
                for d, name in zip(docs, ("stored.json", "rebuilt.json")):
                    (work / name).write_text(json.dumps(d), encoding="utf8")
                files[i] = (lab, work / "stored.json", work / "rebuilt.json")
        bad = compare.compare_outputs(files)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    for fig, fname in skip.items():
        print(f"not redrawn signature-atlas/figures/{fig}: drawn from the long-QH records, absent here; its "
              f"figures_status.json entry says DRAWN from the committed signatures.json and {fname} (links above); "
              "PNG bytes, pixels and remaining status-entry details NOT_VERIFIED")
    n_cmp = len(COMPARED) - len(skip)
    if bad or fails:
        print(f"audit: FAIL ({bad} of {n_cmp} atlas output(s) differ from their rebuild"
              + (f"; {'; '.join(fails)}" if fails else "") + ")")
        return 1
    print(f"audit: PASS - the committed stage-3 results and the {n_cmp} atlas outputs compared are consistent with "
          "one another and with the current code" + (f" ({', '.join(skip)} not redrawn)" if skip else ""))
    print("audit: " + (f"{NOT_VERIFIED}: {len(absent)} of the {len(recorded)} raw-run files the stage-3 results record "
                       "are absent, so whether those results follow from the raw runs is not checked here (python -m "
                       "eco_signatures verify needs them)" if absent else
                       f"{VERIFIED}: all {len(recorded)} raw-run files the stage-3 results record are present with their "
                       "recorded SHA-256 (python -m eco_signatures verify recomputes the results from them)"))
    if tmp is not None:
        shutil.rmtree(tmp, ignore_errors=True)
    return 0
