"""Signature analysis (stage 3): ``python -m eco_signatures <command> [options]``.

  check        load and verify every library export (read-only adapter and the library's own audit; seconds)
  runs         the raw runs the published results were computed from (signatures/runs, not in Git): for each declared
               file (RUN_ROOTS, JOBS, LONG_QH), whether it is present with the SHA-256 the published results record,
               missing, present but not the recorded file, or unreadable.  Computes nothing (a dry run)
  runs make    print the production commands that would create the missing files; with --yes, run them (several
               CPU-hours; resumable): --workers N (default 1), --budget S (the library runner's wall-time budget per
               root, default 36000 s; budget and workers change the scheduling, not what is computed), --only NAME ...
               (roots, or qh-long), --retry-failed (passed to the library runner).  A file that exists is never
               recomputed or overwritten; an unreadable one stops make before anything runs.  A successful dry run
               exits with status 0; --yes is required to start simulations
  analyse      compute every entry's signatures -> results/signatures.json
  controls     targeted additions (not version 1), from results/signatures.json and the runs in signatures/runs:
               unlisted-pole root checks (rootcheck), source/observer controls (controls) and the packet-local
               analysis of the long QH record (qhlong) -> results/unlisted_poles.json, controls.json,
               qh_long_packets.json.  Refuses a signatures.json from other rules, version or code
  all          analyse, then controls: every stage-3 result regenerated from the raw inputs
  verify       exact check of the published results: runs only when every declared raw-run file is present and every
               one the published results record has its recorded SHA-256; then regenerates the four results listed in
               COMPARED into a temporary folder (``all``) and compares each with the stored file value by value
               (numbers to relative tolerance 1e-9; eco_signatures.compare); generation timestamps are excluded, and
               the sha256 of a compared file (which changes with its timestamp) is matched to its regenerated
               counterpart; exit status 1 on any difference
  compare DIR  compare DIR/results (made by ``all --output DIR``) with the published results in the same way; the
               recorded SHA-256 of each raw-run file is matched to the one DIR records for the same file, since a
               regenerated run does not in general have the recorded bytes (a runner record stores its producer's
               environment, a long-QH control record its wall time), and every other value must agree

Write guard.  analyse, controls and all check the raw runs before writing anything.  Into the published folder
(signatures/results) they write only when every declared raw-run file is present and readable and every file the
published results record has its recorded SHA-256, i.e. when they recompute the published results from their own
inputs.  --output DIR writes DIR/results instead and also accepts complete raw runs that are not the recorded files
(e.g. regenerated).  --exploratory (only with --output or ECO_SIGNATURES_OUTPUT) also accepts an incomplete set:
entries whose control runs are missing then get NOT_ASSESSED controls terms (REFINEMENT_ONLY floors) and targeted
results without their inputs fail, so such results are never the published ones.

The atlas, its claims and the figures (stage 4) are built from these results by ``python -m eco_atlas``.
ECO_SIGNATURES_OUTPUT=<folder> writes results/ under <folder> instead (--output and verify use it).  Needs the
repository installed in editable mode (``python -m pip install -e .`` at the repository root).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# The caller's environment, kept before anything here imports the library's runner: eco_library.offfiducial sets the
# BLAS and OpenMP thread variables to 1 in the process that imports it, and the stage-3 results depend on the BLAS
# threading at roundoff level (amplified in fitted quantities).  The raw-run checks need that module, so before an
# analysis they run in a separate process (_isolated_problems), and every command started from here gets this
# environment: the analysis and the production commands run as when typed by hand.
_ENV0 = dict(os.environ)

COMMANDS = ("check", "runs", "analyse", "controls", "all", "verify", "compare")
STAGE4 = ("atlas", "figures", "audit")
COMPARED = ("signatures.json", "unlisted_poles.json", "controls.json", "qh_long_packets.json")

# ------------------------------------------------------------------------------------------- the raw-run campaign
# The raw runs behind the published results, regenerated with these production commands and never edited by hand.
# Seven roots of the library's off-fiducial runner (python -m eco_library offfiducial): the E0 systematic-control
# blocks read by numerics.load_controls (numerics.BLOCK_ROOT) and the source-width and observer experiments read by
# controls.load_control (controls.EXPERIMENTS), each planned with the options given here and run for the same 44
# jobs: the 18 production jobs and the library's 26 systematic controls of the root's four points.  The 9 further
# jobs of every plan (NOT_RUN) are not run.  The long-QH records (qhlong) are made by the two scripts in
# signatures/scripts, one record per command.
RUN_ROOTS = {"E0-B0": (), "E0-B1": ("--block", "B1"), "E0-B2": ("--block", "B2"), "E0-B3": ("--block", "B3"),
             "S3-B0": ("--experiment", "sigma=3"), "S5-B0": ("--experiment", "sigma=5"),
             "O120-B0": ("--experiment", "observer=120")}
PRODUCTION_JOBS = tuple(f"{m}_{lv}" for m in ("BH", "BHGS", "GS", "WH", "BS", "QH") for lv in ("coarse", "medium", "fine"))
CONTROL_JOBS = ("BHGS_HALF_TIMESTEP", "BHGS_LEFT_DOMAIN", "BHGS_RIGHT_DOMAIN", "BH_HALF_TIMESTEP", "BH_LEFT_DOMAIN",
                "BH_RIGHT_DOMAIN", "BS_BVP_TOL", "BS_DOMAIN_24001", "BS_HALF_TIMESTEP", "BS_PROFILE_10001",
                "BS_PROFILE_20001", "BS_PROFILE_5001", "BS_RIGHT_DOMAIN", "GS_HALF_TIMESTEP", "GS_RIGHT_DOMAIN",
                "QH_GRID2", "QH_HALF_TIMESTEP", "QH_JOST_STEP", "QH_LEFT_DOMAIN", "QH_PADDING2", "QH_PLANE_50",
                "QH_RADIUS300", "QH_RIGHT_DOMAIN", "WH_HALF_TIMESTEP", "WH_LEFT_DOMAIN", "WH_RIGHT_DOMAIN")
JOBS = PRODUCTION_JOBS + CONTROL_JOBS
NOT_RUN = ("BH_RUNTIME_REPLAY", "BS_BACKGROUND_SEQUENCE", "BS_TABLE_BENCHMARK", "QH_CAUSAL_0.05", "QH_CAUSAL_0.025",
           "QH_CAUSAL_0.0125", "QH_PDE_0.05", "QH_PDE_0.025", "QH_PDE_0.0125")
QH_LONG = "qh-long"                                  # the long-QH records as one group (runs --only qh-long)
_REC, _CTL = "qh_long_record.py", "qh_long_controls.py"
LONG_QH = {   # record (relative to signatures/runs): (script in signatures/scripts, its arguments)
    "qh-long/qh-EplM-1e+08-T1000-coarse-xR600-fftgrid.npz": (_REC, ("coarse",)),     # production: x_R = 600,
    "qh-long/qh-EplM-1e+08-T1000-medium-xR600-fftgrid.npz": (_REC, ("medium",)),     # Jost data at the FFT nodes
    "qh-long/qh-EplM-1e+08-T1000-fine-xR600-fftgrid.npz": (_REC, ("fine",)),
    "qh-long/qh-EplM-1e+08-T1000-medium-xR600.npz": (_REC, ("medium", "600", "--default-grid")),  # aliasing demo
    "qh-long/qh-EplM-1e+08-T1000-coarse-fftgrid.npz": (_REC, ("coarse", "200")),     # x_R artefact controls
    "qh-long/qh-EplM-1e+08-T1000-coarse-xR300-fftgrid.npz": (_REC, ("coarse", "300")),
    "qh-long-controls/base-coarse.npz": (_CTL, ("base", "coarse")),
    "qh-long-controls/base-medium.npz": (_CTL, ("base", "medium")),
    **{f"qh-long-controls/{v}-medium.npz": (_CTL, (v, "medium")) for v in (
        "jost_step", "plane50", "fftgrid2", "lowfreq", "cutoff2", "half_dt", "right_dom", "left_dom", "source_rec",
        "radius1200")},
    # qhlong reads each start-condition variant at the finest level present: series1300 at fine, radius1200 at
    # medium (no radius1200-fine may exist)
    "qh-long-controls/series1300-fine.npz": (_CTL, ("series1300", "fine")),
    **{f"qh-long-controls/independent-dx{h}.npz": (_CTL, ("independent", h)) for h in ("0.05", "0.025", "0.0125")},
}
DEFAULT_BUDGET = 36000.0
OK, PRESENT, DIFFERS, MISSING, UNREADABLE = "ok", "present", "differs", "missing", "unreadable"
STATE_TEXT = {OK: "with the recorded SHA-256", PRESENT: "present (read by no published result)",
              DIFFERS: "readable but not the recorded file", MISSING: "missing", UNREADABLE: "unreadable"}


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _json(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf8")) if Path(path).is_file() else {}


def _runs_prefix() -> str:
    """How the results name the raw-run folder: signatures/runs/ (relative to the repository)."""
    from . import paths
    return (paths.STAGE_ROOT / "runs").relative_to(paths.REPO_ROOT).as_posix() + "/"


def recorded_raw_inputs(results=None) -> dict:
    """{path relative to the repository: sha256} of every raw-run file (signatures/runs) that the stage-3 results in
    ``results`` (default: the published folder, signatures/results) record as read: for each entry whose E0 controls
    term read a re-run block (signatures.json, controls_provenance), that block's plan.json and every archive it read;
    each control experiment's plan.json and archives, with those behind each control record's own controls term
    (controls.json); the long-QH records (qh_long_packets.json, inputs).  An absent result adds nothing.  The atlas
    re-hashes the same files (eco_atlas.atlas.staleness_report; signature-atlas/tests/test_audit.py checks that both
    enumerations agree)."""
    from . import paths
    from .controls import EXPERIMENTS
    res = Path(results) if results else paths.STAGE_ROOT / "results"
    out = {}

    def provenance(cp):
        if isinstance(cp, dict) and cp.get("root"):
            out[f"{cp['root']}/plan.json"] = cp.get("plan_sha256")
            files = cp.get("archive_files") or {}
            out.update({f"{cp['root']}/{files[lb]}": h for lb, h in (cp.get("archives") or {}).items() if lb in files})

    for s in (_json(res / "signatures.json").get("entries") or {}).values():
        provenance(s.get("controls_provenance"))
    for key, r in (_json(res / "controls.json").get("runs") or {}).items():
        root = _runs_prefix() + EXPERIMENTS.get(key.split("@")[-1], f"<unknown experiment of {key}>")
        out[f"{root}/plan.json"] = r.get("plan_sha256")
        out.update({f"{root}/{a.get('archive')}": a.get("sha256") for a in (r.get("archives") or {}).values()})
        provenance(r.get("controls_provenance"))
    out.update(_json(res / "qh_long_packets.json").get("inputs") or {})
    return {f: h for f, h in out.items() if f.startswith(_runs_prefix())}


def declared_plan(root: str) -> dict:
    """The plan the library's ``offfiducial plan`` writes for a root of RUN_ROOTS (built in memory)."""
    from eco_library import offfiducial
    from eco_library.catalogue_base import BLOCKS
    opts = dict(zip(RUN_ROOTS[root][::2], RUN_ROOTS[root][1::2]))
    if "--block" in opts:
        return offfiducial.build_plan(None, BLOCKS[opts["--block"]], opts["--block"])
    exp = offfiducial.parse_experiment([opts["--experiment"]]) if "--experiment" in opts else None
    return offfiducial.build_plan(exp)


def _readable(path: Path, job=None) -> str:
    """'' when a raw-run file reads back as what its producer wrote (a job of the library runner: the runner's own
    checked readback, identity, schema and every checksum; a long-QH record: its arrays and settings); else why not."""
    try:
        if job is not None:
            from eco_library import offfiducial
            offfiducial.load_job(path.parents[1], job, None, mode="historical")
        else:
            import numpy as np
            with np.load(path) as z:
                missing = {"t", "correction", "detail"} - set(z.files)
                if missing:
                    return f"lacks {sorted(missing)}"
                json.loads(str(z["detail"]))
        return ""
    except Exception as exc:                 # noqa: BLE001 - any failure to read back makes the file unusable
        return f"{type(exc).__name__}: {exc}"


def _file_state(path: Path, recorded, readable=None) -> tuple:
    """(state, detail) of one declared raw-run file against its recorded sha256 (None: recorded by no result);
    ``readable(path)``: '' or why the file does not read back (default _readable)."""
    if not path.is_file():
        return MISSING, ""
    if recorded and _sha(path) == recorded:
        return OK, ""
    why = (readable or _readable)(path)
    if why:
        return UNREADABLE, why
    return (DIFFERS, f"recorded sha256 {recorded[:12]}") if recorded else (PRESENT, "")


def raw_run_status(runs=None, recorded=None, only=None) -> list:
    """[(group, file relative to the runs folder, state, detail)] for every declared raw-run file: each root's plan.json
    and its 44 job outputs, and the 22 long-QH records.  ``recorded``: {file relative to the runs folder: sha256}
    (default: recorded_raw_inputs() of the published results).  A file is OK when it has its recorded SHA-256,
    PRESENT when readable (a plan.json: the declared plan) but recorded by no published result, DIFFERS when readable
    but not the recorded file, UNREADABLE otherwise.  Without ``only``, a recorded file that is not declared is listed
    too (group 'undeclared', UNREADABLE: no target accepts it)."""
    from eco_library import offfiducial
    from . import paths
    runs = Path(runs) if runs else paths.EXTRA_RUNS
    if recorded is None:
        n = len(_runs_prefix())
        recorded = {f[n:]: h for f, h in recorded_raw_inputs().items()}
    rows = []
    for root in RUN_ROOTS:
        if only and root not in only:
            continue
        plan = declared_plan(root)
        if set(plan["jobs"]) != set(JOBS) | set(NOT_RUN):
            rows.append((root, f"{root}/plan.json", UNREADABLE, "the library's plan lists other jobs than RUN_ROOTS"))
            continue

        def is_plan(p, plan=plan):
            try:
                same = offfiducial.canonical_json(json.loads(p.read_text(encoding="utf8"))) == \
                       offfiducial.canonical_json(plan)
            except ValueError as exc:
                return f"not JSON ({exc})"
            return "" if same else "not the declared plan (python -m eco_library offfiducial plan writes it)"

        rows.append((root, f"{root}/plan.json",
                     *_file_state(runs / root / "plan.json", recorded.get(f"{root}/plan.json"), is_plan)))
        for lb in JOBS:
            job = plan["jobs"][lb]
            rel = f"{root}/{offfiducial.output_path(Path(), job).as_posix()}"
            rows.append((root, rel, *_file_state(runs / rel, recorded.get(rel),
                                                 lambda q, job=job: _readable(q, job))))
    if not only or QH_LONG in only:
        rows += [(QH_LONG, rel, *_file_state(runs / rel, recorded.get(rel))) for rel in LONG_QH]
    if not only:                 # a file the results record outside the declared campaign is never accepted
        declared = {r[1] for r in rows}
        rows += [("undeclared", rel, UNREADABLE, "recorded by the published results but not a declared raw-run file")
                 for rel in sorted(set(recorded) - declared)]
    return rows


def _shown(path: Path) -> str:
    from . import paths
    try:
        return Path(path).resolve().relative_to(paths.REPO_ROOT).as_posix()
    except ValueError:
        return str(path)


def _print_status(rows, runs) -> dict:
    """One line per group and the files that are not OK or PRESENT; returns {state: count}."""
    print(f"raw runs in {_shown(runs)} (not in Git): {len(RUN_ROOTS)} runner roots (plan.json and {len(JOBS)} jobs each) "
          f"and {len(LONG_QH)} long-QH records")
    for g in dict.fromkeys(r[0] for r in rows):
        mine = [r for r in rows if r[0] == g]
        counts = {s: sum(r[2] == s for r in mine) for s in STATE_TEXT}
        print(f"  {g:9s} {len(mine)} files: " + ", ".join(f"{n} {STATE_TEXT[s]}" for s, n in counts.items() if n))
        bad = [r for r in mine if r[2] not in (OK, PRESENT)]
        if counts[MISSING] == len(mine):
            continue                                       # a group that is missing as a whole: its line says it
        for _, rel, st, why in bad[:6]:
            print(f"      {st:10s} {rel}" + (f" ({why})" if why else ""))
        if len(bad) > 6:
            print(f"      ... and {len(bad) - 6} more")
    return {s: sum(r[2] == s for r in rows) for s in STATE_TEXT}


def _qhlong_reads_other_records(rows, runs) -> list:
    """Long-QH records the analysis would read although they are not declared (qhlong reads each start-condition
    variant at the finest level present, so e.g. a radius1200-fine.npz would replace radius1200-medium.npz)."""
    from . import qhlong
    if Path(runs).resolve() != qhlong.ROOT.resolve():
        return []
    declared = {(qhlong.ROOT / rel).resolve() for rel in LONG_QH}
    return [f"{_shown(p)} would be read by the analysis but is not a declared long-QH record: move it aside"
            for p in qhlong.records_read() if p.resolve() not in declared]


def prerequisite_problems(published: bool, exploratory: bool = False, rows=None, runs=None) -> list:
    """Why the raw runs do not allow the analysis to write (empty: they do).  Every target needs readable files and no
    undeclared long-QH record in the analysis's way; all but an exploratory target need every declared file; the
    published folder (and verify) also needs every file the published results record to have its recorded SHA-256."""
    from . import paths
    runs = Path(runs) if runs else paths.EXTRA_RUNS
    rows = raw_run_status(runs) if rows is None else rows
    n = {s: [r[1] for r in rows if r[2] == s] for s in STATE_TEXT}
    out = [f"{len(n[UNREADABLE])} unreadable raw-run file(s), e.g. {n[UNREADABLE][0]}"] if n[UNREADABLE] else []
    if n[MISSING] and not exploratory:
        out.append(f"{len(n[MISSING])} declared raw-run file(s) missing, e.g. {n[MISSING][0]}")
    if n[DIFFERS] and published:
        out.append(f"{len(n[DIFFERS])} raw-run file(s) are not the ones the published results record (e.g. "
                   f"regenerated runs, whose bytes differ from the recorded ones), e.g. {n[DIFFERS][0]}")
    return out + _qhlong_reads_other_records(rows, runs)


def _env(**extra) -> dict:
    return {**_ENV0, **extra}


def _isolated_problems(published: bool, exploratory: bool) -> list:
    """prerequisite_problems for the raw runs in paths.EXTRA_RUNS, computed in a separate process so that the analysis
    that follows in this one runs in the caller's environment (_ENV0)."""
    from . import paths
    code = ("import json, sys; from pathlib import Path; from eco_signatures.__main__ import prerequisite_problems; "
            "print(json.dumps(prerequisite_problems(sys.argv[1] == '1', sys.argv[2] == '1', runs=Path(sys.argv[3]))))")
    r = subprocess.run([sys.executable, "-c", code, str(int(published)), str(int(exploratory)), str(paths.EXTRA_RUNS)],
                       env=_env(PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf8"), capture_output=True,
                       text=True, encoding="utf8")
    lines = r.stdout.strip().splitlines()
    if r.returncode or not lines:
        return [f"the raw-run check could not run: {(r.stderr.strip().splitlines() or ['no output'])[-1]}"]
    return json.loads(lines[-1])


def _is_published_target() -> bool:
    from . import paths
    return paths.RESULTS.resolve() == (paths.STAGE_ROOT / "results").resolve()


def _refuse_writing(problems, published: bool) -> int:
    from . import paths
    where = "the published results (signatures/results)" if published else f"results into {paths.RESULTS}"
    print(f"not writing {where}: the raw runs do not allow it", *problems, sep="\n  ")
    print("Nothing was written.  python -m eco_signatures runs lists every raw-run file and its state, and "
          "`python -m eco_signatures runs make --yes` creates missing ones." + (
              "  Results from other raw runs (complete but not the recorded files: --output DIR; an incomplete set: "
              "--output DIR --exploratory) are written beside the published ones." if published else
              "  An incomplete set is accepted only with --exploratory."))
    return 1


# --------------------------------------------------------------------------------------------- commands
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


def compared_files(stored: Path, regenerated: Path) -> list:
    """[(label, stored file, regenerated file)] of the stage-3 results that verify compares."""
    return [(f"results/{n}", Path(stored) / n, Path(regenerated) / n) for n in COMPARED]


def raw_hash_pairs(stored_results, new_results) -> list:
    """[(recorded sha256, sha256 recorded by the new results)] of every raw-run file both record (compare's hash
    pairs: a regenerated run has other bytes than the recorded one)."""
    old, new = recorded_raw_inputs(stored_results), recorded_raw_inputs(new_results)
    return [(old[f], new[f]) for f in sorted(set(old) & set(new)) if old[f] and new[f]]


def _compare(directory) -> int:
    from . import compare, paths
    stored, new = paths.STAGE_ROOT / "results", Path(directory).resolve() / "results"
    if not all((new / n).is_file() for n in COMPARED):
        print(f"{new} lacks some of {', '.join(COMPARED)}: python -m eco_signatures all --output {directory}")
        return 2
    pairs = raw_hash_pairs(stored, new)
    other = sum(a != b for a, b in pairs)
    print(f"comparing {new} with the published results in {_shown(stored)}; {len(pairs)} raw-run files recorded by "
          f"both, {other} of them with other bytes than the recorded ones (their hashes are matched, not compared)",
          flush=True)
    bad = compare.compare_outputs(compared_files(stored, new), pairs)
    print("compare:", f"{bad} file(s) differ" if bad else "every value of the published results agrees" + (
        " (computed from the recorded raw-run files)" if not other else
        f" (computed from {other} raw-run files that are not the recorded ones: numerical agreement to the "
        "comparison tolerance, not bitwise identity of the runs)"))
    return 1 if bad else 0


def _verify(workers: int) -> int:
    from . import compare, paths
    problems = prerequisite_problems(published=True)
    if problems:
        print("verify recomputes the published results from the exact raw runs they record (signatures/runs, not in "
              "Git, about 370 MB) and does not run without them:", *problems, sep="\n  ")
        print("python -m eco_signatures runs lists every file.  Without the raw runs, python -m eco_atlas audit checks "
              "the committed outputs (and says RAW_INPUTS_NOT_VERIFIED).  Regenerated runs do not in general have the "
              "recorded bytes: compute from them with `python -m eco_signatures all --output DIR` and compare with "
              "`python -m eco_signatures compare DIR`.")
        return 1
    tmp = Path(tempfile.mkdtemp(prefix="eco-signatures-verify-"))
    env = _env(ECO_SIGNATURES_OUTPUT=str(tmp), PYTHONDONTWRITEBYTECODE="1")
    print(f"regenerating the stage-3 results from the raw inputs into {tmp}", flush=True)
    r = subprocess.run([sys.executable, "-m", "eco_signatures", "all", "--workers", str(workers)], env=env)
    if r.returncode:
        print(f"regeneration failed (exit status {r.returncode})")
        return 1
    bad = compare.compare_outputs(compared_files(paths.RESULTS, tmp / "results"))
    print("verify:", "every stored stage-3 result reproduces from the raw inputs" if not bad else
          f"{bad} file(s) differ")
    return 1 if bad else 0


def _commands(rows, runs, args) -> list:
    """The production commands that create the missing files of ``rows``: (group, argv), in order."""
    from . import paths
    py, out = sys.executable, []
    for root in RUN_ROOTS:
        if not any(g == root and st == MISSING for g, _, st, _ in rows):
            continue
        target = _shown(Path(runs) / root)
        if not (Path(runs) / root / "plan.json").is_file():
            out.append((root, [py, "-m", "eco_library", "offfiducial", "plan", "--output", target, *RUN_ROOTS[root]]))
        out.append((root, [py, "-m", "eco_library", "offfiducial", "run", "--output", target, "--workers",
                           str(args.workers), "--budget", f"{args.budget:g}", "--only", *JOBS]
                    + (["--retry-failed"] if args.retry_failed else [])))
    for _, rel, st, _ in rows:
        if st == MISSING and rel in LONG_QH:
            script, a = LONG_QH[rel]
            out.append((QH_LONG, [py, (paths.STAGE_ROOT / "scripts" / script).relative_to(paths.REPO_ROOT).as_posix(),
                                  *a]))
    return out


def _run(cmd) -> int:
    from . import paths
    print("running:", " ".join(["python", *cmd[1:]]), flush=True)
    return subprocess.run(cmd, cwd=paths.REPO_ROOT, env=_ENV0).returncode


def _runs(args) -> int:
    from . import paths
    runs = paths.EXTRA_RUNS
    if args.rest not in ([], ["make"]):
        print("usage: python -m eco_signatures runs [make [--yes] [--workers N] [--budget S] [--only NAME ...] "
              "[--retry-failed]]")
        return 2
    unknown = sorted(set(args.only or ()) - set(RUN_ROOTS) - {QH_LONG})
    if unknown:
        print(f"--only takes {', '.join(RUN_ROOTS)} or {QH_LONG}; not {', '.join(unknown)}")
        return 2
    if args.workers < 1 or args.workers > (os.cpu_count() or 1):
        print(f"--workers must be between 1 and {os.cpu_count()}")
        return 2
    rows = raw_run_status(runs, only=args.only)
    n = _print_status(rows, runs)
    problems = prerequisite_problems(published=True, rows=rows, runs=runs)
    if args.rest != ["make"]:
        print("complete: every declared raw-run file is present with its recorded SHA-256" if not problems else
              "not complete as recorded:\n  " + "\n  ".join(problems))
        return 1 if problems else 0
    if n[UNREADABLE]:
        print("make: unreadable files are never overwritten; move them aside and run make again (nothing was run)")
        return 1
    todo = _commands(rows, runs, args)
    if not todo:
        print("make: nothing to do (no declared file is missing)")
        return 0
    if not args.yes:
        print(f"make would run {len(todo)} command(s) from {paths.REPO_ROOT} (several CPU-hours for the full set):")
        for _, cmd in todo:
            print("  " + " ".join(["python", *cmd[1:]]))
        print("Add --yes to run them.  Nothing was run.")
        return 0
    for root in RUN_ROOTS:
        for cmd in [c for g, c in todo if g == root]:
            code = _run(cmd)
            if code:
                print(f"make stopped: the command above failed with exit status {code} (a failed job is recorded in "
                      f"{_shown(runs / root)}/failures; --retry-failed runs it again)")
                return 1
    qh = [c for g, c in todo if g == QH_LONG]
    if qh:
        with ThreadPoolExecutor(max_workers=min(args.workers, len(qh))) as pool:
            codes = list(pool.map(_run, qh))
        failed = [" ".join(c[1:]) for c, code in zip(qh, codes) if code]
        if failed:
            print("make stopped: these long-QH commands failed:", *failed, sep="\n  ")
            return 1
    left = [r for r in raw_run_status(runs, only=args.only) if r[2] in (MISSING, UNREADABLE)]
    if left:
        print(f"make: {len(left)} declared file(s) still missing or unreadable, e.g. {left[0][1]}: a job the library "
              f"runner did not start within --budget {args.budget:g} s or before its parent jobs existed (run make "
              f"again), or one with a failure recorded in its root's failures/ folder (run make --yes --retry-failed)")
        return 1
    print("make: every declared raw-run file is present; python -m eco_signatures runs reports their state")
    return 0


def _parse(argv):
    p = argparse.ArgumentParser(prog="python -m eco_signatures", add_help=False)
    p.add_argument("command")
    p.add_argument("rest", nargs="*")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--output")
    p.add_argument("--exploratory", action="store_true")
    p.add_argument("--yes", action="store_true")
    p.add_argument("--budget", type=float, default=DEFAULT_BUDGET)
    p.add_argument("--only", nargs="+")
    p.add_argument("--retry-failed", action="store_true")
    try:
        return p.parse_args(argv)
    except SystemExit:
        return None


OPTIONS = {"runs": {"workers", "yes", "budget", "only", "retry_failed"}, "analyse": {"workers", "output", "exploratory"},
           "controls": {"output", "exploratory"}, "all": {"workers", "output", "exploratory"}, "verify": {"workers"}}


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] in STAGE4:
        print(f"'{argv[0]}' is stage 4: python -m eco_atlas {argv[0]} (signature-atlas/)")
        return 2
    args = _parse(argv) if argv and argv[0] in COMMANDS else None
    if args is None:
        print(__doc__)
        return 2
    cmd = args.command
    defaults = vars(_parse([cmd]))
    given = {k for k, v in vars(args).items() if k not in ("command", "rest") and v != defaults[k]}
    if given - OPTIONS.get(cmd, set()) or (args.rest and cmd not in ("runs", "compare")) or \
            (cmd == "compare" and len(args.rest) != 1):
        print(f"python -m eco_signatures {cmd}: unexpected arguments (python -m eco_signatures lists the commands)")
        return 2
    from . import paths
    problems = paths.checkout_problems()
    if problems:
        print("cannot run:", *problems, sep="\n  ")
        return 2
    if cmd == "runs":
        return _runs(args)
    if cmd == "verify":
        return _verify(args.workers)
    if cmd == "compare":
        return _compare(args.rest[0])
    from . import adapter
    if cmd == "check":
        lib = adapter.load_library()
        for e in lib.entries.values():
            print(f"{e.entry_id:26s} {e.state:13s} {len(e.checks)} checks passed")
        print(lib.cross_checks)
        return 0
    if args.output:
        out = Path(args.output).resolve()
        if out / "results" == (paths.STAGE_ROOT / "results").resolve():
            print(f"--output {args.output} is the published folder's parent: give another folder")
            return 2
        env = _env(ECO_SIGNATURES_OUTPUT=str(out), PYTHONDONTWRITEBYTECODE="1")
        child = [sys.executable, "-m", "eco_signatures", cmd] + (["--workers", str(args.workers)] if cmd != "controls"
                                                                 else []) + (["--exploratory"] if args.exploratory else [])
        return subprocess.run(child, env=env).returncode
    published = _is_published_target()
    if args.exploratory and published:
        print("--exploratory writes only outside the published folder: add --output DIR")
        return 2
    problems = _isolated_problems(published, args.exploratory)
    if problems:
        return _refuse_writing(problems, published)
    if not published:
        print(f"writing into {paths.RESULTS}" + (" an exploratory analysis (incomplete raw runs accepted): not the "
                                                 "published results" if args.exploratory else ""), flush=True)
    lib = None
    if cmd in ("analyse", "all"):
        from . import signatures
        lib = adapter.load_library()
        signatures.analyse_library(lib, workers=args.workers)
        print("results/signatures.json written")
    if cmd in ("controls", "all"):
        _targeted(lib)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
