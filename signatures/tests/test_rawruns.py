"""The raw-run driver and the write guard of the stage-3 command line (python -m eco_signatures runs, analyse, controls,
all, verify, compare): the declared campaign against the analysis's own declarations and the published results, file
states on small fixtures, the opt-in and no-overwrite rules of ``runs make``, the refusals before anything is written,
and compare's matching of regenerated raw-run hashes, and the isolation of the raw-run check from the analysis's
environment.  No raw run is computed here."""
import contextlib
import hashlib
import io
import json
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from eco_signatures import __main__ as cli
from eco_signatures import compare, controls, numerics, paths, qhlong

RUNS_PRESENT = (paths.EXTRA_RUNS / "E0-B0" / "plan.json").is_file()


@pytest.fixture(autouse=True)
def _restore_environment():
    """The raw-run checks import the library's runner, which sets its thread variables in os.environ: keep them out of
    the subprocesses of other tests."""
    saved = dict(os.environ)
    yield
    os.environ.clear()
    os.environ.update(saved)


def _run_main(argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = cli.main(argv)
    return code, out.getvalue()


def test_declared_campaign_is_what_the_analysis_reads(tmp_path):
    """RUN_ROOTS are the roots numerics and controls read, planned with their declared block or experiment change;
    every plan runs JOBS and leaves NOT_RUN; LONG_QH is exactly the 22 records the published long-QH result records,
    each made by the command whose output name the scripts derive from its arguments; every raw-run file the published
    results record is declared (the others are the two BS profile controls of each root, run and never read)."""
    from eco_library import offfiducial
    declared = {cli._runs_prefix() + rel for _, rel, _, _ in cli.raw_run_status(tmp_path)}
    recorded = cli.recorded_raw_inputs()
    assert len(declared) == 337 and len(recorded) == 323 and set(recorded) <= declared
    profiles = {f"{cli._runs_prefix()}{root}/{offfiducial.output_path(Path(), cli.declared_plan(root)['jobs'][lb]).as_posix()}"
                for root in cli.RUN_ROOTS for lb in ("BS_PROFILE_5001", "BS_PROFILE_10001")}
    assert declared - set(recorded) == profiles
    assert set(cli.RUN_ROOTS) == set(numerics.BLOCK_ROOT.values()) | set(controls.EXPERIMENTS.values())
    assert len(cli.JOBS) == len(set(cli.JOBS)) == 44 and not set(cli.JOBS) & set(cli.NOT_RUN)
    for block, root in numerics.BLOCK_ROOT.items():
        plan = cli.declared_plan(root)
        assert plan.get("block") == (None if block == "B0" else block)
        assert set(plan["jobs"]) == set(cli.JOBS) | set(cli.NOT_RUN)
    e0 = cli.declared_plan("E0-B0")
    for tag, root in controls.EXPERIMENTS.items():
        plan = cli.declared_plan(root)
        changed = {k for k in plan["experiment"] if plan["experiment"][k] != e0["experiment"][k]}
        assert {k: plan["experiment"][k] for k in changed} == controls.EXPERIMENT_CHANGES[tag]
        assert {m: p["params"] for m, p in plan["points"].items()} == {m: p["params"] for m, p in e0["points"].items()}
    recorded = json.loads((paths.STAGE_ROOT / "results" / "qh_long_packets.json").read_text(encoding="utf8"))["inputs"]
    assert {cli._runs_prefix() + rel for rel in cli.LONG_QH} == set(recorded)
    for rel, (script, args) in cli.LONG_QH.items():
        if script == "qh_long_record.py":
            x_r = float(args[1]) if len(args) > 1 else 600.0
            tag = ("" if x_r == 200.0 else f"-xR{x_r:g}") + ("" if "--default-grid" in args else "-fftgrid")
            assert rel == f"qh-long/qh-EplM-1e+08-T1000-{args[0]}{tag}.npz"
        else:
            assert args[0] in qhlong.CHANGES or args[0] == "independent"
            name = f"independent-dx{float(args[1]):g}" if args[0] == "independent" else f"{args[0]}-{args[1]}"
            assert rel == f"qh-long-controls/{name}.npz"
    assert {paths.EXTRA_RUNS / rel for rel in cli.LONG_QH} >= set(qhlong.PROD.values())


def _fixture(tmp_path):
    """A runs folder holding E0-B0's declared plan and three job files of junk bytes."""
    from eco_library import offfiducial
    runs = tmp_path / "runs"
    plan = cli.declared_plan("E0-B0")
    (runs / "E0-B0").mkdir(parents=True)
    (runs / "E0-B0" / "plan.json").write_bytes(offfiducial.canonical_json(plan).encode() + b"\n")
    files = [f"E0-B0/{offfiducial.output_path(Path(), plan['jobs'][lb]).as_posix()}" for lb in cli.JOBS[:3]]
    for rel in files:
        (runs / rel).parent.mkdir(parents=True, exist_ok=True)
        (runs / rel).write_bytes(rel.encode())
    return runs, files


def test_file_states(tmp_path, monkeypatch):
    runs, files = _fixture(tmp_path)
    recorded = {files[0]: hashlib.sha256(files[0].encode()).hexdigest(), files[1]: "0" * 64}
    state = {rel: st for _, rel, st, _ in cli.raw_run_status(runs, recorded, only=["E0-B0"])}
    assert len(state) == 45 and state["E0-B0/plan.json"] == cli.PRESENT
    assert (state[files[0]], state[files[1]], state[files[2]]) == (cli.OK, cli.UNREADABLE, cli.UNREADABLE)
    assert sum(st == cli.MISSING for st in state.values()) == 41
    monkeypatch.setattr(cli, "_readable", lambda path, job=None: "")      # junk that would read back
    state = {rel: st for _, rel, st, _ in cli.raw_run_status(runs, recorded, only=["E0-B0"])}
    assert (state[files[0]], state[files[1]], state[files[2]]) == (cli.OK, cli.DIFFERS, cli.PRESENT)
    (runs / "E0-B0" / "plan.json").write_text("{}", encoding="utf8")      # not the declared plan
    assert cli.raw_run_status(runs, recorded, only=["E0-B0"])[0][2] == cli.UNREADABLE


def test_prerequisites_by_target(tmp_path):
    """Unreadable files stop every target; missing ones all but an exploratory target; files that are not the
    recorded ones the published folder (and verify) only."""
    rows = lambda *states: [("E0-B0", f"f{i}", s, "") for i, s in enumerate(states)]
    check = lambda r, **kw: cli.prerequisite_problems(rows=r, runs=tmp_path, **kw)
    assert check(rows(cli.OK, cli.PRESENT), published=True) == []
    assert check(rows(cli.OK, cli.DIFFERS), published=True) and check(rows(cli.OK, cli.DIFFERS), published=False) == []
    assert check(rows(cli.OK, cli.MISSING), published=False)
    assert check(rows(cli.OK, cli.MISSING), published=False, exploratory=True) == []
    assert check(rows(cli.UNREADABLE), published=False, exploratory=True)


def test_writing_commands_refuse_before_writing(tmp_path, monkeypatch):
    """With the raw runs absent, analyse, controls and all refuse before any analysis starts, on a check made in a
    separate process, and verify refuses too; the published results are untouched; --exploratory needs another output
    folder."""
    def started(*args, **kwargs):
        raise AssertionError("the analysis, or a raw-run check in the analysis's process, started")
    from eco_signatures import signatures
    monkeypatch.setattr(paths, "EXTRA_RUNS", tmp_path / "runs")
    monkeypatch.setattr(signatures, "analyse_library", started)
    monkeypatch.setattr(cli, "_targeted", started)
    published = {p.name: p.read_bytes() for p in (paths.STAGE_ROOT / "results").glob("*.json")}
    with monkeypatch.context() as m:
        m.setattr(cli, "prerequisite_problems", started)
        for argv in (["all"], ["analyse", "--workers", "2"], ["controls"]):
            code, out = _run_main(argv)
            assert code == 1 and "337 declared raw-run file(s) missing" in out and "Nothing was written" in out, argv
    code, out = _run_main(["verify"])
    assert code == 1 and "337 declared raw-run file(s) missing" in out and "Nothing was written" not in out
    assert _run_main(["all", "--exploratory"])[0] == 2
    assert _run_main(["all", "--output", str(paths.STAGE_ROOT)])[0] == 2
    assert _run_main(["verify", "--output", str(tmp_path)])[0] == 2              # verify writes nowhere else
    assert {p.name: p.read_bytes() for p in (paths.STAGE_ROOT / "results").glob("*.json")} == published


def test_the_raw_run_check_leaves_the_analysis_environment_alone(tmp_path):
    """The raw-run check imports the library's runner, which pins the BLAS threads of its process; the stage-3 results
    depend on the BLAS threading at roundoff level.  Before an analysis the check therefore runs in its own process:
    the analysis's process has not imported the runner or NumPy and keeps the caller's thread variables."""
    env = {k: v for k, v in os.environ.items() if not k.endswith("_NUM_THREADS") and k != "VECLIB_MAXIMUM_THREADS"}
    code = ("import os, sys; from pathlib import Path; from eco_signatures import __main__ as cli, paths; "
            "paths.EXTRA_RUNS = Path(sys.argv[1]); print(cli._isolated_problems(True, False)); "
            "print('eco_library.offfiducial' in sys.modules, 'numpy' in sys.modules, os.environ.get('OMP_NUM_THREADS'))")
    r = subprocess.run([sys.executable, "-c", code, str(tmp_path)], env=env, capture_output=True, text=True)
    lines = r.stdout.strip().splitlines()
    assert r.returncode == 0 and "337 declared raw-run file(s) missing" in lines[0], r.stdout + r.stderr
    assert lines[-1] == "False False None", r.stdout


def test_make_needs_yes_and_never_reruns_present_files(tmp_path, monkeypatch):
    """runs make lists the production commands and runs nothing without --yes; with it, it plans and runs a root
    whose files are missing with the declared jobs, and makes only the long-QH records that are missing.  An
    unreadable file stops it before anything runs.  Every command gets the environment the driver was started with."""
    runs = tmp_path / "runs"
    monkeypatch.setattr(paths, "EXTRA_RUNS", runs)
    calls, envs = [], []
    monkeypatch.setattr(cli.subprocess, "run", lambda cmd, **kw: calls.append(cmd) or envs.append(kw.get("env"))
                        or SimpleNamespace(returncode=0))
    kept = runs / "qh-long-controls" / "base-coarse.npz"
    kept.parent.mkdir(parents=True)
    np.savez(kept, t=np.arange(3.0), correction=np.zeros(3), detail=np.array(json.dumps({"variant": "base"})))
    before = kept.read_bytes()
    code, out = _run_main(["runs", "make", "--only", "E0-B1", "qh-long"])
    assert code == 0 and calls == [] and "Add --yes" in out
    code, out = _run_main(["runs", "make", "--yes", "--workers", "2", "--only", "E0-B1", "qh-long"])
    assert code == 1 and "still missing" in out                     # the stand-in commands made nothing
    root = str(runs / "E0-B1")
    assert calls[0][1:] == ["-m", "eco_library", "offfiducial", "plan", "--output", root, "--block", "B1"]
    assert calls[1][1:8] == ["-m", "eco_library", "offfiducial", "run", "--output", root, "--workers"]
    assert calls[1][calls[1].index("--only") + 1:] == list(cli.JOBS)
    made = {(Path(c[1]).name, tuple(c[2:])) for c in calls[2:]}
    assert made == {v for k, v in cli.LONG_QH.items() if k != "qh-long-controls/base-coarse.npz"}
    assert kept.read_bytes() == before and all(e is cli._ENV0 for e in envs)
    calls.clear()
    (runs / "qh-long" / "qh-EplM-1e+08-T1000-fine-xR600-fftgrid.npz").parent.mkdir(parents=True)
    (runs / "qh-long" / "qh-EplM-1e+08-T1000-fine-xR600-fftgrid.npz").write_bytes(b"truncated")
    code, out = _run_main(["runs", "make", "--yes", "--only", "qh-long"])
    assert code == 1 and calls == [] and "never overwritten" in out


@pytest.mark.parametrize("options", [["--workers", "0"], ["--only", "unknown-root"]])
def test_make_dry_run_rejects_invalid_arguments(tmp_path, monkeypatch, options):
    """Success without --yes is not a usage error, but invalid arguments still are; nothing is run or written."""
    runs = tmp_path / "runs"
    monkeypatch.setattr(paths, "EXTRA_RUNS", runs)

    def started(*args, **kwargs):
        raise AssertionError("a simulation started during the dry run")

    monkeypatch.setattr(cli, "_run", started)
    code, _ = _run_main(["runs", "make", *options])
    assert code == 2 and not runs.exists()


@pytest.mark.skipif(not RUNS_PRESENT, reason="the raw runs (signatures/runs) are not in Git")
def test_local_raw_runs_are_the_recorded_ones():
    """The raw runs of this checkout: every file the published results record has its recorded SHA-256; the only
    files they do not record are the two BS profile controls of each root (run, never read)."""
    rows = cli.raw_run_status()
    assert {st for _, _, st, _ in rows} == {cli.OK, cli.PRESENT}
    assert sorted({rel.split("/")[0] for _, rel, st, _ in rows if st == cli.PRESENT}) == sorted(cli.RUN_ROOTS)
    assert sum(st == cli.PRESENT for _, _, st, _ in rows) == 2 * len(cli.RUN_ROOTS)
    assert cli.prerequisite_problems(published=True, rows=rows) == []


def test_compare_matches_regenerated_raw_hashes(tmp_path):
    """compare pairs the hash each result set records for the same raw-run file (a regenerated run has other bytes);
    every other value must still agree."""
    def results(root, archive_sha, value=1.0):
        cp = {"root": "signatures/runs/E0-B0", "plan_sha256": "a" * 64, "archives": {"L": archive_sha},
              "archive_files": {"L": "records/x.h5"}}
        docs = {"signatures.json": {"entries": {"x": {"controls_provenance": cp, "value": value}}},
                "unlisted_poles.json": {}, "controls.json": {"runs": {}}, "qh_long_packets.json": {"inputs": {}}}
        (root / "results").mkdir(parents=True)
        for name, doc in docs.items():
            (root / "results" / name).write_text(json.dumps(doc), encoding="utf8")
        return root / "results"
    stored, regen, changed = (results(tmp_path / "s", "b" * 64), results(tmp_path / "r", "c" * 64),
                              results(tmp_path / "c", "c" * 64, value=2.0))
    pairs = cli.raw_hash_pairs(stored, regen)
    assert ("b" * 64, "c" * 64) in pairs
    with contextlib.redirect_stdout(io.StringIO()):
        assert compare.compare_outputs(cli.compared_files(stored, regen), pairs) == 0
        assert compare.compare_outputs(cli.compared_files(stored, regen)) == 1
        assert compare.compare_outputs(cli.compared_files(stored, changed), cli.raw_hash_pairs(stored, changed)) == 1
