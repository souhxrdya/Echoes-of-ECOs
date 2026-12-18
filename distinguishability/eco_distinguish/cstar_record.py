"""The E0 record at C* (RESULTS.md section 14, step 3), made with the frozen library's own code.

Block CSTAR is block B1's point set with GS at the compactness that results/cstar.json gives for the record
(0.47716923).  Block CSTAR2 is the same for the second target of eco_distinguish.cstar, WH 2.05: GS at C*(2.05)
of results/cstar-wh2.05.json (0.46634595), the record in results/cstar-record-wh2.05/ and its raw runs in
distinguishability/runs/cstar-wh2.05 (``cstar-record --target 2.05``).  Blocks CSTAR3 and CSTAR4 are the same for
WH 2.0005 and WH 2.02 (C*(2.0005), C*(2.02); slugs -wh2.0005 and -wh2.02).  The library's planner accepts any named
block; its command line accepts only the declared ones, so the plan is made through
``eco_library.offfiducial.ensure_plan``.  Only the 11 GS jobs run: three GS levels, three levels of the matched BH
reference (BHGS) and the five controls of the GS point.  The plan's WH, BS and QH
points repeat block B1; they are not run, the block report calls them INCONCLUSIVE (sequence incomplete) and no
entry is made for them.

Every number of the record comes from library functions called unchanged: the runner, the block report, the
verification and the block summary; the transfer validation; the mode continuation; the reflection
coefficients; the two per-entry studies (transfer-gate review, record length); and the export.  The library's
catalogue assembly loops over its four declared blocks and over every point of a plan.  This module therefore
repeats the GS part of that assembly for one block (``base_catalogue`` repeats catalogue_base.assemble,
``catalogue_11`` repeats catalogue.assemble_pair), and the export runs with the block registered in memory.
``rebuild`` validates the repetition.  It runs block B1's 44 jobs that stage 3 re-ran (the same plan) afresh with
the library's runner and the same steps on their 11 GS archives, and the result must equal the frozen
gs-compactness-0.47-E0 under the library's own comparison rule (eco_library.pipeline, ``compare``).  The fresh
archives' arrays are also compared with stage 3's archives of the same jobs (signatures/runs/E0-B1; since the
wormhole throat correction of 2026-12-18 a copy of the library's own B1 run, before it a re-run made before the
library's gs_modes fix).

Modes.  The GS pole comes from the library's own call, ``modes.gs_modes(target)`` as in ``modes.compute_point``,
continued from the frozen seed at 0.47; at C* the path is 0.47 -> 0.47716923, one step (at C*(2.05)
0.47 -> 0.46634595, also one step).  Before the library's fix
(RESULTS.md, section 14) a target within 0.0025 of 0.47 took no step and was given the 0.47 root, so this module
checks that the path ends at the record's compactness.

Writes: the library's runs layout under distinguishability/runs/ (not tracked) and the one-entry library
results/cstar-record/ (catalogue.json, entries-index.json, entries/<entry>.h5, build.json; the validation
rebuild-gs-0.47.json, which serves every target) or results/cstar-record-wh<r0>/.  It never writes under
response-library/, signatures/, signature-atlas/ or baseline/.
"""
from __future__ import annotations

import copy
import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Optional
from unittest import mock

import numpy as np

from .cstar import DEFAULT, Target, out_file as cstar_file

STAGE_DIR = Path(__file__).resolve().parents[1]
REPO = STAGE_DIR.parent
CSTAR_JSON = STAGE_DIR / "results" / "cstar.json"
RUNS_DIR = STAGE_DIR / "runs"                              # not tracked (.gitignore)
RECORD_DIR = STAGE_DIR / "results" / "cstar-record"
BUILD_FILE = RECORD_DIR / "build.json"
REBUILD_FILE = RECORD_DIR / "rebuild-gs-0.47.json"
B1_RERUN = REPO / "signatures" / "runs" / "E0-B1"          # stage 3's B1 re-run (read only): plan, jobs, arrays
LIBRARY_RESULTS = REPO / "response-library" / "results"
PROTECTED = tuple(REPO / d for d in ("response-library", "signatures", "signature-atlas", "baseline"))
BLOCK = "CSTAR"
MODEL = "GS"
GS_JOBS = ("GS_coarse", "GS_medium", "GS_fine", "BHGS_coarse", "BHGS_medium", "BHGS_fine",
           "GS_RIGHT_DOMAIN", "GS_HALF_TIMESTEP", "BHGS_HALF_TIMESTEP", "BHGS_RIGHT_DOMAIN", "BHGS_LEFT_DOMAIN")
# Study inputs of the catalogue that hold no row of a new GS entry: copied from the library unchanged.
COPIED_STUDIES = ("robustness-report-summary.json", "bs-mode-matching-study.json", "qh-kernel-study.json",
                  "waveform-audit.json", "edge-robustness-o120.json")
REBUILT_ENTRY = "gs-compactness-0.47-E0"
DEVIATIONS = [
    "plan: eco_library.offfiducial.ensure_plan with the undeclared block name (the command line accepts only "
    "B1-B3); block B1's points with GS replaced",
    "jobs: only the 11 GS jobs run (offfiducial run --only); the plan's WH, BS and QH points are block B1's, are "
    "not run and get no entry",
    "verification: offfiducial verify fails the 42 jobs that have no archive; the 11 GS archives must read back "
    "VERIFIED with every check passed",
    "block summary: scripts/summarize_offfiducial_run.py repeated with the sequences that were not run left out "
    "(the script reads every sequence's refinement)",
    "assembly: the library's per-entry assembly (catalogue_base.assemble, catalogue.assemble_pair) repeated for "
    "one block and the GS point; sequences that were not run are left out of adaptive_refinement_triggered",
    "studies: the transfer-gate review and the record-length rows of this catalogue are computed with the "
    "library's study code; the other study inputs are copied from response-library/results/checks",
    "export: interface_export.export_entry with the block added to catalogue_base.BLOCK_ROOTS in memory",
]


def writable(path) -> Path:
    """The resolved path, if it lies outside every earlier stage; PermissionError otherwise."""
    p = Path(path).resolve()
    for q in PROTECTED:
        q = q.resolve()
        if p == q or q in p.parents:
            raise PermissionError(f"refusing to write under {q}: {p}")
    return p


def _sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _source_sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _dumps(value) -> str:
    """The library's JSON format (pipeline._write_json), with LF line ends on every platform."""
    return json.dumps(value, indent=1, sort_keys=True, allow_nan=False) + "\n"


def _write_json(path, value) -> Path:
    path = writable(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(_dumps(value).encode("utf8"))
    tmp.replace(path)
    return path


def _read(path):
    return json.loads(Path(path).read_text(encoding="utf8"))


class Layout:
    """The library's runs layout for one block: <work>/runs/{blocks/<block>, transfer-modes, reflection,
    summaries}.  <work> is the working folder of the library's record-length script."""

    def __init__(self, work, block: str):
        self.work = writable(work)
        self.lib = self.work / "runs"
        self.block = block
        self.root_name = f"blocks/{block}"
        self.root = self.lib / self.root_name
        self.summaries = self.lib / "summaries"
        self.physics = self.lib / "transfer-modes"
        self.reflection = self.lib / "reflection"
        self.summary_file = self.summaries / f"block-{block}.json"


def record_dir(t: Target = DEFAULT) -> Path:
    return STAGE_DIR / "results" / f"cstar-record{t.slug}"


def build_file(t: Target = DEFAULT) -> Path:
    return record_dir(t) / "build.json"


def command(t: Target = DEFAULT) -> str:
    return "python -m eco_distinguish cstar-record" + ("" if t == DEFAULT else f" --target {t.key}")


def cstar_layout(t: Target = DEFAULT) -> Layout:
    return Layout(RUNS_DIR / f"cstar{t.slug}", t.block)


def rebuild_layout() -> Layout:
    return Layout(RUNS_DIR / "rebuild-0.47", "B1")


def record_compactness(t: Target = DEFAULT) -> float:
    return float(_read(cstar_file(t))["for_the_e0_record"]["compactness"])


def block_points(gs_compactness: float) -> dict:
    """Block B1's points with GS replaced."""
    from eco_library import catalogue_base as cb
    points = {m: dict(v) for m, v in cb.BLOCKS["B1"].items()}
    points[MODEL] = {"compactness": float(gs_compactness)}
    return points


# ----------------------------------------------------------------------------------------------- the block

def make_plan(lay: Layout, points: dict) -> dict:
    from eco_library import offfiducial as off
    lay.root.mkdir(parents=True, exist_ok=True)
    return off.ensure_plan(off._root(lay.root), None, points, lay.block)


def run_jobs(lay: Layout, workers: int, budget: float) -> int:
    """The library's budgeted, resumable runner on the GS jobs only."""
    from eco_library import offfiducial as off
    return off.main(["run", "--output", str(lay.root), "--only", *GS_JOBS, "--workers", str(workers),
                     "--budget", str(budget)])


def outstanding(lay: Layout, plan: dict) -> list:
    from eco_library import offfiducial as off
    return [j for j in GS_JOBS if not off.output_path(lay.root, plan["jobs"][j]).exists()]


def block_summary(root, report_path, manifest_path, output) -> dict:
    """response-library/scripts/summarize_offfiducial_run.py ``main``, unchanged except that sequences without
    refinement data (jobs not run) are left out: the script reads every sequence's refinement."""
    root = Path(root)
    report = _read(report_path)
    manifest = _read(manifest_path)
    plan = _read(root / "plan.json")
    files = dict(manifest["files_sha256"])
    rel = lambda p: Path(p).resolve().relative_to(root.resolve()).as_posix()
    files[rel(manifest_path)] = _sha256(manifest_path)
    files[rel(report_path)] = _sha256(report_path)
    keep = ("state", "p_observed", "fine_error_estimate_L2", "fine_relative_error_estimate")
    sequences = {n: {"state": s["state"], "refinement_kind": s.get("refinement_kind"), "actual_h": s.get("actual_h"),
                     "windows": {w: {k: v.get(k) for k in keep} for w, v in s["refinement"].items()},
                     **({"fixed_background": s["fixed_background"]["identical"]} if "fixed_background" in s else {})}
                 for n, s in report["sequences"].items() if "refinement" in s}
    controls = {n: {"state": c["state"], "factor_key": c.get("factor_key"), "base": c["base"],
                    "variant": c["variant"], "field": c["field"], "estimate_sequence": c["estimate_sequence"],
                    "windows": {w: {k: v.get(k) for k in ("state", "difference_L2", "relative_difference",
                                                          "fraction_of_conditional_refinement_estimate")}
                                for w, v in c["windows"].items()}}
                for n, c in report["controls"].items()}
    residuals = {n: {w: {k: v.get(k) for k in ("state", "relative_error_estimate", "fine_residual_L2",
                                               "error_estimate_L2")} for w, v in r["paired_budget"].items()}
                 for n, r in report["residuals"].items()}
    points = {n: {k: p.get(k) for k in ("outcome", "reasons", "params", "fiducial", "model")} |
              {"windows": {w: {k: v.get(k) for k in ("state", "eco_relative_estimate", "bh_relative_estimate",
                                                      "residual_relative_budget", "correction_relative_estimate",
                                                      "non_subdominant_controls_relative_difference")}
                           for w, v in p.get("windows", {}).items()},
                 "missing_coverage": [f"{s}:{f}" for s, fs in p.get("control_coverage", {}).items()
                                      for f, row in fs.items() if row["status"] == "MISSING"]}
              for n, p in report["points"].items()}
    producers = [{"labels": len(p["labels"]), **{k: p["provenance"].get(k) for k in (
        "git_commit", "git_dirty", "python", "numpy", "scipy", "h5py", "platform", "plan_sha256", "cpu_count")}}
        for p in report["producer_provenance"].values()]
    summary = {"summary_version": "offfiducial-run-summary/0.1", "root_name": root.name,
               "plan_version": plan["plan_version"], "plan_sha256": report["plan_sha256"],
               "experiment": plan.get("experiment"), "experiment_fingerprint": plan.get("experiment_fingerprint"),
               "windows_M": plan.get("common_experiment", {}).get("windows_M"),
               "report_file": rel(report_path), "manifest_file": rel(manifest_path),
               "archive_sha256": dict(sorted(files.items())),
               "jobs": len(plan["jobs"]), "unavailable": report["unavailable"],
               "job_failed_checks": {k: v for k, v in report["job_failed_checks"].items() if v},
               "producer_provenance": producers, "points": points, "sequences": sequences,
               "residual_budgets": residuals, "controls": controls,
               "control_coverage": report["control_coverage"],
               "qh_independent_gate": report["qh_independent"]["gate"],
               "runtime_regression": report["runtime_regression"],
               "bs_background": {"turning_point": (report["bs_background"]["sequence"] or {}).get("turning_point"),
                                 "table_benchmark": {n: {q: {k: v.get(k) for k in ("passed", "table", "central")}
                                                         for q, v in c["comparison"].items()}
                                                     for n, c in ((report["bs_background"]["table_benchmark"] or {})
                                                                  .get("configurations", {}).items())}},
               "statements": report["statements"]}
    _write_json(output, summary)
    return summary


def report_and_summary(lay: Layout, plan: dict) -> dict:
    """The library's block report and verification manifest (once per root), and the block summary."""
    from eco_library import offfiducial as off
    extra = [j for j in plan["jobs"] if j not in GS_JOBS and off.output_path(lay.root, plan["jobs"][j]).exists()]
    if extra:
        raise RuntimeError(f"archives of jobs outside the GS set: {extra}")
    if not lay.summary_file.exists():
        latest = lambda d: sorted((lay.root / d).glob("*.json"))[-1]
        if not (lay.root / "reports").exists():
            off.main(["report", "--output", str(lay.root)])     # exit 1: the other points' jobs have no archive
        if not (lay.root / "manifests").exists():
            off.main(["verify", "--output", str(lay.root)])     # exit 1, for the same reason
        block_summary(lay.root, latest("reports"), latest("manifests"), lay.summary_file)
    summary = _read(lay.summary_file)
    manifest = _read(lay.root / summary["manifest_file"])
    readback = {j: manifest["readback"][j] for j in GS_JOBS}
    bad = {j: r for j, r in readback.items()
           if r["archive_state"] != "VERIFIED" or r.get("record_check_state") != "PASSED"}
    if bad:
        raise RuntimeError(f"GS archives that do not read back cleanly: {bad}")
    return {"gs_readback": {j: r["archive_state"] + "/" + r["record_check_state"] for j, r in readback.items()},
            "gs_point": summary["points"][MODEL]}


def transfer_step(lay: Layout) -> dict:
    """The library's FD transfer validation of the GS point (as pipeline.transfer_point)."""
    from eco_library import transfer
    lay.physics.mkdir(parents=True, exist_ok=True)
    for h5 in lay.physics.glob("transfer-*.h5"):
        if not h5.with_suffix(".json").exists():
            h5.unlink()                                   # interrupted while writing
    done = [_read(p) for p in lay.physics.glob("transfer-*.json")]
    found = [d for d in done if d["root_name"] == lay.root.name and d["model"] == MODEL]
    summary = found[0] if found else transfer.validate(lay.root, MODEL, lay.physics)
    if summary["state"] != "VALIDATED_AGAINST_TD":
        raise RuntimeError(f"GS transfer state {summary['state']}")
    return {"state": summary["state"], "gate": {w: g["state"] for w, g in summary["gate"].items()}}


def modes_step(lay: Layout, value: float) -> dict:
    """The GS poles at ``value`` by modes.compute_point's own call, gs_modes(target), continued from the frozen
    fiducial seeds; written in compute_point's format without its wall time, so that a rebuild writes the same
    bytes."""
    from eco_library import modes
    path = lay.physics / f"gs-{float(value)!r}.json"
    if not path.exists():
        rows = modes.gs_modes(target=float(value))
        for row in rows:
            end = row["continuation"][-1]["parameter"]
            if end != float(value) or not row.get("continuation_accepted"):
                raise RuntimeError(f"{row['branch_id']}: continuation ends at {end} (accepted "
                                   f"{row.get('continuation_accepted')}), not at {value}")
        lay.physics.mkdir(parents=True, exist_ok=True)
        _write_json(path, {"version": "modes/0.1", "model": MODEL, "value": float(value), "region": modes.REGION,
                           "tolerance": modes.TOLERANCE, "modes": rows})
    data = _read(path)
    return {"file": path.name, "rows": [{"branch_id": r["branch_id"], "omega": r["omega"], "evidence": r["evidence"],
                                         "sigma_num": r["sigma_num"],
                                         "path": [c["parameter"] for c in r["continuation"]]} for r in data["modes"]]}


# -------------------------------------------------------------------------------------- catalogue assembly

def base_catalogue(lay: Layout) -> dict:
    """catalogue_base.assemble for one block and its GS point: the library's loop body, unchanged except that
    sequences without refinement data (jobs not run) are left out of adaptive_refinement_triggered."""
    from eco_library import offfiducial as off
    from eco_library.catalogue_base import (ACCEPTANCE_WINDOWS, CATALOGUE_VERSION, DOMAINS, RESOLUTION_FRACTION,
                                            ROBUSTNESS_SUMMARY, _mode_rows, _physics_index, bh_reference,
                                            observable_resolution)
    library, results = lay.lib, lay.summaries
    transfers, modes = _physics_index(library)
    robustness = _read(results / ROBUSTNESS_SUMMARY)
    entries, blocks = [], {}
    block, root_name = lay.block, lay.root_name
    root = library / root_name
    plan = _read(root / "plan.json")
    summary = _read(lay.summary_file)
    integrity = off.integrity_check(root, summary["archive_sha256"])
    report = off.make_report(plan, root, None, [], mode="historical")
    triggered = {n: [w for w in ACCEPTANCE_WINDOWS if s["refinement"][w]["state"] in
                     ("ORDER_NOT_CONFIRMED", "AGREEMENT_AT_FLOOR")]
                 for n, s in report["sequences"].items() if n not in ("BS_PROFILE", "QH_PDE") and "refinement" in s}
    blocks[block] = {"root": root_name, "plan_sha256": off.plan_sha256(plan), "plan_version": plan["plan_version"],
                     "integrity": {k: integrity[k] for k in ("state", "checked", "matched", "mismatched", "missing")},
                     "unavailable": report["unavailable"],
                     "adaptive_refinement_triggered": {n: w for n, w in triggered.items() if w},
                     "producer_provenance": [{k: p["provenance"].get(k) for k in (
                         "git_commit", "git_dirty", "python", "numpy", "scipy", "h5py", "platform")}
                         for p in report["producer_provenance"].values()],
                     "runtime_regression": report["runtime_regression"].get("state")}
    model, point = MODEL, plan["points"][MODEL]
    decision = report["points"][model]
    resolution = observable_resolution(report, model, point)
    reasons = list(decision["reasons"])
    if decision["outcome"] == "REJECTED":
        state = "REJECTED"
    else:
        unresolved = [w for w in ACCEPTANCE_WINDOWS if resolution[w]["state"] != "RESOLVED"]
        if unresolved:
            reasons.append("observable not resolved in: " + ", ".join(unresolved))
        state = "ACCEPTED_V1" if decision["outcome"] == "ACCEPTED_PILOT_SCOPE" and not unresolved else "INCONCLUSIVE"
    param = DOMAINS[model]["parameter"]
    value = point["params"][param]
    seqs = [point["sequence"]] + [point[k] for k in ("correction_sequence", "bh_sequence") if point.get(k)]
    records = {s: [{"label": label, "identity": plan["jobs"][label]["identity"],
                    "file": f"{root_name}/{off.output_path(Path('.'), plan['jobs'][label]).as_posix()}",
                    "sha256": summary["archive_sha256"].get(off.output_path(Path('.'), plan['jobs'][label]).as_posix())}
                   for label in plan["sequences"][s]["labels"]] for s in seqs}
    transfer = transfers.get((Path(root_name).name, model))
    mode_entry = modes.get((model, float(value)))
    entry = {
        "entry_id": f"{model.lower()}-{param}-{value:.6g}-E0",
        "model": model, "params": point["params"], "domain_role": DOMAINS[model]["points"].get(value),
        "block": block, "experiment": plan["experiment"], "experiment_fingerprint": plan["experiment_fingerprint"],
        "windows_M": plan["common_experiment"]["windows_M"], "state": state, "reasons": reasons,
        "plan_decision": decision["outcome"],
        "window_states": {w: v["state"] for w, v in decision.get("windows", {}).items()},
        "observable_resolution": resolution,
        "refinement": {s: {w: {k: report["sequences"][s]["refinement"][w].get(k) for k in
                               ("state", "p_observed", "fine_relative_error_estimate")}
                           for w in ACCEPTANCE_WINDOWS} for s in seqs},
        "bh_reference": bh_reference(root, plan, point) if point.get("bh_sequence") else None,
        "control_coverage": {s: {f: r["status"] for f, r in fs.items()}
                             for s, fs in decision.get("control_coverage", {}).items()},
        "records": records,
        "transfer": None if transfer is None else {"state": transfer["summary"]["state"], "file": transfer["file"],
                                                   "sha256": transfer["sha256"],
                                                   "archive": transfer["summary"]["archive"],
                                                   "archive_sha256": transfer["summary"]["archive_sha256"],
                                                   "gate": transfer["summary"]["gate"]},
        "transfer_status": None,
        "modes": None if mode_entry is None else {"file": mode_entry["file"], "sha256": mode_entry["sha256"],
                                                  "rows": _mode_rows(mode_entry)},
        "modes_status": None,
        "robustness": (robustness["experiment_dependence"] and
                       {x: {obs: {w: v["state"] for w, v in ws.items()}
                            for obs, ws in b["points"][model].items()} if isinstance(b["points"][model], dict)
                        and "state" not in b["points"][model] else b["points"][model]
                        for x, b in robustness["experiment_dependence"].items()}) if block == "B0" else
                      "E0 only: source-width and observer dependence measured for block B0 points",
        "record_length_M": float(plan["common_experiment"]["t_end"]),
        "not_covered": [],
    }
    entries.append(entry)
    counts = {s: sum(e["state"] == s for e in entries) for s in ("ACCEPTED_V1", "INCONCLUSIVE", "REJECTED")}
    return {"catalogue_version": CATALOGUE_VERSION, "plan": "docs/METHOD.md", "domains": {
                m: {**d, "points": {f"{k:.12g}": v for k, v in d["points"].items()}} for m, d in DOMAINS.items()},
            "blocks": blocks, "counts": counts, "entries": entries,
            "policy": {"resolution_fraction": RESOLUTION_FRACTION, "acceptance_windows": list(ACCEPTANCE_WINDOWS),
                       "control_budget_fraction": .1, "estimates_are_error_bounds": False},
            "conventions": {"field": "Q_RW axial ell=2", "units": "G=c=M_ADM=1", "time": "exp(-i omega t)",
                            "spectrum": "X(omega)=int x(t) exp(+i omega t) dt", "norm": "sqrt(trapezoid(y^2, t)) on "
                            "inclusive window masks of the dt=0.07 cubic-spline common grid"},
            "statements": {"echo_classification": "NOT_COMPUTED", "detectability": "NOT_COMPUTED",
                           "total_error_bounds": "NONE", "bh_overtone_mapping": "NONE"}}


def reflection_step(lay: Layout, base: dict) -> dict:
    """The library's reflection coefficients of the entry (as pipeline.reflect) and their summary."""
    from eco_library import pipeline, reflection
    from eco_library.catalogue import INPUTS
    lay.reflection.mkdir(parents=True, exist_ok=True)
    pipeline._drop_unreadable(lay.reflection.glob("*.h5"), reflection.read)
    eid = base["entries"][0]["entry_id"]
    if not (lay.reflection / f"{eid}.h5").exists():
        reflection.main(["--catalogue", str(lay.summaries / "base-catalogue.json"), "--output", str(lay.reflection),
                         "--entries", eid])
    summary = reflection.summarize(lay.reflection)
    _write_json(lay.summaries / INPUTS["reflection"], summary)
    return {k: v["evidence"] for k, v in summary["points"][eid]["arrays"].items()}


def copy_studies(lay: Layout) -> None:
    """The study inputs that hold no row of a new GS entry, copied unchanged (as pipeline.base copies them)."""
    lay.summaries.mkdir(parents=True, exist_ok=True)
    for name in COPIED_STUDIES:
        shutil.copyfile(LIBRARY_RESULTS / "checks" / name, writable(lay.summaries / name))


def study_inputs(lay: Layout, base: dict) -> dict:
    """The two per-entry study inputs of this one-entry catalogue, made with the library's study code."""
    from eco_library import pipeline
    from eco_library.catalogue import INPUTS
    from eco_library.paths import LIBRARY_ROOT
    published = _read(LIBRARY_RESULTS / "checks" / INPUTS["transfer_review"])
    points = pipeline._script("studies/transfer_gate_review.py").review(base)
    _write_json(lay.summaries / INPUTS["transfer_review"], {
        "original_rule": published["original_rule"], "review": published["review"], "points": points,
        "source": "scripts/studies/transfer_gate_review.py review() on this catalogue's base entries "
                  "(eco_distinguish.cstar_record)"})
    out = writable(lay.summaries / INPUTS["record_length"])
    subprocess.run([sys.executable, str(LIBRARY_ROOT / "scripts" / "studies" / "record_length_requirements.py"),
                    "--output", str(out)], cwd=lay.work, check=True, stdout=subprocess.DEVNULL)
    eid = base["entries"][0]["entry_id"]
    rows = [r for r in _read(out)["rows"] if r["model"] == MODEL]
    return {"transfer_review": points[eid], "record_length": rows[0]}


def catalogue_11(lay: Layout, base: dict) -> dict:
    """catalogue.assemble_pair for this one-entry catalogue: the library's per-entry additions for a GS entry and
    its top-level fields, unchanged."""
    from eco_library import offfiducial as off
    from eco_library import catalogue as c
    from eco_library.interface_export import library_point_id
    library, results = lay.lib, lay.summaries
    out = copy.deepcopy(base)
    inputs = {k: _read(results / v) for k, v in c.INPUTS.items()}
    input_sha = {v: c._sha_file(results / v) for v in c.INPUTS.values()}
    edge = {(p["params"] and next(iter(p["params"].items()))): name
            for name, p in inputs["edge_robustness"]["points"].items()}
    lengths = {(r["model"], c._canon(r["params"])): r for r in inputs["record_length"]["rows"]}
    plan = _read(library / lay.root_name / "plan.json")
    for entry in out["entries"]:
        model, block, params = entry["model"], entry["block"], entry["params"]
        if model != MODEL or block != lay.block:
            raise ValueError("this assembly covers the GS entry of its own block only")
        root = library / lay.root_name
        point = plan["points"][model]
        metas = c._record_metas(root, plan, point["sequence"])
        identity = {"library_point_id": None, "model_definition": c.model_identity(model, metas),
                    "params_exact": c._exact(params), "experiment_fingerprint": entry["experiment_fingerprint"]}
        identity["library_point_id"] = library_point_id(model, params)
        core = {"model_id": identity["model_definition"]["model_id"], "definition_version": c.DEFINITION_VERSION,
                "frozen_declarations_sha256": identity["model_definition"]["frozen_declarations_sha256"],
                "params": identity["params_exact"], "experiment_fingerprint": entry["experiment_fingerprint"],
                "bs_equilibrium_request_sha256": (identity.get("bs_equilibrium") or {}).get("request_sha256"),
                "qh_prescription_version_sha256": (identity.get("qh_prescription") or {}).get(
                    "prescription_version_sha256")}
        identity["entry_identity_payload"] = core
        identity["entry_identity_sha256"] = c._sha_obj(core)
        identity.update(c.analysis_identities(model, params, identity))
        entry["identity"] = identity
        entry["declared_order"] = {s: plan["sequences"][s]["expected_order"] for s in entry["refinement"]}
        entry["order_band"] = off.POLICY["order_band"]
        entry["reflection"] = c._reflection(library, inputs["reflection"], entry["entry_id"], params)
        review = inputs["transfer_review"]["points"][entry["entry_id"]]
        entry["transfer"]["gate_review"] = {"windows": review["gate_late_full"], "all_windows": review["windows"],
                                            "original_rule": inputs["transfer_review"]["original_rule"],
                                            "independence": c.TRANSFER_SHARED,
                                            "file": c.INPUTS["transfer_review"],
                                            "file_sha256": input_sha[c.INPUTS["transfer_review"]]}
        ratio = max(review["gate_late_full"][w]["ratio_to_combined_budget"] for w in ("late", "full"))
        entry["independent_method"] = {
            "method": "frequency-domain transfer (seam scattering, damped Laplace inversion) versus direct TD",
            "state": "PASS" if all(entry["transfer"]["gate"][w]["state"] == "AGREES" for w in ("late", "full")) else "FAIL",
            "max_ratio_to_combined_budget_late_full": ratio, "shared_ingredients": c.TRANSFER_SHARED}
        key = next(iter(params.items()))
        observer = (c.COVERAGE_OBSERVER_B0 if block == "B0" else c.COVERAGE_OBSERVER_EDGE
                    if key in edge else "NOT_MEASURED (E0 only)")
        length = lengths[(model, c._canon(params))]
        entry["coverage"] = {
            "observer": observer, "source_width": ("MEASURED: sigma 3, 4, 5 M (docs/VALIDATION.md)"
                                                   if block == "B0" else "NOT_MEASURED (E0 only)"),
            "source_position": "NOT_STUDIED",
            "record_length": {k: length[k] for k in ("slowest_decay_time_M", "round_trip_M",
                                                     "record_needed_M_declared_rule", "decay_times_in_520M",
                                                     "echo_arrivals_M", "basis")},
            "record_length_file": c.INPUTS["record_length"]}
        if model == "GS" and length["decay_times_in_520M"] is not None and length["decay_times_in_520M"] < 5:
            entry["not_covered"] = entry["not_covered"] + [
                "ringing beyond the record end (the record holds %.2g slowest-pole decay times)"
                % length["decay_times_in_520M"]]
    c.guard_collisions(out["entries"])
    for entry in out["entries"]:
        entry["identity"]["analysis_param_hash_unique_in_catalogue"] = True
    out["catalogue_version"] = c.CATALOGUE_VERSION
    out["supersedes"] = {"catalogue_version": base["catalogue_version"], "file": f"runs/summaries/{c.BASE_FILE}",
                         "sha256": c._sha_file(results / c.BASE_FILE),
                         "rule": "1.0 stays unchanged and must still rebuild; 1.1 adds fields and changes no state"}
    out["changes_from_1_0"] = c.CHANGES
    out["inputs"] = {v: {"sha256": s} for v, s in input_sha.items()}
    out["domains"]["QH"]["validated_interval"] = c.QH_VALIDATED["EplM"]
    out["domains"]["QH"]["validated_basis"] = c.QH_VALIDATED["basis"]
    out["statements"] = {**out["statements"],
                         "modes": ("GS, WH: poles VERIFIED_BY_VARIATION, or UNQUANTIFIED without sigma_num where the "
                                   "variants agree to roundoff; not exhaustive; BS: withdrawn (" + c.BS_MODES_STATUS +
                                   "); QH: not computed"),
                         "reflection": "GS, WH: reflection 0.2 arrays; group delays only at RESOLVED frequencies",
                         "qh": "a prescription, not a spacetime; validated for E_Pl M in [1e8, 1e12] at gamma = 1",
                         "independent_method_gap": "BS waveforms (no independent-method comparison)",
                         "coverage": "observer: B0 points and GS 0.49, WH 2.0005; source width: B0 points; "
                                     "source position: not studied; records 520 M (docs/VALIDATION.md)"}
    out["counts"] = {s: sum(e["state"] == s for e in out["entries"]) for s in ("ACCEPTED_V1", "INCONCLUSIVE", "REJECTED")}
    return out


def export_step(lay: Layout, cat11: dict, out_dir, regenerate: str = command()) -> dict:
    """The library's export of the entry (block registered in memory), its audit, the catalogue and the index."""
    from eco_library import catalogue as c, catalogue_base as cb, interface_export as ie
    out_dir = writable(out_dir)
    entry = cat11["entries"][0]
    path = out_dir / "entries" / f"{entry['entry_id']}.h5"
    if path.exists():
        writable(path).unlink()                  # export_entry never overwrites; this module's own output
    for stale in (out_dir / "entries").glob("*.h5") if (out_dir / "entries").exists() else ():
        writable(stale).unlink()
    with mock.patch.dict(cb.BLOCK_ROOTS, {lay.block: lay.root_name}):
        path, _ = ie.export_entry(entry, lay.lib, out_dir / "entries", ie._Reports())
    header, arrays = ie.read_export(path)
    audit = ie.audit_export(header, arrays, entry)
    status = c.status_audit(cat11)
    if audit or status:
        raise RuntimeError(f"library audits failed: export {audit}, status {status}")
    cat_path = _write_json(out_dir / c.FILE, cat11)
    _write_json(out_dir / "entries-index.json", {
        "version": ie.VERSION, "catalogue_sha256": _sha256(cat_path),
        "exports": {entry["entry_id"]: ie.index_row(path, header)},
        "regenerate": f"{regenerate} (the library's code; raw runs under distinguishability/runs/, not tracked); "
                      "array checksums are in the file's manifest"})
    return {"export": path.name, "export_audit": audit, "status_audit": status}


# ---------------------------------------------------------------------------------------------- the build

def build(lay: Layout, gs_compactness: float, out_dir, workers: int = 4, budget: float = 14400.,
          verbose: bool = True, regenerate: str = command()) -> dict:
    """Every step for one block root; resumable (finished steps are read back)."""
    say = print if verbose else (lambda *a, **k: None)
    plan = make_plan(lay, block_points(gs_compactness))
    if outstanding(lay, plan):
        say(f"== time-domain jobs ({len(outstanding(lay, plan))} outstanding)", flush=True)
        run_jobs(lay, workers, budget)
        if outstanding(lay, plan):
            raise RuntimeError(f"jobs still outstanding: {outstanding(lay, plan)}; run the same command again")
    say("== block report, verification and summary", flush=True)
    block = report_and_summary(lay, plan)
    say("== transfer validation", flush=True)
    transfer = transfer_step(lay)
    say("== modes", flush=True)
    modes = modes_step(lay, gs_compactness)
    say("== base catalogue", flush=True)
    copy_studies(lay)
    base = base_catalogue(lay)
    _write_json(lay.summaries / "base-catalogue.json", base)
    say("== reflection coefficients", flush=True)
    reflection = reflection_step(lay, base)
    say("== studies", flush=True)
    studies = study_inputs(lay, base)
    say("== catalogue and export", flush=True)
    cat11 = catalogue_11(lay, base)
    export = export_step(lay, cat11, out_dir, regenerate)
    from eco_library import offfiducial as off
    entry = cat11["entries"][0]
    return {"entry_id": entry["entry_id"], "state": entry["state"], "reasons": entry["reasons"],
            "block": lay.block, "plan_sha256": off.plan_sha256(plan), "jobs_in_plan": len(plan["jobs"]),
            "jobs_run": list(GS_JOBS), "block_report": block, "transfer": transfer, "modes": modes,
            "reflection": reflection, "studies": studies, **export}


def load_record(run_library_audit: bool = True, controls: bool = True, t: Target = DEFAULT):
    """The one-entry library of the target's record through stage 3's adapter (every adapter check; the library's
    own export audit when ``run_library_audit``).  With ``controls`` and the raw block root present, the record's
    control waveforms come from that root (stage 3's ``controls_root`` hook)."""
    from eco_signatures import adapter
    rd = record_dir(t)
    lib = adapter.load_library(entries_dir=rd / "entries", catalogue=rd / "catalogue.json",
                               index=rd / "entries-index.json", run_library_audit=run_library_audit)
    if controls:
        root = cstar_layout(t).root
        if (root / "plan.json").exists():
            for rec in lib.entries.values():
                rec.controls_root = str(root)
    return lib


def inputs(t: Target = DEFAULT) -> dict:
    return {"cstar_json_sha256": _sha256(cstar_file(t)),
            "library_catalogue_sha256": _sha256(LIBRARY_RESULTS / "catalogue.json"),
            "cstar_record_py_sha256_lf": _source_sha256(Path(__file__))}


def write(workers: int = 4, budget: float = 14400., verbose: bool = True, t: Target = DEFAULT) -> dict:
    """Make the record at the target's matched point and write its record folder (results/cstar-record/ for C*)."""
    c = record_compactness(t)
    result = build(cstar_layout(t), c, record_dir(t), workers, budget, verbose, command(t))
    lib = load_record(run_library_audit=True, controls=False, t=t)
    rec = lib.entries[result["entry_id"]]
    doc = {"version": "cstar-record/1", "compactness": c, "inputs": inputs(t), **result,
           "stage3_adapter": {"loaded": True, "usable_for_claims": bool(rec.usable_for_claims),
                              "library_audit_run": True},
           "deviations_from_the_library_pipeline": DEVIATIONS}
    if t != DEFAULT:
        doc["target"] = {"entry": t.entry, "matched_point": t.name, "cstar_json": cstar_file(t).name}
    _write_json(build_file(t), doc)
    return doc


# ------------------------------------------------------------------------------- validation: GS 0.47 rebuild

def b1_layout(lay: Layout) -> Layout:
    """The fresh run of block B1, which is also the mirror check's library root."""
    return Layout(lay.work / "library-check", lay.block)


def _array_sums(path) -> dict:
    """The SHA-256 the library stores with every array of an archive (TD records and adapter archives alike)."""
    import h5py
    out = {}
    with h5py.File(path, "r") as f:
        f.visititems(lambda name, obj: out.__setitem__(name, obj.attrs["sha256"])
                     if isinstance(obj, h5py.Dataset) and "sha256" in obj.attrs else None)
    return out


def run_b1(lay: Layout, workers: int, budget: float) -> dict:
    """Block B1's jobs that stage 3 uses (signatures/runs/E0-B1/labels.txt: 44 of the plan's 53; the BS background
    and table jobs, the QH independent-gate jobs and the runtime replay are not among them), run afresh by the
    library's budgeted, resumable runner on stage 3's plan (the library's B1 plan).  Each fresh archive's arrays are
    compared with the same archive of stage 3's root by their stored SHA-256."""
    from eco_library import offfiducial as off
    lm = b1_layout(lay)
    lm.root.mkdir(parents=True, exist_ok=True)
    if not (lm.root / "plan.json").exists():
        shutil.copyfile(B1_RERUN / "plan.json", writable(lm.root / "plan.json"))
    plan = _read(lm.root / "plan.json")
    labels = (B1_RERUN / "labels.txt").read_text(encoding="utf8").split()
    left = lambda: [j for j in labels if not off.output_path(lm.root, plan["jobs"][j]).exists()]
    if left():
        off.main(["run", "--output", str(lm.root), "--only", *labels, "--workers", str(workers),
                  "--budget", str(budget)])
        if left():
            raise RuntimeError(f"B1 jobs still outstanding: {left()}; run the same command again")
    rows = {}
    for j in labels:
        rel = off.output_path(Path("."), plan["jobs"][j])
        mine, stage3 = _array_sums(lm.root / rel), _array_sums(B1_RERUN / rel)
        rows[j] = {"arrays": len(mine), "identical": bool(mine) and mine == stage3}
    return {"jobs": len(labels), "jobs_in_plan": len(plan["jobs"]), "plan_sha256": off.plan_sha256(plan),
            "arrays_compared": sum(r["arrays"] for r in rows.values()),
            "jobs_with_every_array_identical_to_stage3": sum(r["identical"] for r in rows.values()),
            "jobs_differing": sorted(j for j, r in rows.items() if not r["identical"])}


def _copy_b1_gs(lay: Layout) -> None:
    """The fresh B1 run's plan (stage 3's, the library's) and its 11 GS archives."""
    from eco_library import offfiducial as off
    src = b1_layout(lay).root
    plan = _read(src / "plan.json")
    lay.root.mkdir(parents=True, exist_ok=True)
    if not (lay.root / "plan.json").exists():
        shutil.copyfile(src / "plan.json", writable(lay.root / "plan.json"))
    for label in GS_JOBS:
        rel = off.output_path(Path("."), plan["jobs"][label])
        target = writable(lay.root / rel)
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src / rel, target)


def mirror_check(lay: Layout, out_dir) -> dict:
    """The library's own catalogue_base.assemble and catalogue.assemble_pair, run unchanged on every archive of the
    fresh B1 run (run_b1: 44 of the plan's 53) with this build's transfer, modes, reflection and study files.  Only
    the block table is narrowed to B1 and assemble_pair is given the GS entry of that assembly.  The GS entry must
    equal the driver's, in the 1.0 base and in 1.1, number for number (the driver assembles from the 11 GS archives
    alone)."""
    from eco_library import catalogue as c, catalogue_base as cb, offfiducial as off, pipeline
    lm = b1_layout(lay)
    for src_dir, dst_dir in ((lay.physics, lm.physics), (lay.reflection, lm.reflection), (lay.summaries, lm.summaries)):
        dst_dir.mkdir(parents=True, exist_ok=True)
        for src in sorted(src_dir.iterdir()):
            if src.is_file() and src.name != lay.summary_file.name:
                shutil.copyfile(src, writable(dst_dir / src.name))
    if not lm.summary_file.exists():
        latest = lambda d: sorted((lm.root / d).glob("*.json"))[-1]
        if not (lm.root / "reports").exists():
            off.main(["report", "--output", str(lm.root)])      # exit 1: 9 jobs have no archive
        if not (lm.root / "manifests").exists():
            off.main(["verify", "--output", str(lm.root)])
        block_summary(lm.root, latest("reports"), latest("manifests"), lm.summary_file)
    with mock.patch.dict(cb.BLOCK_ROOTS, {lm.block: lm.root_name}, clear=True), \
            mock.patch.dict(cb.BLOCK_SUMMARIES, {lm.block: lm.summary_file.name}, clear=True):
        base_lib = cb.assemble(lm.lib, lm.summaries)
        gs = dict(base_lib, entries=[e for e in base_lib["entries"] if e["model"] == MODEL])
        with mock.patch.object(cb, "assemble", lambda library, results: copy.deepcopy(gs)):
            _, cat_lib = c.assemble_pair(lm.lib, lm.summaries)
    mine_base = _read(lay.summaries / c.BASE_FILE)
    mine_11 = _read(Path(out_dir) / c.FILE)
    rows = {}
    for name, mine, lib in (("base 1.0 entry", mine_base["entries"][0], gs["entries"][0]),
                            ("catalogue 1.1 entry", mine_11["entries"][0], cat_lib["entries"][0]),
                            ("catalogue 1.1 top level, blocks and supersedes excepted",
                             {k: v for k, v in mine_11.items() if k not in ("entries", "blocks", "supersedes")},
                             {k: v for k, v in cat_lib.items() if k not in ("entries", "blocks", "supersedes")})):
        diffs = []
        pipeline._compare(mine, lib, name, diffs, 0.0)
        rows[name] = {"identical": json.dumps(mine, sort_keys=True) == json.dumps(lib, sort_keys=True),
                      "differences": diffs}
    return {"rule": "identical JSON (every number bit for bit), no exclusion",
            "library_run": "eco_library.catalogue_base.assemble and catalogue.assemble_pair, unchanged",
            "archives": len(list((lm.root / "records").glob("*.h5"))), "jobs_in_plan": len(_read(lm.root / "plan.json")["jobs"]),
            "entries_assembled_by_the_library": [e["entry_id"] for e in base_lib["entries"]],
            "compared": rows, "state": "PASS" if all(r["identical"] for r in rows.values()) else "FAIL"}


# Differences from the published entry that a re-run on other archives or another runtime may show, by class.  The
# library's archives are not in Git, so the plan is re-run here.  The published entry was made on Linux (python 3.10)
# up to the wormhole throat correction of 2026-12-18 and on Windows (python 3.11) since, like the re-run.  Strings,
# states, keys and list lengths are compared exactly; a number may differ only in a field computed from the archives
# or by fresh numerics, never in a copied one.
_NUM = r"-?(?:\d+\.?\d*(?:e[-+]?\d+)?|inf|nan)"
REPRODUCTION_CLASSES = (
    ("ARCHIVE_CHECKSUM", "TD archive bytes: the re-run here is not bit-identical (its arrays are compared below)",
     r"^header/levels/records\[\d+\]/psi_sha256: '[0-9a-f]{64}' != '[0-9a-f]{64}'$"),
    ("PRODUCER", "the machine and interpreter that produced the archives",
     r"^header/producer_provenance/(platform|python): '.*' != '.*'$"),
    ("ROUNDOFF_NUMERICS", "fresh numerics whose values sit at the roundoff level or are spreads of method "
                          "variants: root-finder variation, reflection variant differences and group-delay "
                          "uncertainty, the fresh BH monitor run against the archive (a 1e-9 discrepancy) and the "
                          "frequency-domain variant spread",
     r"^(entry|header|studies)/(modes/rows\[0\]/(sigma_num|analysis_mode_arguments/sigma_num|library_row/sigma_num|"
     r"library_row/variation\[\d+\]/residual)|reflection/arrays/R_\w+/(max_sigma_tau_over_scale|"
     r"variant_max_abs_difference/\w+)|reflectivity/arrays/R_\w+/variant_max_abs_difference/\w+|"
     r".*/(bh_monitor_discrepancy_relative|fd_variant_spread_relative)): " + _NUM + " != " + _NUM + "$"),
    ("FROM_ARCHIVES", "computed from the TD archives (norms, refinement differences, budgets, the FD-TD "
                      "difference, their ratios and observed orders); the archives differ at the roundoff level, "
                      "amplified where a quantity is a difference of nearly equal waveforms",
     r"^(entry|header|studies)/.*(refinement|observable_resolution|library_window_entries|independent_method|"
     r"transfer/gate|gate_review|transfer_review).*: " + _NUM + " != " + _NUM + "$"),
    ("ROUNDOFF_ARRAYS", "the same, as arrays: group delay and its uncertainty",
     r"^arrays/reflectivity/R_\w+/(sigma_tau|tau): max difference " + _NUM + " at scale " + _NUM + "$"),
    ("DELAY_STATE_OUTSIDE_PACKET_BAND", "group-delay states that flip where sigma_tau meets its limit; allowed only "
                                        "outside the packet band, where the library makes no group-delay claim "
                                        "(checked on the arrays: see delay_states)",
     r"^(entry/reflection/arrays|header/reflectivity/arrays|arrays/reflectivity)/R_\w+/(tau_states/\w+: \d+ != \d+|"
     r"unresolved_omega: lengths \d+ and \d+|tau_state_code: max difference " + _NUM + " at scale " + _NUM + ")$"),
)


def classify(diff: str) -> str:
    """The class of a difference from the published entry (REPRODUCTION_CLASSES), or "UNEXPECTED"."""
    for name, _, pattern in REPRODUCTION_CLASSES:
        if re.match(pattern, diff):
            return name
    return "UNEXPECTED"


def _relative(diff: str) -> Optional[float]:
    m = re.match(r"^.*: (" + _NUM + ") != (" + _NUM + ")$", diff)
    if m:
        a, b = float(m.group(1)), float(m.group(2))
        return abs(a - b) / max(abs(a), abs(b)) if max(abs(a), abs(b)) > 0 else 0.0
    m = re.match(r"^.*: max difference (" + _NUM + ") at scale (" + _NUM + ")$", diff)
    if m:
        return float(m.group(1)) / float(m.group(2)) if float(m.group(2)) > 0 else None
    return None


def delay_states(mine_export, frozen_export) -> dict:
    """Where the rebuilt and published group-delay states differ: every such frequency must lie outside the
    library's packet band, and the packet-band counts and the claimability must be equal."""
    from eco_library import interface_export as ie, reflection as rf
    h1, a1 = ie.read_export(mine_export)
    h2, a2 = ie.read_export(frozen_export)
    omega = np.asarray(a2["reflectivity"]["omega"])
    band = (omega >= rf.PACKET_BAND[0]) & (omega <= rf.PACKET_BAND[1])
    out, ok = {}, True
    for key in ("R_interface", "R_barrier"):
        r1, r2 = a1["reflectivity"][key], a2["reflectivity"][key]
        c1, c2 = np.asarray(r1["tau_state_code"]), np.asarray(r2["tau_state_code"])
        flipped = np.nonzero(c1 != c2)[0]
        m1, m2 = h1["reflectivity"]["arrays"][key], h2["reflectivity"]["arrays"][key]
        rows = []
        for i in flipped:
            lim = lambda r: rf.GD_REL * max(abs(float(np.asarray(r["tau"])[i])), rf.GD_FLOOR_M)
            rows.append({"omega": float(omega[i]), "in_packet_band": bool(band[i]),
                         "codes_rebuilt_published": [int(c1[i]), int(c2[i])],
                         "sigma_tau_over_limit_rebuilt": float(np.asarray(r1["sigma_tau"])[i]) / lim(r1),
                         "sigma_tau_over_limit_published": float(np.asarray(r2["sigma_tau"])[i]) / lim(r2)})
        same_band = m1["tau_states_packet_band"] == m2["tau_states_packet_band"]
        same_claim = m1["group_delay_claimable"] == m2["group_delay_claimable"]
        ok = ok and same_band and same_claim and not any(r["in_packet_band"] for r in rows)
        out[key] = {"flipped": rows, "packet_band_counts_equal": same_band, "claimability_equal": same_claim}
    return {"packet_band": list(rf.PACKET_BAND), "arrays": out, "state": "PASS" if ok else "FAIL"}


def rebuild(workers: int = 4, verbose: bool = True, budget: float = 36000.) -> dict:
    """Run block B1's jobs afresh (run_b1) and the record's steps on its GS archives, and compare with the frozen
    GS 0.47 entry by the library's comparison rule (pipeline._compare and _compare_arrays, relative tolerance
    pipeline.RTOL)."""
    from eco_library import interface_export as ie, pipeline
    lay = rebuild_layout()
    if verbose:
        print("== block B1's 44 jobs, run afresh", flush=True)
    b1 = run_b1(lay, workers, budget)
    _copy_b1_gs(lay)
    out_dir = lay.lib / "record"
    result = build(lay, 0.47, out_dir, workers, verbose=verbose)
    if result["entry_id"] != REBUILT_ENTRY:
        raise RuntimeError(f"rebuilt {result['entry_id']}, expected {REBUILT_ENTRY}")
    mine = _read(out_dir / "catalogue.json")["entries"][0]
    frozen = next(e for e in _read(LIBRARY_RESULTS / "catalogue.json")["entries"] if e["entry_id"] == REBUILT_ENTRY)
    diffs = []
    pipeline._compare(mine, frozen, "entry", diffs, pipeline.RTOL)
    h1, a1 = ie.read_export(out_dir / "entries" / f"{REBUILT_ENTRY}.h5")
    h2, a2 = ie.read_export(LIBRARY_RESULTS / "entries" / f"{REBUILT_ENTRY}.h5")
    pipeline._compare(h1, h2, "header", diffs, pipeline.RTOL)
    pipeline._compare_arrays(a1, a2, "arrays", diffs, pipeline.RTOL)
    published = {"transfer_review": _read(LIBRARY_RESULTS / "checks" / "transfer-gate-review.json")["points"][REBUILT_ENTRY],
                 "record_length": next(r for r in _read(LIBRARY_RESULTS / "checks" / "record-length-requirements.json")
                                       ["rows"] if r["model"] == MODEL and r["params"] == {"compactness": 0.47})}
    pipeline._compare(result["studies"], published, "studies", diffs, pipeline.RTOL)
    rows = [{"difference": d, "class": classify(d), "relative": _relative(d)} for d in diffs]
    unexpected = [r for r in rows if r["class"] == "UNEXPECTED"]
    by_class = {}
    for name, why, _ in REPRODUCTION_CLASSES:
        sel = [r for r in rows if r["class"] == name]
        rel = [r["relative"] for r in sel if r["relative"] is not None]
        by_class[name] = {"why": why, "count": len(sel), "max_relative": max(rel) if rel else None}
    td = {}                                  # the export's time-domain records: the archives' own difference
    pairs = [(f"common/{k}", a1["common"][k], a2["common"][k]) for k in ("eco", "bh")] + \
            [(f"native/{k}/psi", a1["native"][k]["psi"], a2["native"][k]["psi"]) for k in sorted(a2["native"])]
    for name, x, y in pairs:
        x, y = np.asarray(x), np.asarray(y)
        td[name] = float(np.max(np.abs(x - y)) / np.max(np.abs(y))) if x.shape == y.shape else None
    delays = delay_states(out_dir / "entries" / f"{REBUILT_ENTRY}.h5",
                          LIBRARY_RESULTS / "entries" / f"{REBUILT_ENTRY}.h5")
    if verbose:
        print("== mirror check: the library's own assembly on the fresh B1 run", flush=True)
    mirror = mirror_check(lay, out_dir)
    reproduction_ok = not unexpected and delays["state"] == "PASS"
    doc = {"version": "cstar-record-rebuild/3", "entry_id": REBUILT_ENTRY,
           "source": "block B1's 44 jobs that stage 3 re-ran (signatures/runs/E0-B1/labels.txt), run afresh here on "
                     "its plan (plan sha256 %s, the library's B1 plan); the 11 GS archives copied"
                     % result["plan_sha256"],
           "b1_run": b1,
           "state": "PASS" if mirror["state"] == "PASS" and reproduction_ok else "FAIL",
           "mirror": mirror,
           "reproduction": {
               "question": "does the record's chain of library steps, run here on the fresh B1 archives, "
                           "reproduce the published entry?",
               "rule": "eco_library.pipeline compare (every number and array within %g relative; provenance keys "
                       "%s excluded); every difference beyond it must fall in a class of REPRODUCTION_CLASSES: "
                       "strings, states, keys and list lengths may not differ, and a number only in a field "
                       "computed from the archives or by fresh numerics" % (pipeline.RTOL,
                                                                          ", ".join(sorted(pipeline.PROVENANCE_KEYS))),
               "compared": ["the catalogue 1.1 entry", "the export header and every array",
                            "the transfer-gate review row and the record-length row (results/checks)"],
               "state": "PASS" if reproduction_ok else "FAIL",
               "td_records_max_relative_difference": td,
               "classes": by_class, "delay_states": delays, "unexpected": unexpected, "differences": rows},
           "build": {k: result[k] for k in ("state", "transfer", "modes", "reflection", "export_audit", "status_audit")},
           "inputs": {**inputs(), "b1_rerun_plan_sha256": _sha256(B1_RERUN / "plan.json")}}
    _write_json(REBUILD_FILE, doc)
    return doc
