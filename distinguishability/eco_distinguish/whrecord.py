"""The library's E0 record of a WH point at a new throat, and the validation of its chain (RESULTS.md section 14, "The
dominant pole between the sampled throats"; the rule is in dominance.py, which reads these records).

Records.  At each throat (throats(): GRID_K, the parity grid's index k, with r0/M as results/parity.json writes it)
the record is made with the library's own code as the C* records are for GS (cstar_record): block DOM<k> is block
B1's point set with WH at r0 (eco_library.offfiducial.ensure_plan); its 12 WH and BH jobs (three levels of each and
their three controls) run with the library's runner; the library's block report and verification and the block
summary (cstar_record.block_summary); the transfer validation of the WH point (the record stops unless it is
VALIDATED_AGAINST_TD, as the library's pipeline does); its poles by the library's own call,
modes.wh_modes(target=r0), continued from the frozen seeds at the fiducial 2.0005; the base catalogue entry
(base_catalogue: the loop body of catalogue_base.assemble for one point, its WH branch included); the reflection
coefficients and the two per-entry studies (cstar_record.reflection_step, and study_inputs with the model set to WH:
the library's study code is the same for GS and WH); catalogue.assemble_pair's per-entry fields (catalogue_11: the
library's loop body for one GS or WH entry); and the export (cstar_record.export_step).  Stage 3's signature of the
record (analyse_entry, unchanged but for a bound on its root checks, see "Amendment"; with the record's control runs)
is stored beside it.

Validation, before any new throat is run.  The same chain is run on block B1's own WH and BH archives, copied from
signatures/runs/E0-B1 (the library's B1 run), whose checksums must equal that run's manifest and the published entry's
records; it gives WH 2.0005.  (a) Mirror: the library's catalogue_base.assemble and catalogue.assemble_pair, run
unchanged on all 44 archives of that run (cstar_record.mirror_check with the model set to WH), must give the same WH
entry, JSON for JSON.  (b) Reproduction: the entry, its export (header and every array) and its two study rows must
reproduce the published wh-r0_over_M-2.0005-E0 under the library's comparison rule (pipeline._compare, RTOL), every
difference beyond it in a class of REPRODUCTION_CLASSES (cstar_record's, the class of the GS entry's one mode row
widened to every row), with the group-delay states as cstar_record.delay_states requires.  (c) Stage 3: the signature
of the reproduced entry must give the stored stage-3 record's stable components in the same order: the same count,
BH-likeness, matched mode and its state, root-check state and cavity-pole state, with omega and the starting amplitude
within STAGE3_TOL relative.  If any part fails, no new throat is run.

Change, made before any record at a new throat.  The first validation, on 2026-12-19, assembled the 1.1 entry with
cstar_record.catalogue_11 and the model set to WH.  It failed the mirror and the reproduction on two fields of the
entry's identity, and only there: entry_identity_payload/definition_version, 'eco-model-definitions/1' against the
library's '/2', and the hash of that payload, in the entry and in the export header (five differences); every number
and array, the base entry and the 1.1 top level were identical, and the stage-3 comparison passed.  cstar_record's copy
was made for GS before the throat correction of 2026-12-18 and writes catalogue.DEFINITION_VERSION; the library writes
catalogue.definition_version(model), which that correction set to 2 for WH alone (GS keeps 1, so the GS records are
unaffected).  The 1.1 entry is now assembled by catalogue_11 below, and the validation was run again from a fresh copy
of the archives; the first run's output was set aside.

Amendment, made on 2026-12-19 after the records at the six other throats had been made and read.  At r0/M =
2.001990535853 (k = 16) stage 3's analysis had not finished after 37 minutes, where the other six took 67-140 s, and
it was stopped.  A copy that logged the evaluations of the pole condition showed why.  The root check
(rootcheck.check_component) seeds the library's solver (modes.solve) at an unlisted component in each WH parity;
seeded at the component at M omega = 0.678 - 0.187i, the odd-parity search moved away from it, to |M omega| = 8500
after 41 evaluations, which grew slower as it went (42 s at 8500).  The solver accepts a root only inside its search
region (modes.REGION: 0.05 <= Re M omega <= 1, -0.6 <= Im M omega < 0), so such a search can count only if it comes
back.  Neither stage 3 nor the library is changed: signature() runs stage 3's analysis with every root check bounded
(bounded_root_check).  A search that evaluates the WH pole condition at |M omega| > ROOT_SEARCH_BOUND = 10, more than
eight times the region's farthest point, is stopped, and the component's root check is recorded as SEARCH_STOPPED,
with the parity, the point reached and the number of evaluations.  This state decides nothing: stage 3 gives a
root-check state it does not decide an undecided cavity pole (signatures._cavity_pole: None), and dominance.py names
no such component.  The bound can only withhold a name, never give or change one, and where no search reaches it the
analysis is stage 3's, unchanged.  The validation and the seven records were then made again with it, from the
time-domain archives of the first run (the amendment does not touch them); the first run's other outputs were set
aside.

Writes: the raw runs under distinguishability/runs/dominance/ (not tracked); per throat the one-entry library
results/dominance/wh<r0>/ (catalogue.json, entries-index.json, entries/<entry>.h5, signature.json, build.json); and
results/dominance/validation-wh2.0005.json.  It never writes under response-library/, signatures/, signature-atlas/
or baseline/.
"""
from __future__ import annotations

import copy
import json
import math
import re
import shutil
from pathlib import Path
from unittest import mock

import numpy as np

from . import cstar_record as cr

MODEL = "WH"
JOBS = ("WH_coarse", "WH_medium", "WH_fine", "WH_RIGHT_DOMAIN", "WH_LEFT_DOMAIN", "WH_HALF_TIMESTEP",
        "BH_coarse", "BH_medium", "BH_fine", "BH_RIGHT_DOMAIN", "BH_LEFT_DOMAIN", "BH_HALF_TIMESTEP")
GRID_K = (13, 16, 18, 22, 24, 25, 28)                # x = r0/M - 2 = 5e-5 * 10^(k/10), as the parity grid
VALIDATION_ENTRY = "wh-r0_over_M-2.0005-E0"
VALIDATION_R0 = 2.0005
STAGE3_TOL = 1e-9
ROOT_SEARCH_BOUND = 10.0                             # |M omega| past which a root-check search is stopped (Amendment)
SEARCH_STOPPED = "SEARCH_STOPPED"
STAGE3_ANALYSIS = ("eco_signatures.signatures.analyse_entry, unchanged, with every root check bounded at |M omega| = "
                   f"{ROOT_SEARCH_BOUND:g} (whrecord.bounded_root_check; Amendment)")
RECORDS = cr.STAGE_DIR / "results" / "dominance"
VALIDATION_FILE = RECORDS / "validation-wh2.0005.json"
RUNS = cr.RUNS_DIR / "dominance"
SIGNATURES_JSON = cr.REPO / "signatures" / "results" / "signatures.json"
COMMAND = "python -m eco_distinguish dominance"
_ROW0 = r"modes/rows\[0\]/"
REPRODUCTION_CLASSES = tuple((n, why, p.replace(_ROW0, r"modes/rows\[\d+\]/")) for n, why, p in cr.REPRODUCTION_CLASSES)
DEVIATIONS = [
    "plan: eco_library.offfiducial.ensure_plan with an undeclared block name DOM<k> (the command line accepts only "
    "B1-B3); block B1's points with WH replaced",
    "jobs: only the 12 WH and BH jobs run (offfiducial run --only); the plan's GS, BS and QH points are block B1's, "
    "are not run and get no entry",
    "verification: offfiducial verify fails the jobs that have no archive; the 12 archives must read back VERIFIED "
    "with every check passed",
    "block summary: cstar_record.block_summary (scripts/summarize_offfiducial_run.py with the sequences that were not "
    "run left out)",
    "assembly: the library's per-entry assembly repeated for one block and the WH point (base_catalogue, the loop body "
    "of catalogue_base.assemble; catalogue_11, the loop body of catalogue.assemble_pair for a GS or WH entry); "
    "sequences that were not run are left out of adaptive_refinement_triggered",
    "studies: the transfer-gate review and the record-length rows computed with the library's study code "
    "(cstar_record.study_inputs with the model set to WH); the other study inputs copied from "
    "response-library/results/checks",
    "export: interface_export.export_entry with the block added to catalogue_base.BLOCK_ROOTS in memory "
    "(cstar_record.export_step)",
]


# ------------------------------------------------------------------------------------------------ throats and paths
def throats() -> list:
    """[(k, r0/M)] of the seven throats, r0/M as results/parity.json writes it (parity.grid, parity.r0_of)."""
    from . import parity
    xs = set(parity.grid())
    out = []
    for k in GRID_K:
        x = float(f"{parity.GRID_START * 10 ** (k / parity.GRID_PER_DECADE):.10g}")
        if x not in xs:
            raise RuntimeError(f"k = {k} is not a point of the parity grid")
        out.append((k, parity.r0_of(x)))
    return out


def block(k: int) -> str:
    return f"DOM{k}"


def layout(k: int) -> cr.Layout:
    return cr.Layout(RUNS / block(k), block(k))


def record_dir(r0: float) -> Path:
    return RECORDS / f"wh{r0:.6g}"


def validation_layout() -> cr.Layout:
    """Block B1's plan with its 12 WH and BH archives; cstar_record.b1_layout of it holds all 44 for the mirror."""
    return cr.Layout(RUNS / "validation-B1", "B1")


def block_points(r0: float) -> dict:
    """Block B1's points with WH replaced."""
    from eco_library import catalogue_base as cb
    points = {m: dict(v) for m, v in cb.BLOCKS["B1"].items()}
    points[MODEL] = {"r0_over_M": float(r0)}
    return points


def inputs() -> dict:
    """What a record depends on besides the library's frozen code (which the export identifies)."""
    return {"whrecord_py_sha256_lf": cr._source_sha256(Path(__file__)),
            "cstar_record_py_sha256_lf": cr._source_sha256(Path(cr.__file__)),
            "library_catalogue_sha256": cr._sha256(cr.LIBRARY_RESULTS / "catalogue.json"),
            "b1_rerun_plan_sha256": cr._sha256(cr.B1_RERUN / "plan.json")}


def validation_inputs() -> dict:
    return {**inputs(), "signatures_json_sha256": cr._sha256(SIGNATURES_JSON)}


# ------------------------------------------------------------------------------------------------ the record chain
def run_jobs(lay: cr.Layout, workers: int, budget: float) -> int:
    from eco_library import offfiducial as off
    return off.main(["run", "--output", str(lay.root), "--only", *JOBS, "--workers", str(workers),
                     "--budget", str(budget)])


def outstanding(lay: cr.Layout, plan: dict) -> list:
    from eco_library import offfiducial as off
    return [j for j in JOBS if not off.output_path(lay.root, plan["jobs"][j]).exists()]


def report_and_summary(lay: cr.Layout, plan: dict) -> dict:
    """The library's block report and verification manifest (once per root), and the block summary."""
    from eco_library import offfiducial as off
    extra = [j for j in plan["jobs"] if j not in JOBS and off.output_path(lay.root, plan["jobs"][j]).exists()]
    if extra:
        raise RuntimeError(f"archives of jobs outside the WH and BH set: {extra}")
    if not lay.summary_file.exists():
        latest = lambda d: sorted((lay.root / d).glob("*.json"))[-1]
        if not (lay.root / "reports").exists():
            off.main(["report", "--output", str(lay.root)])     # exit 1: the other points' jobs have no archive
        if not (lay.root / "manifests").exists():
            off.main(["verify", "--output", str(lay.root)])     # exit 1, for the same reason
        cr.block_summary(lay.root, latest("reports"), latest("manifests"), lay.summary_file)
    summary = cr._read(lay.summary_file)
    manifest = cr._read(lay.root / summary["manifest_file"])
    readback = {j: manifest["readback"][j] for j in JOBS}
    bad = {j: r for j, r in readback.items()
           if r["archive_state"] != "VERIFIED" or r.get("record_check_state") != "PASSED"}
    if bad:
        raise RuntimeError(f"archives that do not read back cleanly: {bad}")
    return {"readback": {j: r["archive_state"] + "/" + r["record_check_state"] for j, r in readback.items()},
            "point": summary["points"][MODEL]}


def transfer_step(lay: cr.Layout) -> dict:
    """The library's FD transfer validation of the WH point (as pipeline.transfer_point, which stops the block unless
    it is VALIDATED_AGAINST_TD)."""
    from eco_library import transfer
    lay.physics.mkdir(parents=True, exist_ok=True)
    for h5 in lay.physics.glob("transfer-*.h5"):
        if not h5.with_suffix(".json").exists():
            cr.writable(h5).unlink()                    # interrupted while writing
    done = [cr._read(p) for p in lay.physics.glob("transfer-*.json")]
    found = [d for d in done if d["root_name"] == lay.root.name and d["model"] == MODEL]
    summary = found[0] if found else transfer.validate(lay.root, MODEL, lay.physics)
    if summary["state"] != "VALIDATED_AGAINST_TD":
        raise RuntimeError(f"WH transfer state {summary['state']}")
    return {"state": summary["state"], "gate": {w: g["state"] for w, g in summary["gate"].items()}}


def modes_step(lay: cr.Layout, r0: float) -> dict:
    """The WH poles at r0 by modes.compute_point's own call, wh_modes(target), continued from the frozen seeds at the
    fiducial; written in compute_point's format without its wall time, so that a rebuild writes the same bytes."""
    from eco_library import modes
    path = lay.physics / f"wh-{float(r0)!r}.json"
    if not path.exists():
        rows = modes.wh_modes(target=float(r0))
        end = math.log(float(r0) - 2.0)
        for row in rows:
            last = row["continuation"][-1]["parameter"]
            if last != end or not row.get("continuation_accepted"):
                raise RuntimeError(f"{row['branch_id']}: continuation ends at {last} (accepted "
                                   f"{row.get('continuation_accepted')}), not at ln(r0/M - 2) = {end}")
        lay.physics.mkdir(parents=True, exist_ok=True)
        cr._write_json(path, {"version": "modes/0.1", "model": MODEL, "value": float(r0), "region": modes.REGION,
                              "tolerance": modes.TOLERANCE, "modes": rows})
    data = cr._read(path)
    return {"file": path.name, "rows": [{"branch_id": r["branch_id"], "omega": r["omega"], "evidence": r["evidence"],
                                         "sigma_num": r["sigma_num"],
                                         "path": [c["parameter"] for c in r["continuation"]]} for r in data["modes"]]}


def base_catalogue(lay: cr.Layout, model: str = MODEL) -> dict:
    """catalogue_base.assemble for one block and one point: the library's loop body, unchanged except that sequences
    without refinement data (jobs not run) are left out of adaptive_refinement_triggered."""
    from eco_library import offfiducial as off
    from eco_library.catalogue_base import (ACCEPTANCE_WINDOWS, CATALOGUE_VERSION, DOMAINS, RESOLUTION_FRACTION,
                                            ROBUSTNESS_SUMMARY, _mode_rows, _physics_index, bh_reference,
                                            observable_resolution)
    library, results = lay.lib, lay.summaries
    transfers, modes = _physics_index(library)
    robustness = cr._read(results / ROBUSTNESS_SUMMARY)
    entries, blocks = [], {}
    blk, root_name = lay.block, lay.root_name
    root = library / root_name
    plan = cr._read(root / "plan.json")
    summary = cr._read(lay.summary_file)
    integrity = off.integrity_check(root, summary["archive_sha256"])
    report = off.make_report(plan, root, None, [], mode="historical")
    triggered = {n: [w for w in ACCEPTANCE_WINDOWS if s["refinement"][w]["state"] in
                     ("ORDER_NOT_CONFIRMED", "AGREEMENT_AT_FLOOR")]
                 for n, s in report["sequences"].items() if n not in ("BS_PROFILE", "QH_PDE") and "refinement" in s}
    blocks[blk] = {"root": root_name, "plan_sha256": off.plan_sha256(plan), "plan_version": plan["plan_version"],
                   "integrity": {k: integrity[k] for k in ("state", "checked", "matched", "mismatched", "missing")},
                   "unavailable": report["unavailable"],
                   "adaptive_refinement_triggered": {n: w for n, w in triggered.items() if w},
                   "producer_provenance": [{k: p["provenance"].get(k) for k in (
                       "git_commit", "git_dirty", "python", "numpy", "scipy", "h5py", "platform")}
                       for p in report["producer_provenance"].values()],
                   "runtime_regression": report["runtime_regression"].get("state")}
    point = plan["points"][model]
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
        "block": blk, "experiment": plan["experiment"], "experiment_fingerprint": plan["experiment_fingerprint"],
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
        "transfer_status": ("NOT_APPLICABLE: no sharp interface" if model == "BS" else
                            "QH transfer is the production adapter's own (K, planes in the QH archives)"
                            if model == "QH" else None),
        "modes": None if mode_entry is None else {"file": mode_entry["file"], "sha256": mode_entry["sha256"],
                                                  "rows": _mode_rows(mode_entry)},
        "modes_status": "PRESCRIPTION_DEPENDENT_NOT_COMPUTED" if model == "QH" else None,
        "robustness": (robustness["experiment_dependence"] and
                       {x: {obs: {w: v["state"] for w, v in ws.items()}
                            for obs, ws in b["points"][model].items()} if isinstance(b["points"][model], dict)
                        and "state" not in b["points"][model] else b["points"][model]
                        for x, b in robustness["experiment_dependence"].items()}) if blk == "B0" else
                      "E0 only: source-width and observer dependence measured for block B0 points",
        "record_length_M": float(plan["common_experiment"]["t_end"]),
        "not_covered": (["decay beyond the record end (slowest mode decay time exceeds the record)"]
                        if model == "WH" else ["echoes after the record end"] if model == "QH" else []),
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


def catalogue_11(lay: cr.Layout, base: dict) -> dict:
    """catalogue.assemble_pair for this one-entry catalogue: the library's loop body for a GS or WH entry and its
    top-level fields, unchanged (cstar_record.catalogue_11 with the library's catalogue.definition_version(model) in
    the entry identity, which the throat correction made model-dependent)."""
    from eco_library import catalogue as c, offfiducial as off
    from eco_library.interface_export import library_point_id
    library, results = lay.lib, lay.summaries
    out = copy.deepcopy(base)
    inputs = {k: cr._read(results / v) for k, v in c.INPUTS.items()}
    input_sha = {v: c._sha_file(results / v) for v in c.INPUTS.values()}
    edge = {(p["params"] and next(iter(p["params"].items()))): name
            for name, p in inputs["edge_robustness"]["points"].items()}
    lengths = {(r["model"], c._canon(r["params"])): r for r in inputs["record_length"]["rows"]}
    plan = cr._read(library / lay.root_name / "plan.json")
    for entry in out["entries"]:
        model, block, params = entry["model"], entry["block"], entry["params"]
        if model not in ("GS", "WH") or block != lay.block:
            raise ValueError("this assembly covers the GS or WH entry of its own block only")
        root = library / lay.root_name
        point = plan["points"][model]
        metas = c._record_metas(root, plan, point["sequence"])
        identity = {"library_point_id": None, "model_definition": c.model_identity(model, metas),
                    "params_exact": c._exact(params), "experiment_fingerprint": entry["experiment_fingerprint"]}
        identity["library_point_id"] = library_point_id(model, params)
        core = {"model_id": identity["model_definition"]["model_id"], "definition_version": c.definition_version(model),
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
        agrees = all(entry["transfer"]["gate"][w]["state"] == "AGREES" for w in ("late", "full"))
        entry["independent_method"] = {
            "method": "frequency-domain transfer (seam scattering, damped Laplace inversion) versus direct TD",
            "state": "PASS" if agrees else "FAIL",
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
    out["counts"] = {s: sum(e["state"] == s for e in out["entries"])
                     for s in ("ACCEPTED_V1", "INCONCLUSIVE", "REJECTED")}
    return out


def build(lay: cr.Layout, out_dir: Path, workers: int, budget: float, regenerate: str, say=print) -> dict:
    """Every step of the WH record for one block root (its plan in place); resumable."""
    from eco_library import offfiducial as off
    plan = cr._read(lay.root / "plan.json")
    left = outstanding(lay, plan)
    if left:
        say(f"time-domain jobs ({len(left)} outstanding)")
        run_jobs(lay, workers, budget)
        if outstanding(lay, plan):
            raise RuntimeError(f"jobs still outstanding: {outstanding(lay, plan)}; run the same command again")
    say("block report, verification and summary")
    blk = report_and_summary(lay, plan)
    say("transfer validation")
    transfer = transfer_step(lay)
    say("modes")
    md = modes_step(lay, plan["points"][MODEL]["params"]["r0_over_M"])
    say("base catalogue")
    cr.copy_studies(lay)
    base = base_catalogue(lay)
    cr._write_json(lay.summaries / "base-catalogue.json", base)
    say("reflection coefficients")
    reflection = cr.reflection_step(lay, base)
    say("studies, catalogue and export")
    with mock.patch.object(cr, "MODEL", MODEL):
        studies = cr.study_inputs(lay, base)
    cat11 = catalogue_11(lay, base)
    export = cr.export_step(lay, cat11, out_dir, regenerate)
    entry = cat11["entries"][0]
    return {"entry_id": entry["entry_id"], "state": entry["state"], "reasons": entry["reasons"],
            "block": lay.block, "plan_sha256": off.plan_sha256(plan), "jobs_in_plan": len(plan["jobs"]),
            "jobs_run": list(JOBS), "block_report": blk, "transfer": transfer, "modes": md,
            "reflection": reflection, "studies": studies, **export}


def load_record(rec_dir: Path, root: Path, run_library_audit: bool = True, controls: bool = True):
    """The one-entry library through stage 3's adapter; with ``controls`` and the raw root present, the record's
    control waveforms come from that root (stage 3's ``controls_root`` hook)."""
    from eco_signatures import adapter
    lib = adapter.load_library(entries_dir=rec_dir / "entries", catalogue=rec_dir / "catalogue.json",
                               index=rec_dir / "entries-index.json", run_library_audit=run_library_audit)
    if controls and (Path(root) / "plan.json").exists():
        for rec in lib.entries.values():
            rec.controls_root = str(root)
    return lib


class _SearchStopped(Exception):
    """Raised from the pole condition when a root-check search passes ROOT_SEARCH_BOUND.  Not a ValueError, which
    modes.solve turns into a large residual and goes on."""

    def __init__(self, parity: str, w: complex, evaluations: int):
        super().__init__(f"{parity}-parity search at M omega = {w}")
        self.parity, self.w, self.evaluations = parity, w, evaluations


def bounded_root_check(original):
    """rootcheck.check_component with its searches bounded (Amendment): during the check every evaluation of the WH
    pole condition (modes.wh_residual, which the check's residuals call) is first tested against ROOT_SEARCH_BOUND;
    past it the check stops and returns SEARCH_STOPPED.  Otherwise it is the original check, unchanged."""
    from eco_library import modes

    def check(model, value, comp):
        if model != MODEL:
            return original(model, value, comp)
        real, count = modes.wh_residual, {}

        def pole_condition(w, r0, parity, *args, **kw):
            count[parity] = count.get(parity, 0) + 1
            if abs(complex(w)) > ROOT_SEARCH_BOUND:
                raise _SearchStopped(parity, complex(w), count[parity])
            return real(w, r0, parity, *args, **kw)
        try:
            with mock.patch.object(modes, "wh_residual", pole_condition):
                return original(model, value, comp)
        except _SearchStopped as stop:
            return {"component": comp["omega"], "state": SEARCH_STOPPED, "family": stop.parity,
                    "stopped_at": [stop.w.real, stop.w.imag], "residual_evaluations": stop.evaluations,
                    "bound_abs_M_omega": ROOT_SEARCH_BOUND,
                    "reason": f"the library's solver, seeded at the component in the {stop.parity} parity, evaluated "
                              f"the pole condition at |M omega| = {abs(stop.w):.4g} > {ROOT_SEARCH_BOUND:g}; the "
                              "search was stopped (whrecord.py, Amendment) and decides nothing"}
    return check


def signature(rec) -> dict:
    """Stage 3's signature record of an entry (analyse_entry, unchanged, with its root checks bounded: Amendment), as
    JSON."""
    from eco_signatures import rootcheck, signatures as s3
    with mock.patch.object(rootcheck, "check_component", bounded_root_check(rootcheck.check_component)):
        return json.loads(json.dumps(s3.analyse_entry(rec), default=s3._f))


def stopped_searches(sig) -> list:
    """Every root check in a signature that the bound stopped (Amendment), wherever it lies."""
    out = []

    def walk(x):
        if isinstance(x, dict):
            if x.get("state") == SEARCH_STOPPED and "stopped_at" in x:
                out.append({k: x[k] for k in ("component", "family", "stopped_at", "residual_evaluations")})
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)
    walk(sig)
    return out


def make_throat(k: int, workers: int = 2, budget: float = 14400., verbose: bool = True) -> dict:
    """The record at one throat, its stage-3 signature and its build file (results/dominance/wh<r0>/)."""
    r0 = dict(throats())[k]
    say = (lambda *a: print(f"[{block(k)}]", *a, flush=True)) if verbose else (lambda *a: None)
    lay, rd = layout(k), record_dir(r0)
    cr.make_plan(lay, block_points(r0))
    result = build(lay, rd, workers, budget, f"{COMMAND} (throat r0/M = {r0!r})", say)
    lib = load_record(rd, lay.root)
    rec = lib.entries[result["entry_id"]]
    say("stage-3 signature")
    sig = signature(rec)
    cr._write_json(rd / "signature.json", sig)
    doc = {"version": "dominance-record/1", "k": k, "r0_over_M": r0, "inputs": inputs(), **result,
           "stage3_adapter": {"loaded": True, "usable_for_claims": bool(rec.usable_for_claims),
                              "library_audit_run": True},
           "stage3_analysis": {"code": STAGE3_ANALYSIS, "root_search_bound_abs_M_omega": ROOT_SEARCH_BOUND,
                               "searches_stopped": stopped_searches(sig)},
           "signature_sha256": cr._sha256(rd / "signature.json"),
           "deviations_from_the_library_pipeline": DEVIATIONS}
    cr._write_json(rd / "build.json", doc)
    say(f"done: {result['entry_id']} {result['state']}")
    return doc


# ------------------------------------------------------------------------------------------------ validation
def _copy_b1(lay: cr.Layout, labels) -> None:
    """Block B1's plan and the archives of ``labels`` from stage 3's copy of the library's B1 run."""
    from eco_library import offfiducial as off
    src = cr.B1_RERUN
    lay.root.mkdir(parents=True, exist_ok=True)
    if not (lay.root / "plan.json").exists():
        shutil.copyfile(src / "plan.json", cr.writable(lay.root / "plan.json"))
    plan = cr._read(lay.root / "plan.json")
    for label in labels:
        rel = off.output_path(Path("."), plan["jobs"][label])
        target = cr.writable(lay.root / rel)
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src / rel, target)


def classify(diff: str) -> str:
    """The class of a difference from the published entry (REPRODUCTION_CLASSES), or "UNEXPECTED"."""
    for name, _, pattern in REPRODUCTION_CLASSES:
        if re.match(pattern, diff):
            return name
    return "UNEXPECTED"


def reproduction(out_dir: Path, studies: dict) -> dict:
    """The rebuilt WH 2.0005 entry, its export and its study rows against the published ones (cstar_record.rebuild's
    comparison, for the WH entry)."""
    from eco_library import interface_export as ie, pipeline
    eid, lib = VALIDATION_ENTRY, cr.LIBRARY_RESULTS
    mine = cr._read(out_dir / "catalogue.json")["entries"][0]
    frozen = next(e for e in cr._read(lib / "catalogue.json")["entries"] if e["entry_id"] == eid)
    diffs = []
    pipeline._compare(mine, frozen, "entry", diffs, pipeline.RTOL)
    h1, a1 = ie.read_export(out_dir / "entries" / f"{eid}.h5")
    h2, a2 = ie.read_export(lib / "entries" / f"{eid}.h5")
    pipeline._compare(h1, h2, "header", diffs, pipeline.RTOL)
    pipeline._compare_arrays(a1, a2, "arrays", diffs, pipeline.RTOL)
    published = {"transfer_review": cr._read(lib / "checks" / "transfer-gate-review.json")["points"][eid],
                 "record_length": next(r for r in cr._read(lib / "checks" / "record-length-requirements.json")["rows"]
                                       if r["model"] == MODEL and r["params"] == {"r0_over_M": VALIDATION_R0})}
    pipeline._compare(studies, published, "studies", diffs, pipeline.RTOL)
    rows = [{"difference": d, "class": classify(d), "relative": cr._relative(d)} for d in diffs]
    unexpected = [r for r in rows if r["class"] == "UNEXPECTED"]
    by_class = {}
    for name, why, _ in REPRODUCTION_CLASSES:
        sel = [r for r in rows if r["class"] == name]
        rel = [r["relative"] for r in sel if r["relative"] is not None]
        by_class[name] = {"why": why, "count": len(sel), "max_relative": max(rel) if rel else None}
    td = {}
    pairs = [(f"common/{k}", a1["common"][k], a2["common"][k]) for k in ("eco", "bh")] + \
            [(f"native/{k}/psi", a1["native"][k]["psi"], a2["native"][k]["psi"]) for k in sorted(a2["native"])]
    for name, x, y in pairs:
        x, y = np.asarray(x), np.asarray(y)
        td[name] = float(np.max(np.abs(x - y)) / np.max(np.abs(y))) if x.shape == y.shape else None
    delays = cr.delay_states(out_dir / "entries" / f"{eid}.h5", lib / "entries" / f"{eid}.h5")
    ok = not unexpected and delays["state"] == "PASS"
    return {"rule": "eco_library.pipeline compare (every number and array within %g relative; provenance keys "
                    "excluded); every difference beyond it in a class of REPRODUCTION_CLASSES" % pipeline.RTOL,
            "compared": ["the catalogue 1.1 entry", "the export header and every array",
                         "the transfer-gate review row and the record-length row (results/checks)"],
            "state": "PASS" if ok else "FAIL", "td_records_max_relative_difference": td, "classes": by_class,
            "delay_states": delays, "unexpected": unexpected, "differences": rows}


def stored_signature(entry_id: str) -> dict:
    ents = cr._read(SIGNATURES_JSON)["entries"]
    if isinstance(ents, list):
        ents = {e["entry_id"]: e for e in ents}
    return ents[entry_id]


def components(sig: dict) -> list:
    return list((sig.get("ringing") or {}).get("stable_components") or [])


def states(c: dict) -> dict:
    mm, rc = c.get("matched_mode") or {}, c.get("root_check") or {}
    return {"bh_qnm_like": c.get("bh_qnm_like"), "matched_mode": mm.get("branch_id"), "match_state": mm.get("state"),
            "root_check": rc.get("state"), "cavity_pole": c.get("cavity_pole")}


def stage3_check(sig: dict) -> dict:
    """The reproduced entry's stable components against the stored stage-3 record's, in order."""
    mine, stored = components(sig), components(stored_signature(VALIDATION_ENTRY))
    rows, ok = [], len(mine) == len(stored)
    for a, b in zip(mine, stored):
        wa, wb = complex(*a["omega"]), complex(*b["omega"])
        amp_a, amp_b = a["amplitude_at_start_over_A_ref"], b["amplitude_at_start_over_A_ref"]
        row = {"omega": [wa.real, wa.imag], "states": states(a), "same_states": states(a) == states(b),
               "omega_relative_difference": abs(wa - wb) / abs(wb),
               "amplitude_relative_difference": abs(amp_a - amp_b) / abs(amp_b)}
        ok = ok and row["same_states"] and row["omega_relative_difference"] <= STAGE3_TOL and \
            row["amplitude_relative_difference"] <= STAGE3_TOL
        rows.append(row)
    return {"rule": f"the same stable components in the same order: count, BH-likeness, matched mode and its state, "
                    f"root-check and cavity-pole states equal; omega and the starting amplitude within "
                    f"{STAGE3_TOL:g} relative", "count": [len(mine), len(stored)], "components": rows,
            "state": "PASS" if ok else "FAIL"}


def validate(workers: int = 4, verbose: bool = True) -> dict:
    """The chain on block B1's own WH and BH archives (WH 2.0005): archive identity, mirror, reproduction, stage 3."""
    from eco_library import offfiducial as off
    say = (lambda *a: print("[validation]", *a, flush=True)) if verbose else (lambda *a: None)
    lay = validation_layout()
    full = cr.b1_layout(lay)
    labels = (cr.B1_RERUN / "labels.txt").read_text(encoding="utf8").split()
    _copy_b1(lay, JOBS)
    _copy_b1(full, labels)
    plan = cr._read(lay.root / "plan.json")
    copied = cr._read(cr.B1_RERUN / "COPIED_FROM.json")["files_sha256"]
    frozen = next(e for e in cr._read(cr.LIBRARY_RESULTS / "catalogue.json")["entries"]
                  if e["entry_id"] == VALIDATION_ENTRY)
    published = {r["file"].split("/", 2)[-1]: r["sha256"] for rows in frozen["records"].values() for r in rows}
    archives = {}
    for label in JOBS:
        rel = off.output_path(Path("."), plan["jobs"][label]).as_posix()
        sha = cr._sha256(lay.root / rel)
        archives[label] = {"file": rel, "sha256": sha, "equals_stage3_manifest": copied.get(rel) == sha,
                           "in_published_entry": rel in published,
                           "equals_published_entry": published.get(rel, sha) == sha}
    identity_ok = all(a["equals_stage3_manifest"] and a["equals_published_entry"] for a in archives.values()) and \
        sum(a["in_published_entry"] for a in archives.values()) == len(published)
    out_dir = lay.lib / "record"
    result = build(lay, out_dir, workers, 0., f"{COMMAND} (validation on block B1's WH 2.0005)", say)
    if result["entry_id"] != VALIDATION_ENTRY:
        raise RuntimeError(f"rebuilt {result['entry_id']}, expected {VALIDATION_ENTRY}")
    say("mirror check: the library's own assembly on all 44 archives")
    with mock.patch.object(cr, "MODEL", MODEL):
        mirror = cr.mirror_check(lay, out_dir)
    say("reproduction of the published entry")
    repro = reproduction(out_dir, result["studies"])
    say("stage-3 signature")
    lib = load_record(out_dir, lay.root)
    sig = signature(lib.entries[VALIDATION_ENTRY])
    cr._write_json(lay.lib / "signature.json", sig)
    s3 = stage3_check(sig)
    ok = identity_ok and mirror["state"] == "PASS" and repro["state"] == "PASS" and s3["state"] == "PASS"
    doc = {"version": "dominance-validation/1", "entry_id": VALIDATION_ENTRY, "state": "PASS" if ok else "FAIL",
           "source": "block B1's 12 WH and BH archives and, for the mirror, all 44 archives that stage 3 uses, copied "
                     "from signatures/runs/E0-B1 (the library's own B1 run)",
           "archives": {"state": "PASS" if identity_ok else "FAIL", "rows": archives},
           "mirror": mirror, "reproduction": repro, "stage3": s3,
           "stage3_analysis": {"code": STAGE3_ANALYSIS, "root_search_bound_abs_M_omega": ROOT_SEARCH_BOUND,
                               "searches_stopped": stopped_searches(sig)},
           "build": {k: result[k] for k in ("state", "transfer", "modes", "reflection", "export_audit",
                                            "status_audit")},
           "inputs": validation_inputs()}
    cr._write_json(VALIDATION_FILE, doc)
    say(f"validation {doc['state']}: archives {doc['archives']['state']}, mirror {mirror['state']}, "
        f"reproduction {repro['state']}, stage 3 {s3['state']}")
    return doc
