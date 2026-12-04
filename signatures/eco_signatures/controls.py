"""Targeted controls (not version 1): source width and observer position at the B0 points.

The library's own block runner (``python -m eco_library offfiducial plan --experiment ...`` and ``run``) was
used, unchanged, to recompute the production sequences (three levels, ECO and matched BH reference) of the B0
points GS M/a = 0.44, WH r0/M = 2.005, BS sigma_c = 0.22 and QH E_Pl M = 1e10 for three experiments: S3
(sigma = 3 M), S5 (sigma = 5 M) and O120 (observer r* = 120 M).  The records live in
``signatures/runs/<exp>-B0`` (not tracked; the plan and every archive read are recorded with their sha256: the
production and BH-reference archives in ``runs[key].archives``, the control-only archives behind the record's own
controls term in ``runs[key].controls_provenance``).  ``load_control`` applies the
adapter's E0 checks to them and refuses on any inconsistency: the plan's experiment is E0 with only the tag's
change (fingerprint recomputed) and every job uses it; the window shift is (r*_s - 55) + (r*_o - 95); the point
is the E0 entry's, with the adapter's BH reference per model and its declared orders; labels run coarse to fine
with measured dx (and dt) ratio 2 for ECO and BH, ECO and BH dx equal per level (matched resolution); every ECO,
BH-reference, block-BH and QH-stage record passed every check (only True passes), solver OK, produced under this
plan (producer plan digest = the plan's canonical digest); every series covers the analysis span after the shift;
QH: the internal BH stage is bitwise equal to the block BH and record = stage + correction exactly.  The library's
systematic controls of each point (the plan's control jobs: the E0 block's 26) are run into the same root and read
at the record's retarded time (numerics.load_controls with the shift): the controls term is ASSESSED only when
every listed control is run, covers the analysis span and the root reproduces the record; otherwise it is
NOT_ASSESSED (never zero) and the control floors carry refinement and interpolation terms only (REFINEMENT_ONLY).

What the comparison can establish, per category (B0 points and these three experiments only):

* object poles (GS/WH oscillatory components other than the subtracted BH mode: matched verified modes, unlisted
  components, cavity poles), and every other matched pair: each axis (Re, Im) is decided by evidence.decide on the
  difference control - E0 (``_decide_pair``, rule |d| <= K_SIG u), u_other = the method spread, the control
  sensitivity and the interpolation term (the refit on the record plus its interpolation estimate) of both sides.  With both refinement ladders CONVERGED (ESTIMATE) their Richardson-type estimates are
  added and the fine values compared; with a NON_ASYMPTOTIC ladder (LEVELS) its sigma_num is a descriptive level spread
  (kept in the record, ``not_converged``, never an uncertainty) and the difference is decided on each refinement level
  (control_l - E0_l, same index = same resolution) with u_other alone.  UNCHANGED when both axes are within, CHANGED
  when an axis is beyond, LEVEL_DEPENDENT when no axis is beyond but an axis changes with resolution (not decisive).
  An unknown term (an UNQUANTIFIED ladder, or a NON_ASYMPTOTIC one without its levels; method missing; controls
  NOT_ASSESSED, LOST_IN_CONTROL or missing; interpolation not ASSESSED with a value) makes the row UNQUANTIFIED with
  ``missing``; when only controls terms are unknown, or an interpolation term was not assessed, the comparison is
  decided within the known terms the same way and kept as ``known_terms`` (WITHIN / OUTSIDE / LEVEL_DEPENDENT): WITHIN
  persists when the non-negative unknown term is added, OUTSIDE and LEVEL_DEPENDENT may not.  Every compared row carries both sides' Re/Im ladder states and p_obs, ``refinement_mode`` [re, im]
  (ESTIMATE / LEVELS, None where the refinement term is unknown) and ``level_differences`` (control_l - E0_l of a LEVELS
  decision; None on an axis that decided nothing, so on both axes of a row UNQUANTIFIED for an unknown term, whose
  ``known_terms`` keeps its own) (a control record without its systematic controls has controls NOT_ASSESSED, so its
  object-pole rows are UNQUANTIFIED);
* the subtracted BH component (Schwarzschild n = 0 in the residual) is a property of the reference, not of the
  object; it is compared, but it says nothing about the object;
* a component whose BH-likeness is not decided (bh_qnm_like_state LEVEL_DEPENDENT, or UNQUANTIFIED: an unknown term
  or missing levels; no verified pole identifying it: bh_likeness_undecided) is neither the subtracted mode nor an
  object pole: it is matched and
  listed, but no comparison is read from it, and a statement about every object pole (or, for the BS, about the
  only late component) that it could affect decides nothing;
* tail approximants (non-oscillatory components) are fits of the power-law tail, not poles;
* matching is one-to-one (Hungarian on the relative distance, gated by MP_STABLE_REL in Re), in both directions.
  An unmatched E0 object pole with an unmatched control object component within CONTROL_MOVED_REL in Re (a second
  one-to-one assignment) is MOVED.  Every other unmatched E0 component is NOT_SEEN and records the nearest control
  component and |d omega|; for an object pole, the expected control amplitude range is compared with the control's
  injection recovery bracket at its frequency (in the control's own A_ref; ringing.recoverability with every phase
  tried at every tested amplitude): NOT_SEEN_BELOW_LIMIT (the whole range at or below A_none, the largest tested
  amplitude recovered at no phase, every smaller one also recovered at no phase: an unobserved component, consistent
  with being present below the method's sensitivity), NOT_SEEN_ABOVE_LIMIT (the whole range at or above A_thr, the
  smallest tested amplitude recovered at every phase, every larger one also: it would have been recovered, so the pole
  or its excitation changed), NOT_SEEN_UNCALIBRATED otherwise (no bracket, no expected range, or a range reaching
  (A_none, A_thr), where recovery depends on the unknown phase or was not tested).  An unmatched control component is
  NEW; for an object component, its expected E0 amplitude range is compared with the E0 entry's bracket the same way:
  NEW_ABOVE_E0_LIMIT (E0 would have recovered it), NEW_BELOW_E0_LIMIT, NEW_UNCALIBRATED.  The excitation ratio
  (control/E0 amplitude of a matched object pole) depends on frequency (for a Gaussian source of width sigma its log is
  linear in Re(omega^2), slope -(sigma_c^2 - sigma_0^2)/2), so the expected range of an unmatched pole is taken from the
  two matched object poles adjacent to it in Re(omega^2), between whose ratios it is assumed to lie (monotone between
  adjacent matched poles; ``_expected_range``); a pole outside the matched Re(omega^2) span, or a row with fewer than
  two matched object poles, has no expected range (UNCALIBRATED).  The brackets carry their floor state: on a
  REFINEMENT_ONLY floor recovery can only be too easy, so a BELOW result stays usable and an ABOVE result does not
  (``limit_usable``);
* windows and warnings: each window's [E0, control] state, resolved flag, e_rms and snr_num, and the PRE_ONSET and
  BH_DEFICIT states with their floor states.  Under a REFINEMENT_ONLY floor only a negative finding is usable
  (resolved False; warning NOT_RAISED or CLEARED), because the missing control term can only raise the floor; a
  known value that differs while either floor is incomplete is listed in ``flips_on_incomplete_floor``, and a pair
  without two usable findings in ``not_comparable``;
* BS: the prompt residual and the late behaviour (BH-deficit fraction f_0, the subtracted BH mode); BS has no
  pole of its own in the record;
* QH: packet arrival and amplitude (the prescription defines no mode spectrum here);
* classes: compared with the *current* E0 analysis.
Amplitudes and energies are expected to change (properties of the injected pulse); the A_res ratios and the QH
first-packet shift are descriptive records that decide nothing.  Their uncertainties use estimates only: a ratio's
relative uncertainty sums each side's CONVERGED refinement estimate with its controls and interpolation terms (None
when a term is unknown; the refinement-only value is then given as a labelled lower bound), and the shift's
sigma_num sums the packets' CONVERGED estimates.  A NON_ASYMPTOTIC side has no estimate (its spread stays in
``sides``): the uncertainty is then None and the ratio or shift on each refinement level is recorded instead.  The
injection-limit states (``_expected_range``, ``_limit``) use amplitudes and thresholds, no sigma_num, and the window
and warning comparisons use the floor states (waveform floors).  The O120 records are compared at retarded time t -
25 M (the library's propagation convention).
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from . import evidence, numerics, paths, ringing, rules
from .adapter import BH_SEQUENCE, E0, EntryRecord, digest
from .rootcheck import component_sigma, computed_from, not_assessed, sigma_terms, unknown_terms

EXPERIMENTS = {"S3": "S3-B0", "S5": "S5-B0", "O120": "O120-B0"}
EXPERIMENT_CHANGES = {"S3": {"sigma": 3.0}, "S5": {"sigma": 5.0}, "O120": {"observer_global_rstar": 120.0}}
EXPECTED_EXPERIMENT = {tag: {**E0, **ch} for tag, ch in EXPERIMENT_CHANGES.items()}   # everything else is E0
B0 = {"GS": "gs-compactness-0.44-E0", "WH": "wh-r0_over_M-2.005-E0", "BS": "bs-sigma_c-0.22-E0",
      "QH": "qh-EplM-1e+10-E0"}
LEVELS = ("coarse", "medium", "fine")
BH_SEQ = {"GS": "BHGS", "WH": "BH", "BS": "BH", "QH": None}   # the plan point's bh_sequence (QH: internal stage)
REFERENCE_RSTAR = (55.0, 95.0)       # source and observer of the declared windows (library window_shift rule)
DX_REL_TOL = 1e-9                    # refinement ratio 2 and matched ECO/BH dx (adapter._check_levels tolerance)
PARTS, SIDES = ("re", "im"), ("e0", "control")


def _off():
    lib = str(paths.LIBRARY_ROOT)
    if lib not in sys.path:
        sys.path.insert(0, lib)
    from eco_library import offfiducial as off            # noqa: E402 (read-only use)
    from eco_library.convergence import common_series     # noqa: E402
    return off, common_series


# one definition of the record-check semantics for production and control-only jobs (numerics._payload)
failed_checks = numerics.failed_checks
_finite_positive = numerics.finite_positive


def _validated(off, root, plan, label, model, params, canonical, what) -> dict:
    """One job of the plan, read by the library's loader (historical mode: identity, schema and checksums
    enforced) and checked: the job's experiment is the plan's (BS/QH request settings too), its model and
    parameters, every check passed, solver OK, produced under this plan (producer plan digest), archive present
    and hashed, measured dx and dt in the metadata."""
    job = plan["jobs"][label]
    spec = job["spec"] if "spec" in job else job["request"]
    where = f"{root.name} {what} {label}"
    exp = plan["experiment"]
    if spec.get("experiment") != exp:
        raise ValueError(f"{where}: the job's experiment differs from the plan's")
    if spec.get("model") != model or dict(spec.get("params") or {}) != dict(params):
        raise ValueError(f"{where}: job is {spec.get('model')} {spec.get('params')}, expected {model} {params}")
    if "request" in job:
        s = spec.get("settings", {})
        got = (s.get("source_global"), s.get("observer_global"), s.get("sigma"))
        if got != (exp["source_global_rstar"], exp["observer_global_rstar"], exp["sigma"]):
            raise ValueError(f"{where}: request settings {got} contradict the experiment")
    arc = Path(off.output_path(root, job))
    if not arc.is_file():
        raise ValueError(f"{where}: archive {arc.name} missing")
    p = off.load_job(root, job, None, mode="historical")
    bad = failed_checks(p.get("checks"))
    if bad:
        raise ValueError(f"{where}: failed record checks {bad}")
    meta = p.get("metadata") or {}
    if meta.get("solver_status") != "OK":
        raise ValueError(f"{where}: solver status {meta.get('solver_status')!r}")
    prov = p.get("provenance") or {}
    if prov.get("plan_sha256") != canonical:
        raise ValueError(f"{where}: produced under plan digest {prov.get('plan_sha256')}, not this plan's {canonical}")
    if not (_finite_positive(meta.get("actual_dx")) and _finite_positive(meta.get("dt"))):
        raise ValueError(f"{where}: measured dx or dt missing from the record metadata")
    return {"payload": p, "identity": job["identity"], "archive": f"records/{arc.name}",
            "sha256": numerics.sha256_file(arc), "dx": float(meta["actual_dx"]), "dt": float(meta["dt"]),
            "producer": {k: prov.get(k) for k in ("git_commit", "git_dirty", "plan_sha256")}}


def _ratio2(values, where: str) -> None:
    if len(values) != 3 or not all(_finite_positive(v) for v in values) or \
            not all(abs(values[i] / values[i + 1] - 2.0) <= DX_REL_TOL for i in range(2)):
        raise ValueError(f"{where}: {values} is not coarse to fine with ratio 2")


def _sequence(plan, name: str, model: str, order: int, reference, where: str) -> list:
    """Labels of a plan sequence after checking its model, field, level order, declared order and BH reference."""
    seq = plan["sequences"][name]
    labels = [f"{name}_{lv}" for lv in LEVELS]
    if (seq.get("model"), seq.get("field"), list(seq.get("labels", [])), seq.get("expected_order"),
            seq.get("bh_reference")) != (model, "psi", labels, order, reference):
        raise ValueError(f"{where}: sequence {name} is {seq.get('model')} {seq.get('field')} {seq.get('labels')} "
                         f"order {seq.get('expected_order')} reference {seq.get('bh_reference')}; expected {model} psi "
                         f"{labels} order {order} reference {reference}")
    return labels


def load_control(tag: str, model: str, e0: EntryRecord) -> EntryRecord:
    """An analysis record of one control run, after the checks of the module doc (ValueError on any failure).
    Native arrays are kept (interpolation term); dx and dx_bh are the records' measured spacings."""
    off, common_series = _off()
    root = paths.EXTRA_RUNS / EXPERIMENTS[tag]
    where = f"{EXPERIMENTS[tag]} {model}"
    plan_raw = (root / "plan.json").read_bytes()
    plan = json.loads(plan_raw)
    canonical = off.plan_sha256(plan)
    exp = dict(plan["experiment"])
    if exp != EXPECTED_EXPERIMENT[tag]:
        bad = {k: (exp.get(k), v) for k, v in EXPECTED_EXPERIMENT[tag].items() if exp.get(k) != v}
        raise ValueError(f"{where}: experiment is not E0 with {EXPERIMENT_CHANGES[tag]} only: {bad or sorted(exp)}")
    if digest(exp) != plan.get("experiment_fingerprint"):
        raise ValueError(f"{where}: experiment fingerprint does not recompute")
    shift = (exp["source_global_rstar"] - REFERENCE_RSTAR[0]) + (exp["observer_global_rstar"] - REFERENCE_RSTAR[1])
    if plan["common_experiment"].get("window_shift_M") != shift:
        raise ValueError(f"{where}: window shift {plan['common_experiment'].get('window_shift_M')} != "
                         f"(r*_s - 55) + (r*_o - 95) = {shift}")
    point = plan["points"][model]
    if point["params"] != e0.params:
        raise ValueError(f"{where}: control point {point['params']} is not the E0 point {e0.params}")
    if point.get("sequence") != model or point.get("bh_sequence") != BH_SEQ[model]:
        raise ValueError(f"{where}: point sequence {point.get('sequence')} / BH sequence {point.get('bh_sequence')}, "
                         f"expected {model} / {BH_SEQ[model]}")
    labels = _sequence(plan, model, model, e0.declared_order["eco"], BH_SEQUENCE[model], where)
    eco = [_validated(off, root, plan, lb, model, e0.params, canonical, "ECO") for lb in labels]
    if model == "QH":
        bl = _sequence(plan, "BH", "BH", e0.declared_order["bh"], None, where)
        ref = [_validated(off, root, plan, lb, "BH", {}, canonical, "block BH") for lb in bl]
        stage, bdx, bdt = [], [], []
        for lv, x, b in zip(LEVELS, eco, ref):
            st = x["payload"]["result"]["bh_reference"]
            bad = failed_checks(st.get("checks"))
            meta = st.get("metadata") or {}
            if bad or meta.get("solver_status") != "OK":
                raise ValueError(f"{where} {lv}: internal BH stage failed checks {bad} / solver {meta.get('solver_status')!r}")
            t_s, y_s = np.asarray(st["t"]), np.asarray(st["psi"])
            t_b, y_b = np.asarray(b["payload"]["t"]), np.asarray(b["payload"]["psi"])
            if not (t_s.shape == t_b.shape and y_s.shape == y_b.shape and np.array_equal(t_s, t_b)
                    and np.array_equal(y_s, y_b)):
                raise ValueError(f"{where} {lv}: internal BH stage is not bitwise equal to the block BH {bl}")
            stage.append({"t": t_s, "psi": y_s})
            bdx.append(float(meta.get("actual_dx", b["dx"])))
            bdt.append(float(meta.get("dt", b["dt"])))
        corr = [{"t": np.asarray(x["payload"]["t"]), "psi": np.asarray(x["payload"]["result"]["response"]["correction"])}
                for x in eco]
        series = [{"t": np.asarray(x["payload"]["t"]), "psi": np.asarray(x["payload"]["psi"])} for x in eco]
        for lv, s, b, c in zip(LEVELS, series, stage, corr):
            if not (s["psi"].shape == b["psi"].shape == c["psi"].shape and np.array_equal(s["psi"], b["psi"] + c["psi"])):
                raise ValueError(f"{where} {lv}: record != stage + correction")
        groups = (("eco", series), ("bh", stage), ("correction", corr))
        ref_text = (f"internal BH stage: checks passed, solver OK, bitwise equal (t and psi) to the block BH {bl}; "
                    "record = stage + correction exactly on every level")
    else:
        bl = _sequence(plan, BH_SEQ[model], "BH", e0.declared_order["bh"], None, where)
        ref = [_validated(off, root, plan, lb, "BH", {}, canonical, "BH reference") for lb in bl]
        bdx, bdt = [x["dx"] for x in ref], [x["dt"] for x in ref]
        series = [{"t": np.asarray(x["payload"]["t"]), "psi": np.asarray(x["payload"]["psi"])} for x in eco]
        groups = (("eco", series), ("bh", [{"t": np.asarray(x["payload"]["t"]), "psi": np.asarray(x["payload"]["psi"])}
                                           for x in ref]))
        ref_text = f"BH reference {BH_SEQ[model]} {bl} (the adapter's reference for {model})"
    dxs, dts = [x["dx"] for x in eco], [x["dt"] for x in eco]
    for vals, what in ((dxs, "ECO dx"), (dts, "ECO dt"), (bdx, "BH dx"), (bdt, "BH dt")):
        _ratio2(vals, f"{where} {what}")
    if not all(abs(a / b - 1.0) <= DX_REL_TOL for a, b in zip(dxs, bdx)):
        raise ValueError(f"{where}: ECO dx {dxs} and BH dx {bdx} differ (not matched resolution)")
    hi = shift + rules.WINDOWS["F"][1]
    native = {}
    for name, ss in groups:
        for lv, s in zip(LEVELS, ss):
            if s["t"][0] > shift + 1e-9 or s["t"][-1] < hi:
                raise ValueError(f"{where} {name}_{lv}: record covers [{s['t'][0]}, {s['t'][-1]}], "
                                 f"analysis needs [{shift}, {hi}]")
            native[f"{name}_{lv}"] = {"t": s["t"] - shift, "psi": s["psi"]}
    used = dict(zip(labels, eco)) | dict(zip(bl, ref))
    checks = [
        f"plan {EXPERIMENTS[tag]}/plan.json: experiment = E0 with {EXPERIMENT_CHANGES[tag]} only, fingerprint "
        f"recomputed; window shift {shift:g} M = (r*_s - 55) + (r*_o - 95)",
        f"point {model}: parameters = {e0.entry_id}'s; sequence {labels} (declared order {e0.declared_order['eco']}); "
        + ref_text,
        f"{len(used)} archives {sorted(used)}: read by the library loader (identity and checksums), job experiment = "
        f"plan's, every check passed, solver OK, producer plan digest = this plan's canonical digest {canonical[:16]}",
        f"levels coarse to fine: ECO dx {dxs}, BH dx {bdx}, ratio 2 in dx and dt; ECO and BH dx equal per level "
        "(matched resolution)",
        f"coverage: every {', '.join(n for n, _ in groups)} series covers [{shift:g}, {hi:g}] M (analysis span "
        f"[0, {rules.WINDOWS['F'][1]:g}] M after the retarded shift)"]
    allser = [s for _, ss in groups for s in ss]
    t, ys = common_series(allser, dt=0.07)
    keep = (t - shift) >= 0.0
    t = (t - shift)[keep]
    eco_c, bhc = np.vstack([y[keep] for y in ys[:3]]), np.vstack([y[keep] for y in ys[3:6]])
    res = np.vstack([y[keep] for y in ys[6:9]]) if model == "QH" else eco_c - bhc
    exp_ret = {**exp, "observer_global_rstar": exp["observer_global_rstar"] - shift}   # retarded frame
    rec = EntryRecord(
        entry_id=f"{e0.entry_id}@{tag}", model=model, params=dict(e0.params), value=e0.value,
        state=f"CONTROL_{tag}", reasons=[], block="B0", usable_for_claims=True, experiment=exp_ret,
        coordinates={}, x_interface=e0.x_interface, interface_kind=e0.interface_kind, t=t, eco=eco_c, bh=bhc,
        res=res, residual_source=e0.residual_source, native=native, dx=tuple(dxs), dx_bh=tuple(bdx), ratio=2.0,
        declared_order=dict(e0.declared_order),
        bh_reference={"library_reference": BH_SEQUENCE[model], "labels": bl,
                      "analysis_mode": "CO_COMPUTED_SAME_SOLVER" if model == "QH" else "MATCHED_RESOLUTION"},
        record_ids={**{f"eco_{lv}": x["identity"] for lv, x in zip(LEVELS, eco)},
                    **{f"bh_{lv}": x["identity"] for lv, x in zip(LEVELS, ref)}},
        modes=e0.modes, modes_status=e0.modes_status, modes_withdrawn=e0.modes_withdrawn,
        reflectivity=e0.reflectivity, library_windows={}, coverage={}, not_covered=[], independent_method={},
        prescription_domain=None,
        provenance={"file": f"signatures/runs/{EXPERIMENTS[tag]} (not tracked)",
                    "plan_sha256": hashlib.sha256(plan_raw).hexdigest(), "plan_canonical_sha256": canonical,
                    "archives_sha256": {lb: x["sha256"] for lb, x in used.items()},
                    "archives": {lb: {k: x[k] for k in ("identity", "archive", "sha256", "producer")}
                                 for lb, x in used.items()},
                    "experiment": exp, "experiment_fingerprint": plan["experiment_fingerprint"],
                    "retarded_time_shift_M": shift},
        checks=checks)
    # the experiment's own systematic controls (the plan's control jobs, run into the same root), read at the
    # record's retarded time: ASSESSED only when every listed control is run, covers F and the root reproduces the
    # record (numerics.load_controls); otherwise NOT_ASSESSED with the reason (the floors are then REFINEMENT_ONLY)
    rec.controls_override = numerics.load_controls(rec, root, shift=shift, experiment=exp)
    return rec


# ------------------------------------------------------------------ comparison
def category(c: dict, model: str) -> str:
    """tail_approximant (non-oscillatory: Re w < TAIL_RE_MAX), subtracted_bh_mode (BH-like: bh_qnm_like_state
    WITHIN), bh_likeness_undecided (its BH-likeness is not decided, LEVEL_DEPENDENT or UNQUANTIFIED, and no verified
    pole identifies it,
    cavity_pole not True, as signatures._cavity_pole: neither the subtracted mode nor an object pole, kept apart and
    decided nowhere), object_pole (GS/WH: matched to a library mode in any state, verified, unlisted, or cavity_pole
    True; the tri-state None is not a pole), else other_component."""
    if c.get("non_oscillatory", complex(*c["omega"]).real < rules.TAIL_RE_MAX):
        return "tail_approximant"
    if c.get("bh_qnm_like"):
        return "subtracted_bh_mode"
    if (c.get("bh_qnm_like_state") in (evidence.LEVEL_DEPENDENT, evidence.UNQUANTIFIED)
            and c.get("cavity_pole") is not True):
        return "bh_likeness_undecided"
    if model in ("GS", "WH") and (c.get("matched_mode") or c.get("verified_mode") or c.get("unlisted")
                                  or c.get("cavity_pole") is True):
        return "object_pole"
    return "other_component"


def _sigma(c: dict, part: str):
    """Combined uncertainty of one side in Re or Im as one number: CONVERGED refinement estimate + method + controls +
    interpolation (evidence.combine).  None when a term is unknown (refinement unquantified, method missing, controls
    NOT_ASSESSED, LOST_IN_CONTROL: the component is not robust to a control, or ASSESSED without the term; interpolation
    not ASSESSED with a value) and for a NON_ASYMPTOTIC
    ladder, which has no estimate: ``_compare_pair`` decides it on the levels (``_decide_pair``)."""
    return component_sigma(c, part)


def match(e0: list, ct: list, rel: float = rules.MP_STABLE_REL) -> tuple:
    """One-to-one assignment of control components to E0 components (relative distance, gate |d Re| <= rel Re)."""
    if not e0 or not ct:
        return {}, set(range(len(ct)))
    w0 = [complex(*c["omega"]) for c in e0]
    wc = [complex(*c["omega"]) for c in ct]
    gate = np.array([[abs(b.real - a.real) <= rel * a.real for b in wc] for a in w0])
    cost = np.where(gate, np.array([[abs(b - a) / abs(a) for b in wc] for a in w0]), 1e6)
    ri, ci = linear_sum_assignment(cost)
    pairs = {int(i): int(j) for i, j in zip(ri, ci) if gate[i, j]}
    return pairs, set(range(len(ct))) - set(pairs.values())


def _ladders(c: dict) -> dict:
    return {part: {"state": c[part].get("state"), "p_obs": c[part].get("p_obs")} for part in PARTS}


def _decide_pair(c: dict, b: dict, part: str, controls: bool = True) -> dict:
    """evidence.decide of "control component b equals E0 component c" in Re or Im: q = b - c (fine values), q_l = b_l -
    c_l on each refinement level (same index = same resolution), rule |q| <= K_SIG u, u_other = the method spread, the
    interpolation term and, with ``controls``, the control sensitivity of both sides (a control or interpolation term
    exists only when ASSESSED).  Without ``controls`` (the known-terms decision) an interpolation term that was not
    assessed (rootcheck.not_assessed) is left out too; one lost in its refit stays unknown.  Both ladders CONVERGED:
    their estimates are added (ESTIMATE); a NON_ASYMPTOTIC ladder: decided on the levels with u_other alone (LEVELS);
    state None when a term is unknown."""
    def terms(x):
        t = sigma_terms(x, part)
        keep_itp = controls or not not_assessed(x, "interpolation")
        return (t["method"],) + ((t["interpolation"],) if keep_itp else ()) + ((t["controls"],) if controls else ())
    u_other = evidence.combine(*(v for x in (c, b) for v in terms(x)))
    lc, lb = c.get(part), b.get(part)
    vc, vb = evidence.ladder_levels(lc), evidence.ladder_levels(lb)
    k = PARTS.index(part)
    return evidence.decide(evidence.within_rule(), float(b["omega"][k]) - float(c["omega"][k]), u_other, [lc, lb],
                           None if vc is None or vb is None else [y - x for x, y in zip(vc, vb)])


def _levels_missing(c: dict, b: dict) -> list:
    """CONVERGED sides without three finite levels on an axis that the other side's NON_ASYMPTOTIC ladder puts in LEVELS
    mode (the comparison then needs every ladder's levels; a NON_ASYMPTOTIC ladder without them is already an unknown
    refinement term, ``unknown_terms``)."""
    out = []
    for part in PARTS:
        lads = [c.get(part) or {}, b.get(part) or {}]
        if any(x.get("state") == evidence.NON_ASYMPTOTIC for x in lads):
            out += [f"{side}.{part}.levels" for side, x in zip(SIDES, lads)
                    if x.get("state") == evidence.CONVERGED and evidence.ladder_levels(x) is None]
    return out


def _verdict(decs: list) -> str:
    """Axis decisions combined: BEYOND on an axis decides; else LEVEL_DEPENDENT on an axis; else WITHIN (None when an
    axis is undecided)."""
    states = [x["state"] for x in decs]
    if None in states:
        return None
    return (evidence.BEYOND if evidence.BEYOND in states else
            evidence.LEVEL_DEPENDENT if evidence.LEVEL_DEPENDENT in states else evidence.WITHIN)


def _decision_record(decs: list) -> dict:
    return {"combined_sigma": [x["uncertainty"] for x in decs], "refinement_mode": [x["refinement_mode"] for x in decs],
            "level_differences": {p: x["q_levels"] for p, x in zip(PARTS, decs)},
            "axis_states": [x["state"] for x in decs]}


def _compare_pair(c: dict, b: dict) -> dict:
    """E0 component c against control component b: difference, both sides' ladders and controls states, and the
    state decided per axis by ``_decide_pair`` (evidence.decide): UNCHANGED (both axes within), CHANGED (an axis beyond),
    LEVEL_DEPENDENT (no axis beyond, an axis decided on the refinement levels changes with resolution: not decisive),
    or UNQUANTIFIED with ``missing`` (an unknown term: an UNQUANTIFIED ladder or one without the levels its LEVELS
    decision needs, a method term, a controls term not ASSESSED, an interpolation term not ASSESSED with a value; a
    NON_ASYMPTOTIC ladder with its levels is not missing).  When only controls terms are unknown, or an interpolation
    term was not assessed, the comparison is decided within the known terms (method and assessed interpolation terms of
    both sides, refinement by estimate or on the levels) and kept as ``known_terms`` (WITHIN / OUTSIDE /
    LEVEL_DEPENDENT).  ``combined_sigma`` = [u_re, u_im] as given to the rule (ESTIMATE: refinement + method + controls +
    interpolation of both sides; LEVELS: method + controls + interpolation of both sides), ``refinement_mode`` [re, im], ``level_differences`` (control_l - E0_l of a
    LEVELS decision) and ``axis_states``; ``not_converged`` lists the ladders that are not CONVERGED (information).  An
    UNQUANTIFIED row decides nothing: it records ``refinement_mode`` (each axis's mode, None where the refinement term is
    unknown) and ``level_differences`` None on an axis it did not decide, and no combined_sigma (readers then use
    ``known_terms``, which carries the known-terms decision's own record)."""
    d = complex(*b["omega"]) - complex(*c["omega"])
    row = {"control": b["omega"], "difference": [d.real, d.imag], "control_amplitude": b["amplitude_at_start_over_A_ref"],
           "amplitude_ratio": b["amplitude_at_start_over_A_ref"] / c["amplitude_at_start_over_A_ref"],
           "ladders": {"e0": _ladders(c), "control": _ladders(b)},
           "controls_basis": [c.get("controls_state"), b.get("controls_state")]}
    nonconv = [f"{side}.{part}" for side, x in zip(SIDES, (c, b)) for part in PARTS
               if (x.get(part) or {}).get("state") != evidence.CONVERGED]
    if nonconv:
        row["not_converged"] = nonconv
    missing = [m for part in PARTS for side, x in zip(SIDES, (c, b)) for m in unknown_terms(x, part, f"{side}.")]
    missing += _levels_missing(c, b)
    if missing:
        # no decision: the row still records each axis's refinement mode (ESTIMATE / LEVELS, None where the refinement
        # term is unknown) and no level differences; a known-terms decision keeps its own in ``known_terms``
        row.update(state="UNQUANTIFIED", missing=missing,
                   refinement_mode=[evidence.refinement_mode(c.get(p), b.get(p)) for p in PARTS],
                   level_differences={p: None for p in PARTS})
        side = dict(zip(SIDES, (c, b)))
        skippable = lambda m: (".controls " in m or (".interpolation " in m
                                                     and not_assessed(side[m.split(".", 1)[0]], "interpolation")))
        if all(skippable(m) for m in missing):
            decs = [_decide_pair(c, b, part, controls=False) for part in PARTS]
            v = _verdict(decs)
            row["known_terms"] = {"terms": "method and assessed interpolation terms of both sides, refinement by "
                                           "estimate or on the levels (controls term unknown, or an interpolation "
                                           "term not assessed)", **_decision_record(decs),
                                  "state": {evidence.WITHIN: "WITHIN", evidence.BEYOND: "OUTSIDE"}.get(v, v),
                                  "ladders_converged": not nonconv,
                                  "note": "decided within the known terms: WITHIN persists when an unknown non-negative "
                                          "controls term is added, OUTSIDE and LEVEL_DEPENDENT may not; a "
                                          "LOST_IN_CONTROL side is not robust to a control"}
        return row
    decs = [_decide_pair(c, b, part) for part in PARTS]
    row.update(_decision_record(decs))
    v = _verdict(decs)
    if v is None:            # every term is known, so only a non-finite input gets here: unknown stays unknown
        row.update(state="UNQUANTIFIED", combined_sigma=None,
                   missing=["comparison undecided (non-finite difference or level values)"])
        return row
    row["state"] = {evidence.WITHIN: "UNCHANGED", evidence.BEYOND: "CHANGED"}.get(v, evidence.LEVEL_DEPENDENT)
    return row


def _nearest(w: complex, comps: list, model: str, partner: dict):
    """The component of ``comps`` nearest to w, |d omega| and its own one-to-one partner (None: unmatched)."""
    if not comps:
        return None
    j = min(range(len(comps)), key=lambda k: abs(complex(*comps[k]["omega"]) - w))
    b = comps[j]
    wb = complex(*b["omega"])
    return {"omega": b["omega"], "abs_d_omega": abs(wb - w), "rel_d_omega": abs(wb - w) / abs(w),
            "rel_d_re": abs(wb.real - w.real) / abs(w.real), "category": category(b, model),
            "amplitude": b["amplitude_at_start_over_A_ref"], "partner": partner.get(j)}


def _recovery(rec, w: complex, a_ref=None) -> dict:
    """Injection recovery bracket of ``rec`` at w (every phase tried at every tested amplitude: A_thr, A_first_failed,
    A_none and the number of phases recovered per amplitude), in units of rec's own A_ref (the unit of its component
    amplitudes); ``a_ref`` only changes the injection scale (the amplitudes are converted)."""
    unit = getattr(rec, "A_ref")
    scale = unit if a_ref is None else a_ref
    r = ringing.recoverability(rec, scale, "res", w, lower_bracket=True)
    cv = lambda x: None if x is None else x * scale / unit
    return {"state": r.get("state"), "A_thr_over_A_ref": cv(r.get("A_thr_over_A_ref")),
            "floor_state": r.get("floor_state"), "floor_refinement_term": r.get("floor_refinement_term"),
            "threshold_bracketed": r.get("threshold_bracketed"),
            "A_first_failed_over_A_ref": cv(r.get("A_first_failed_over_A_ref")),
            "A_none_over_A_ref": cv(r.get("A_none_over_A_ref")),
            "phases_recovered": [[cv(x["A_over_A_ref"]), x.get("n_recovered"), len(x.get("phases") or [])]
                                 for x in r.get("rows") or []]}


def _re_w2(omega) -> float:
    w = complex(*omega)
    return (w * w).real


def _excitation(rows: dict, e0c: list) -> dict:
    """The excitation ratios (control/E0 amplitude) of the matched object poles: min/max/median over all of them
    (descriptive) and ``points`` [Re(omega^2), ratio, omega] sorted by Re(omega^2), from which ``_expected_range``
    brackets an unmatched pole; None without a matched object pole."""
    pts = sorted([_re_w2(e0c[i]["omega"]), rows[i]["amplitude_ratio"], e0c[i]["omega"]]
                 for i in rows if rows[i]["category"] == "object_pole")
    if not pts:
        return None
    r = [p[1] for p in pts]
    return {"median": float(np.median(r)), "min": float(min(r)), "max": float(max(r)), "n": len(r), "points": pts,
            "basis": "amplitude ratio control/E0 of the matched object poles"}


def _expected_range(amplitude, exc, omega, invert: bool = False) -> dict:
    """The expected amplitude range of an unmatched object pole at ``omega``: amplitude x ratio (an E0 pole in the
    control) or amplitude / ratio (a control component in E0), the ratio bracketed by the excitation ratios of the
    matched object poles adjacent to it in Re(omega^2) (``exc['points']``; the ratio is assumed monotone between
    adjacent matched poles: for a Gaussian source its log is linear in Re(omega^2)).  {"range": [lo, hi], "bracket":
    the adjacent [Re(omega^2), ratio] points, "re_omega2"} or {"range": None, "reason"}: no matched object pole, fewer
    than two (the frequency dependence is not measured), or the pole outside the matched Re(omega^2) span (the ratio
    there is not bracketed by any measurement).  The full min..max over all matched poles is never applied to an
    arbitrary frequency, and the ratios are never collapsed to their median."""
    if exc is None or amplitude is None:
        return {"range": None, "reason": "no matched object pole: excitation ratio not measured"}
    pts = [p for p in exc.get("points") or [] if math.isfinite(p[0]) and math.isfinite(p[1]) and p[1] > 0]
    if len(pts) < 2:
        return {"range": None, "reason": (f"{len(pts)} matched object pole{'s' if len(pts) != 1 else ''} with a "
                                          "measured excitation ratio: its frequency dependence is not measured")}
    x = _re_w2(omega)
    xs = [p[0] for p in pts]
    if not min(xs) <= x <= max(xs):
        return {"range": None, "re_omega2": x,
                "reason": (f"the excitation ratio varies with frequency; Re(omega^2) = {x:.4g} lies outside the matched "
                           f"object poles' span [{min(xs):.4g}, {max(xs):.4g}]: the ratio there is not bracketed")}
    left, right = max(v for v in xs if v <= x), min(v for v in xs if v >= x)
    br = [p for p in pts if p[0] in (left, right)]
    rlo, rhi = min(p[1] for p in br), max(p[1] for p in br)
    a = float(amplitude)
    return {"range": [a / rhi, a / rlo] if invert else [a * rlo, a * rhi], "re_omega2": x,
            "bracket": [[p[0], p[1]] for p in br]}


def _centre(expected: dict):
    """The geometric centre of the expected amplitude range (descriptive; decisions use the range), None without one."""
    rng = (expected or {}).get("range")
    return None if rng is None else math.sqrt(rng[0] * rng[1])


def _limit(expected: dict, rec: dict, prefix: str, which: str = "") -> dict:
    """<prefix>_BELOW<which>_LIMIT / _ABOVE<which>_LIMIT / _UNCALIBRATED from the expected amplitude range
    ``expected['range']`` = [lo, hi] (``_expected_range``) and the injection bracket of ``rec`` (``_recovery``):
    ABOVE when lo >= A_thr (recovered at every phase at every tested amplitude from A_thr up); BELOW when hi <= A_none
    (recovered at no phase at A_none and at every smaller tested amplitude); anything else UNCALIBRATED: no expected
    range, no bracket, or a range reaching (A_none, A_thr), where recovery depends on the unknown phase or was not
    tested (an amplitude between A_first_failed and A_thr was never tried).  A bracket on an incomplete (REFINEMENT_ONLY)
    floor makes recovery too easy, so BELOW stays usable there and ABOVE does not (``limit_usable``).  A_thr without a
    failed amplitude below it (not bracketed) still supports ABOVE; a missing A_none (not tested, or some phase recovered
    at the smallest tested amplitude) never supports BELOW."""
    unc = lambda why: {"state": f"{prefix}_UNCALIBRATED", "limit_usable": False, "reason": why}
    rng = (expected or {}).get("range")
    if rng is None:
        return unc((expected or {}).get("reason") or "no expected amplitude range")
    thr, none = rec.get("A_thr_over_A_ref"), rec.get("A_none_over_A_ref")
    if thr is None and none is None:
        return unc(f"no recovery bracket ({rec.get('state')})")
    lo, hi = rng
    if thr is not None and lo >= thr:
        return {"state": f"{prefix}_ABOVE{which}_LIMIT", "limit_usable": rec.get("floor_state") == evidence.COMPLETE}
    if none is not None and hi <= none:
        return {"state": f"{prefix}_BELOW{which}_LIMIT", "limit_usable": True}
    bounds = (f"recovered at every phase from A_thr = {thr:.3g}" if thr is not None else "no A_thr") + "; " + (
        f"at no phase at or below A_none = {none:.3g}" if none is not None else
        "no tested amplitude below which nothing is recovered (A_none not established)")
    return unc(f"the expected amplitude range [{lo:.3g}, {hi:.3g}] reaches amplitudes at which an injected pole at this "
               f"frequency is recovered at some phases only, or which were not tested ({bounds})")


BENIGN_WARNING = ("NOT_RAISED", "CLEARED")   # warning outcomes that persist when the floor is raised


def _finding_usable(value, floor_state, window: bool) -> bool:
    """Window resolved flag or warning state: usable on a COMPLETE floor; on a REFINEMENT_ONLY floor only a negative
    finding (resolved False; warning NOT_RAISED or CLEARED), because the missing control term can only raise the
    floor; never under UNQUANTIFIED, NOT_RUN or an unknown value (None).  NOT_APPLICABLE needs no floor."""
    if value is None or value == "NOT_RUN":
        return False
    if value == "NOT_APPLICABLE" or floor_state == evidence.COMPLETE:
        return True
    if floor_state != evidence.REFINEMENT_ONLY:
        return False
    return value is False if window else value in BENIGN_WARNING


def _evidence_pair(values: list, floors: list, window: bool) -> dict:
    usable = [_finding_usable(v, f, window) for v, f in zip(values, floors)]
    known = all(v is not None and v != "NOT_RUN" for v in values)
    differ = values[0] != values[1]
    return {"usable": usable,
            "comparison": ("DIFFERENT" if differ else "SAME") if all(usable) else "NOT_COMPARABLE",
            "flipped_on_incomplete_floor": bool(known and differ and any(f != evidence.COMPLETE for f in floors))}


def _windows_and_warnings(e0_sig: dict, c_sig: dict) -> dict:
    """Each window's [E0, control] state, resolved flag, e_rms and snr_num, and the PRE_ONSET and BH_DEFICIT states
    with their floor states; ``comparison`` is SAME / DIFFERENT only when both findings are usable."""
    out = {"windows": {}, "warnings": {}}
    w0, wc = e0_sig.get("windows", {}), c_sig.get("windows", {})
    for name in [n for n in rules.WINDOWS if n in w0 and n in wc]:
        a, b = w0[name], wc[name]
        row = {k: [a.get(k), b.get(k)] for k in ("state", "resolved", "e_rms", "snr_num")}
        row.update(_evidence_pair(row["resolved"], row["state"], window=True))
        out["windows"][name] = row
    for name in ("PRE_ONSET", "BH_DEFICIT_L", "BH_DEFICIT_L1", "BH_DEFICIT_L2"):
        a, b = e0_sig.get("warnings", {}).get(name), c_sig.get("warnings", {}).get(name)
        if a is None and b is None:
            continue
        if a is None or b is None:
            out["warnings"][name] = {"state": [None if a is None else a.get("state"), None if b is None else b.get("state")],
                                     "comparison": "NOT_COMPARABLE", "reason": "warning missing on one side",
                                     "flipped_on_incomplete_floor": False}
            continue
        fl = lambda x: x.get("floor_state") if name == "PRE_ONSET" else (x.get("floor") or {}).get("state")
        row = {"state": [a.get("state"), b.get("state")], "floor_state": [fl(a), fl(b)]}
        row.update(_evidence_pair(row["state"], row["floor_state"], window=False))
        out["warnings"][name] = row
    out["flips_on_incomplete_floor"] = sorted(
        [f"window {k} resolved" for k, v in out["windows"].items() if v["flipped_on_incomplete_floor"]] +
        [f"warning {k}" for k, v in out["warnings"].items() if v["flipped_on_incomplete_floor"]])
    out["not_comparable"] = sorted([f"window {k}" for k, v in out["windows"].items() if v["comparison"] == "NOT_COMPARABLE"]
                                   + [f"warning {k}" for k, v in out["warnings"].items()
                                      if v["comparison"] == "NOT_COMPARABLE"])
    return out


def _amplitude_ratio(e0_sig: dict, c_sig: dict, key: str) -> dict:
    """control / E0 of one amplitude measure: a descriptive record (it decides nothing) with its relative uncertainty
    from estimates only: each side's CONVERGED refinement estimate + controls + interpolation (the measure's own terms,
    measures.per_level), linear, first order; None when a term is unknown (controls or interpolation not assessed, an
    unquantified ladder) or a side's ladder is NON_ASYMPTOTIC (no estimate: its sigma_num, a descriptive level spread,
    stays in ``sides`` with its sigma_kind, and the ratio on each refinement level is given as ``value_levels``).  The
    refinement-only lower bound is likewise formed from CONVERGED estimates only."""
    side, lads = {}, []
    for name, s in zip(SIDES, (e0_sig, c_sig)):
        a, ctl = s["amplitudes"][key], s["amplitudes"].get("controls") or {}
        if "controls_state" in a:          # per-measure terms (measures.per_level): controls and interpolation
            c = a.get("sigma_controls") if a.get("controls_state") == evidence.ASSESSED else None
            ip = a.get("sigma_interp") if a.get("interp_state") == evidence.ASSESSED else None
        else:                              # a record without per-measure terms: no interpolation term (unknown)
            c = (ctl.get("sum_abs") or {}).get(key) if ctl.get("state") == evidence.ASSESSED else None
            ip = None
        est = evidence.decision_sigma(a)
        side[name] = {"value": a.get("value"), "sigma_num": a.get("sigma_num"), "sigma_controls": c,
                      "sigma_interp": ip, "state": a.get("state"), "p_obs": a.get("p_obs"),
                      "sigma_kind": evidence.SIGMA_KIND.get(a.get("state")), "sigma": evidence.combine(est, c, ip),
                      "refinement_estimate": est}
        lads.append(a)
    v0, v1 = side["e0"]["value"], side["control"]["value"]
    ok = all(_finite_positive(v) for v in (v0, v1))
    rel = (None if not ok or side["e0"]["sigma"] is None or side["control"]["sigma"] is None else
           side["e0"]["sigma"] / v0 + side["control"]["sigma"] / v1)
    num = [x["refinement_estimate"] for x in side.values()]
    miss = lambda x, k: (f" ({x['state']}: a descriptive spread, not an estimate)"
                         if k == "sigma_num" and x["state"] == evidence.NON_ASYMPTOTIC else "")
    mode = evidence.refinement_mode(*lads)
    out = {"value": v1 / v0 if ok else None, "relative_uncertainty": rel, "sides": side, "refinement_mode": mode,
           "missing": [f"{n}.{k}" + miss(x, k) for n, x in side.items()
                       for k, v in (("sigma_num", x["refinement_estimate"]), ("sigma_controls", x["sigma_controls"]),
                                    ("sigma_interp", x["sigma_interp"])) if evidence.combine(v) is None],
           "descriptive": any(x["state"] != evidence.CONVERGED for x in side.values())}
    lv0, lv1 = evidence.ladder_levels(lads[0]), evidence.ladder_levels(lads[1])
    if mode == evidence.LEVELS and lv0 is not None and lv1 is not None and all(_finite_positive(x) for x in lv0):
        out["value_levels"] = [y / x for x, y in zip(lv0, lv1)]
    if rel is None and ok and None not in num:
        out["relative_uncertainty_lower_bound"] = num[0] / v0 + num[1] / v1
        out["lower_bound_basis"] = "refinement terms only (a controls term is unknown): a lower bound, not an uncertainty"
    return out


def compare(e0_sig: dict, c_sig: dict, c_rec=None, a_ref: float = None, e0_rec=None) -> dict:
    """Compare a control analysis with the E0 analysis of the same point (see the module doc).  ``c_rec`` (the
    control record) and ``e0_rec`` (the E0 record) enable the injection thresholds of NOT_SEEN and NEW object
    components; ``a_ref`` only sets the injection scale in c_rec (thresholds are in c_rec's own A_ref)."""
    model = e0_sig["model"]
    out = {"class_e0": e0_sig["class"]["label"], "class_control": c_sig["class"]["label"], "poles": [],
           "new_in_control": []}
    e0c = list(e0_sig["ringing"].get("stable_components", []))
    ctc = list(c_sig["ringing"].get("stable_components", []))
    pairs, unmatched = match(e0c, ctc)
    rows = {}
    for i, j in pairs.items():
        rows[i] = {"e0": e0c[i]["omega"], "category": category(e0c[i], model),
                   "e0_amplitude": e0c[i]["amplitude_at_start_over_A_ref"], **_compare_pair(e0c[i], ctc[j]),
                   "control_category": category(ctc[j], model)}
    exc = _excitation(rows, e0c)
    # an unmatched E0 object pole with an unmatched control object component inside the wider window: MOVED
    un_e0 = [i for i in range(len(e0c)) if i not in pairs and category(e0c[i], model) == "object_pole"]
    un_ct = [j for j in sorted(unmatched) if category(ctc[j], model) == "object_pole"]
    mv, _ = match([e0c[i] for i in un_e0], [ctc[j] for j in un_ct], rules.CONTROL_MOVED_REL)
    moved = {}
    for a, b in mv.items():
        i, j = un_e0[a], un_ct[b]
        p = _compare_pair(e0c[i], ctc[j])
        rows[i] = {"e0": e0c[i]["omega"], "category": "object_pole", "e0_amplitude": e0c[i]["amplitude_at_start_over_A_ref"],
                   **p, "comparison_state": p["state"], "state": "MOVED", "control_category": "object_pole",
                   "relative_re_shift": p["difference"][0] / e0c[i]["omega"][0],
                   "window": {"MP_STABLE_REL": rules.MP_STABLE_REL, "CONTROL_MOVED_REL": rules.CONTROL_MOVED_REL}}
        moved[i] = j
        unmatched.discard(j)
    linked = {**pairs, **moved}
    partner_of_ct = {j: e0c[i]["omega"] for i, j in linked.items()}
    partner_of_e0 = {i: ctc[j]["omega"] for i, j in linked.items()}
    for i, c in enumerate(e0c):
        if i in rows:
            out["poles"].append(rows[i])
            continue
        w = complex(*c["omega"])
        row = {"e0": c["omega"], "category": category(c, model), "e0_amplitude": c["amplitude_at_start_over_A_ref"],
               "control": None, "state": "NOT_SEEN", "nearest_control": _nearest(w, ctc, model, partner_of_ct)}
        row["abs_d_omega"] = None if row["nearest_control"] is None else row["nearest_control"]["abs_d_omega"]
        if c_rec is not None and row["category"] == "object_pole":
            rec = _recovery(c_rec, w, a_ref)
            ex = _expected_range(c["amplitude_at_start_over_A_ref"], exc, c["omega"])
            row.update(control_recovery=rec, excitation_ratio=exc, expected_control_amplitude=_centre(ex),
                       expected_control_amplitude_range=ex["range"], expected_amplitude_basis=ex,
                       **_limit(ex, rec, "NOT_SEEN"))
        out["poles"].append(row)
    for j in sorted(unmatched):
        b = ctc[j]
        w = complex(*b["omega"])
        row = {"control": b["omega"], "category": category(b, model), "amplitude": b["amplitude_at_start_over_A_ref"],
               "state": "NEW", "nearest_e0": _nearest(w, e0c, model, partner_of_e0)}
        if e0_rec is not None and row["category"] == "object_pole":
            rec = _recovery(e0_rec, w)
            ex = _expected_range(row["amplitude"], exc, b["omega"], invert=True)
            row.update(e0_recovery=rec, excitation_ratio=exc, expected_e0_amplitude=_centre(ex),
                       expected_e0_amplitude_range=ex["range"], expected_amplitude_basis=ex,
                       **_limit(ex, rec, "NEW", "_E0"))
        out["new_in_control"].append(row)
    a0, ac = e0_sig["amplitudes"], c_sig["amplitudes"]
    out["amplitude_ratios"] = {k: _amplitude_ratio(e0_sig, c_sig, k) for k in ("A_res_L", "A_res_PR")}
    out["A_res_L_ratio"] = ac["A_res_L"]["value"] / a0["A_res_L"]["value"]
    out["A_res_PR_ratio"] = ac["A_res_PR"]["value"] / a0["A_res_PR"]["value"]
    out["E_res_L_ratio"] = ac["E_res_frac_L"]["value"] / a0["E_res_frac_L"]["value"]
    out["A_ref_ratio"] = ac["A_ref"]["value"] / a0["A_ref"]["value"]
    on0, onc = e0_sig["onset"]["measured"]["0.001"]["value"], c_sig["onset"]["measured"]["0.001"]["value"]
    out["onset_1e-3_shift"] = None if (on0 is None or onc is None) else onc - on0
    out.update(_windows_and_warnings(e0_sig, c_sig))
    p0, pc = e0_sig["pulses"]["pulses"], c_sig["pulses"]["pulses"]
    out["packets"] = {"e0": [p["t"] for p in p0], "control": [p["t"] for p in pc],
                      "search_state": [e0_sig["pulses"].get("search_state"), c_sig["pulses"].get("search_state")]}
    if model == "QH" and p0 and pc:
        # descriptive record (decides nothing): the shift's sigma_num sums CONVERGED estimates only; a NON_ASYMPTOTIC
        # arrival ladder has none (None), and the shift on each refinement level is recorded instead
        t0, tc = p0[0].get("t_levels") or {}, pc[0].get("t_levels") or {}
        mode = evidence.refinement_mode(t0, tc)
        l0, lc = evidence.ladder_levels(t0), evidence.ladder_levels(tc)
        out["qh_first_packet"] = {
            "shift": pc[0]["t"] - p0[0]["t"],
            "shift_sigma_num": evidence.combine(evidence.decision_sigma(t0), evidence.decision_sigma(tc)),
            "shift_refinement_mode": mode, "t_levels_state": [t0.get("state"), tc.get("state")],
            "shift_levels": ([y - x for x, y in zip(l0, lc)] if mode == evidence.LEVELS and None not in (l0, lc)
                             else None),
            "timing_method_spread": abs((pc[0]["t_crest"] - p0[0]["t_crest"]) - (pc[0]["t"] - p0[0]["t"])),
            "amplitude_ratio": pc[0]["amplitude_over_A_ref"] / p0[0]["amplitude_over_A_ref"],
            "tau_corr": [e0_sig["delays"]["tau_corr"]["tau_corr_at_omega_c"],
                         c_sig["delays"]["tau_corr"]["tau_corr_at_omega_c"]],
            "omega_c": [e0_sig["delays"]["tau_corr"]["omega_c"], c_sig["delays"]["tau_corr"]["omega_c"]]}
    if model == "BS":
        out["bs"] = {"f_0": [e0_sig["warnings"]["BH_DEFICIT_L"].get("f_0"), c_sig["warnings"]["BH_DEFICIT_L"].get("f_0")],
                     "deficit_state": [e0_sig["warnings"]["BH_DEFICIT_L"]["state"],
                                       c_sig["warnings"]["BH_DEFICIT_L"]["state"]],
                     "prompt_peak": [a0["A_res_PR"]["value"], ac["A_res_PR"]["value"]]}
    ob = [p for p in out["poles"] if p["category"] == "object_pole"]
    states = [p["state"] for p in ob]
    out["object_poles"] = {"n": len(ob), "unchanged": states.count("UNCHANGED"), "changed": states.count("CHANGED"),
                           "unquantified": states.count("UNQUANTIFIED"),
                           "level_dependent": states.count(evidence.LEVEL_DEPENDENT),
                           "moved": [p for p in ob if p["state"] == "MOVED"],
                           "not_seen": [p for p in ob if p["state"].startswith("NOT_SEEN")],
                           "new": [p for p in out["new_in_control"] if p["category"] == "object_pole"],
                           "excitation_ratio": exc}
    return out


def extractions(s: dict) -> dict:
    """The ringing extractions of an analysis as run (re-audit I4-F5): status, window, floor state and the window_end
    block (why the fit window ends: HARD_END, BELOW_THRESHOLD, or FLOOR_UNKNOWN_SAMPLE where the floor becomes
    unknown) of the residual, the ECO total and the BH reference, and the windows of the injection calibrations
    (the BH mode in the total; the BS test poles)."""
    r = s.get("ringing") or {}
    b = r.get("bh_ringing") or {}
    et, bx = b.get("eco_total") or {}, b.get("bh_reference_extraction") or {}
    keep = lambda d: {k: d.get(k) for k in ("status", "window", "floor_state", "window_end")}
    return {"res": keep(r), "eco_total": keep(et), "bh_reference": keep(bx),
            "recoverability_windows": {"eco_total_bh_mode": (et.get("recoverability") or {}).get("window"),
                                       "bs_test_poles": [(x or {}).get("window") for x in
                                                         r.get("bs_recoverability") or []]}}


def run(lib, sig: dict, sig_sha256: str, write: bool = True, strict: bool = True) -> dict:
    """Analyse every control record and compare it with the current E0 analysis ``sig`` (the signatures.json whose
    file hash is ``sig_sha256``; it must come from the current rules, version and code, see rootcheck.computed_from)."""
    from . import signatures
    out = {"note": __doc__.strip().splitlines()[0], "points": B0, "experiments": EXPERIMENTS,
           "experiment_changes": EXPERIMENT_CHANGES, "computed_from": computed_from(sig_sha256, sig, strict),
           "runs": {}, "rows": {}}
    for model, eid in B0.items():
        e0 = lib.entries[eid]
        for tag in EXPERIMENTS:
            rec = load_control(tag, model, e0)
            s = json.loads(json.dumps(signatures.analyse_entry(rec), default=signatures._f))
            cs = rec.controls_override
            # the control-only archives behind the record's own controls term are raw inputs too (re-audit I5-1)
            out["runs"][f"{model}@{tag}"] = rec.provenance | {
                "checks": rec.checks, "controls_provenance": {"state": cs.state, "reason": cs.reason, **cs.provenance}}
            out["rows"][f"{model}@{tag}"] = {"experiment": rec.provenance["experiment"],
                                             "retarded_shift_M": rec.provenance["retarded_time_shift_M"],
                                             "control_floor_L": s["windows"]["L"], "extractions": extractions(s),
                                             **compare(sig["entries"][eid], s, rec, e0_rec=e0)}
    if write:
        target = paths.assert_writable(paths.RESULTS / "controls.json")
        target.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf8")
    return out
