"""Numerical-error terms other than refinement: library controls and common-grid interpolation.

Controls.  The response library's systematic controls (time step, domains, BS background settings, QH
Fourier/scattering settings; ``plan.json["controls"]``) were re-run with the library's own block runner into
``signatures/runs/E0-B0..B3`` (production levels and controls, same plans as the library).  For a control
c with base job b and variant job v, its difference waveform is v.field - b.field on the entry's common grid,
mapped onto the residual observable: + for an ECO control, - for a BH-reference control, the stored-correction
field for QH.  These are *actual* control-difference waveforms; they replace the library's window L2 norms
wherever they exist.  They are used only if the re-run block reproduces the exported entry: every level of the
point's production sequence (and, for QH, of its stored correction) and of the block's BH-reference sequence must
match the exported native array on the same time grid to CONTROLS_REPRODUCTION_REL (``_reproduction``); a missing,
differently shaped or differing level (a stale block, or one run with other settings) makes the set NOT_ASSESSED.
Where they do not exist, the control term is NOT_ASSESSED (never zero).  Every control the
plan lists is accounted for (loaded, skipped by design, or missing; a missing one makes the set NOT_ASSESSED), a
difference keeps NaN where a record does not reach a sample (never zero-filled), and a signal on which no loaded
control acts has no control term (``ControlSet.acting_on``).  The QH BH stage is the block's BH sequence (bitwise, per
the adapter): the block's own BH controls act on it and are loaded as *member* controls (``member_waves``, verified
on the stage), which do not act on the residual observable (the stored correction is a separate field).

Interpolation.  The common grid t_k = 0.07 k is a cubic-spline resampling of the native samples.  Its error is
estimated Richardson-style from the same spline built on every other native sample: the spline error scales as
h^4, so |S_h - S_2h| / 15 estimates the error of S_h.  This is an estimate, not a bound.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
from scipy.interpolate import CubicSpline

from . import paths, rules

LEVEL_NAMES = ("coarse", "medium", "fine")
BLOCK_ROOT = {"B0": "E0-B0", "B1": "E0-B1", "B2": "E0-B2", "B3": "E0-B3"}
ECO_PREFIX = {"GS": ("GS_",), "WH": ("WH_",), "BS": ("BS_",), "QH": ()}
BH_PREFIX = {"GS": ("BHGS_",), "WH": ("BH_",), "BS": ("BH_",), "QH": ()}
BH_SEQUENCE = {"GS": "BHGS", "WH": "BH", "BS": "BH", "QH": "BH"}   # block sequence of the BH reference (QH: the stage,
                                                                 # bitwise the block BH sequence per the adapter)


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def interp_error(t_native: np.ndarray, y_native: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Pointwise estimate of the cubic-spline resampling error of y onto t (|S_h - S_2h| / 15)."""
    s1 = CubicSpline(t_native, y_native, extrapolate=False)(t)
    s2 = CubicSpline(t_native[::2], y_native[::2], extrapolate=False)(t)
    e = np.abs(s1 - s2) / 15.0
    e[~np.isfinite(e)] = np.nan
    return e


def _lib():
    lib = str(paths.LIBRARY_ROOT)
    if lib not in sys.path:
        sys.path.insert(0, lib)
    from eco_library import offfiducial as off   # noqa: E402 (read-only use of the library's job loader)
    return off


@dataclass
class ControlWave:
    name: str
    member: str              # "eco", "bh" or "correction"
    sign: float              # contribution to the residual observable
    base: str
    variant: str
    factor: str
    diff: np.ndarray         # variant - base of the member field, on the entry's common grid
    inputs: Dict[str, str] = field(default_factory=dict)   # job label -> archive sha256

    @property
    def residual_diff(self) -> np.ndarray:
        return self.sign * self.diff

    @property
    def level(self) -> int:
        """Resolution level index of the control's base record (the control difference is taken there)."""
        b = self.base
        if b.endswith("_fine"):
            return 2
        if b.endswith("_medium") or b.startswith("BS_PROFILE"):
            return 1
        if b.endswith("_coarse"):
            return 0
        return 2


@dataclass
class ControlSet:
    state: str               # ASSESSED or NOT_ASSESSED
    reason: str
    waves: List[ControlWave] = field(default_factory=list)
    reproduction: Dict[str, Optional[float]] = field(default_factory=dict)   # rerun production vs export, max rel. diff
                                                                             # per "<role>_<level>" (None: not comparable)
    provenance: Dict[str, str] = field(default_factory=dict)
    skipped: Dict[str, str] = field(default_factory=dict)    # listed controls not used by design, with the reason
    missing: Dict[str, str] = field(default_factory=dict)    # listed controls not loaded (the set is NOT_ASSESSED)
    member_waves: List[ControlWave] = field(default_factory=list)  # member-only controls (QH BH stage): not residual
    member_note: str = ""                                    # why member-only controls are absent, if they are
    reproduction_failures: Dict[str, str] = field(default_factory=dict)   # "<role>_<level>" -> why it does not
                                                                          # reproduce the export (set NOT_ASSESSED)
    reproduction_tolerance: Optional[float] = None           # CONTROLS_REPRODUCTION_REL when the check ran

    def acting_on(self, signal: str) -> tuple:
        """(arrays, reason): the control-difference waveforms acting on ``signal`` ("res" the residual observable,
        "eco"/"bh" a member total), or ([], why) when none does.  The non-QH residual needs controls of both members
        (a member without one is unassessed, not a zero term); the QH residual is the stored correction."""
        if self.state != "ASSESSED":
            return [], self.reason
        if signal == "res":
            corr = [w.residual_diff for w in self.waves if w.member == "correction"]
            if corr:
                return corr, ""
            lack = [m for m in ("eco", "bh") if not any(w.member == m for w in self.waves)]
            if lack:
                return [], f"no control acts on the {' and '.join(lack)} member of the residual"
            return [w.residual_diff for w in self.waves], ""
        ws = [w.diff for w in self.waves + self.member_waves if w.member == signal]
        return (ws, "") if ws else ([], f"no control acts on {signal}" + (f" ({self.member_note})"
                                                                          if self.member_note else ""))

    def residual_sum_abs(self) -> Optional[np.ndarray]:
        """Pointwise sum of |control differences| of the residual (conservative combination); None when no control
        acts on it (NaN where a control does not reach a sample)."""
        arrs, _ = self.acting_on("res")
        return np.sum([np.abs(a) for a in arrs], axis=0) if arrs else None

    def member_sum_abs(self, member: str) -> Optional[np.ndarray]:
        """As ``residual_sum_abs`` for a member total; None (never an empty zero) when no control acts on it."""
        arrs, _ = self.acting_on(member)
        return np.sum([np.abs(a) for a in arrs], axis=0) if arrs else None


def _true(v) -> bool:
    return v is True or (isinstance(v, np.bool_) and bool(v))


def failed_checks(checks) -> list:
    """Names of the record checks that did not pass.  A check passes only as True or as a dict with passed True
    (False, None, a missing key or another value fails); an empty or missing check set fails as a whole."""
    if not isinstance(checks, dict) or not checks:
        return ["<no checks recorded>"]
    return [k for k, v in checks.items() if not (_true(v) or (isinstance(v, dict) and _true(v.get("passed"))))]


def finite_positive(x) -> bool:
    return (isinstance(x, (int, float, np.floating, np.integer)) and not isinstance(x, (bool, np.bool_))
            and math.isfinite(x) and x > 0)


class JobRejected(ValueError):
    """A record of a re-run root that exists but fails validation: it is never loaded (a control it would serve is
    missing, a reproduction it would serve fails)."""


def job_experiment(job: dict):
    """The experiment a plan job runs: its spec's, its request's, or (a QH spectral control) its base request's."""
    if "spec" in job:
        return (job.get("spec") or {}).get("experiment")
    req = job.get("request") or {}
    return req.get("experiment") if "experiment" in req else (req.get("base_request") or {}).get("experiment")


def archive_file(plan: dict, label: str) -> str:
    """Path, under its root, of the archive of one plan job (records/<identity>.h5)."""
    return f"records/{plan['jobs'][label]['identity']}.h5"


def _payload(off, root, plan, label):
    """(payload, archive sha256) of one job of a re-run root, validated as strictly as a production job
    (controls._validated; re-audit I5-4): the job's experiment is the plan's (a QH spectral control: its base
    request's), every record check passed (``failed_checks``: an empty set fails), solver status OK, produced under
    this plan (producer plan digest), finite positive measured dx and dt.  FileNotFoundError: not run; JobRejected:
    run but not usable."""
    job = plan["jobs"][label]
    where = f"{root.name}/{label}"
    if job_experiment(job) != plan["experiment"]:
        raise JobRejected(f"{where}: the job's experiment differs from the plan's")
    p = off.load_job(root, job, None, mode="historical")
    failed = failed_checks(p.get("checks"))
    if failed:
        raise JobRejected(f"{where}: failed record checks {failed}")
    meta = p.get("metadata") or {}
    if meta.get("solver_status") != "OK":
        raise JobRejected(f"{where}: solver status {meta.get('solver_status')!r}")
    if (p.get("provenance") or {}).get("plan_sha256") != off.plan_sha256(plan):
        raise JobRejected(f"{where}: produced under another plan (producer plan digest)")
    if not (finite_positive(meta.get("actual_dx")) and finite_positive(meta.get("dt"))):
        raise JobRejected(f"{where}: measured dx or dt missing from the record metadata")
    arc = root / archive_file(plan, label)
    return p, (sha256_file(arc) if arc.exists() else None)


def _series(p, fld, shift: float = 0.0):
    """(t - shift, y) of one field of a record: ``shift`` maps a control experiment's native time to its retarded
    analysis time (controls.load_control; 0 for E0)."""
    t = np.asarray(p["t"], float) - shift
    if fld == "correction":
        return t, np.asarray(p["result"]["response"]["correction"])
    return t, np.asarray(p["psi"])


def _compare(p, nat, fld: str, shift: float = 0.0) -> tuple:
    """(max relative difference or None, failure or ""): one field of a re-run record against its exported native
    array.  It reproduces the export only if the export exists, the time grids and shapes agree, and
    max|y_rerun - y_export| <= CONTROLS_REPRODUCTION_REL x max|y_export| (non-finite data never pass)."""
    tol = rules.CONTROLS_REPRODUCTION_REL
    if nat is None:
        return None, "no exported native array to compare with"
    t, y = (np.asarray(a, float) for a in _series(p, fld, shift))
    tn, yn = np.asarray(nat["t"], float), np.asarray(nat["psi"], float)
    if y.shape != yn.shape or t.shape != tn.shape:
        return None, f"shape {y.shape} differs from the exported {yn.shape}"
    if not y.size:
        return None, "empty record: nothing to compare"
    if not np.max(np.abs(t - tn)) <= tol * np.max(np.abs(tn)):
        return None, "time grid differs from the exported one"
    scale = float(np.max(np.abs(yn)))
    d = float(np.max(np.abs(y - yn))) / scale if scale > 0 else (0.0 if np.array_equal(y, yn) else math.inf)
    if not d <= tol:
        return (d if math.isfinite(d) else None), f"max relative difference {d:.2e} > {tol:g}"
    return d, ""


def _reproduction(off, root, plan, entry, point, shift: float = 0.0) -> tuple:
    """(rep, failures, inputs): does the re-run block reproduce the exported entry?  Every level of the point's
    production sequence against the exported ECO levels (for QH the record and its stored correction) and every level
    of the block's BH-reference sequence (the entry's declared reference, else BH_SEQUENCE; QH: the stage) against the
    exported BH levels, each by ``_compare``.  Every comparison is recorded in ``rep`` ("<role>_<level>": max relative
    difference, None when not comparable); a level not run, absent from the export, of another shape or time grid, or
    differing by more than CONTROLS_REPRODUCTION_REL is a failure (its controls would describe another computation)."""
    rep, bad, inputs = {}, {}, {}
    nat = getattr(entry, "native", None) or {}
    declared = (getattr(entry, "bh_reference", None) or {}).get("library_reference")
    bh_seq = declared if declared in plan["sequences"] else BH_SEQUENCE.get(entry.model)
    for role, seq in (("eco", point["sequence"]), ("bh", bh_seq)):
        labels = list((plan["sequences"].get(seq) or {}).get("labels") or [])
        if len(labels) != 3:
            rep[role], bad[role] = None, f"the block has no three-level sequence {seq!r}"
            continue
        fields = (("psi", role),) + ((("correction", "correction"),) if role == "eco" and entry.model == "QH" else ())
        for lv, lab in zip(LEVEL_NAMES, labels):
            try:
                p, h = _payload(off, root, plan, lab)
            except (FileNotFoundError, JobRejected) as ex:
                why = f"{lab} not run ({ex})" if isinstance(ex, FileNotFoundError) else f"{lab} rejected ({ex})"
                for _, key in fields:
                    rep[f"{key}_{lv}"], bad[f"{key}_{lv}"] = None, why
                continue
            inputs[lab] = h
            for fld, key in fields:
                d, why = _compare(p, nat.get(f"{key}_{lv}"), fld, shift)
                rep[f"{key}_{lv}"] = d
                if why:
                    bad[f"{key}_{lv}"] = f"{lab}: {why}"
    return rep, bad, inputs


def _stage_controls(off, root, plan, entry, span, shift: float = 0.0) -> tuple:
    """(member waves, note): the controls of the block's BH sequence (every psi-field control whose base job is in it)
    acting on a QH entry's BH stage, sign 0 (they do not act on the stored correction).  All or none: each base record
    must reproduce the entry's stage at its level (``_compare``, CONTROLS_REPRODUCTION_REL) and each difference must
    cover F; otherwise none is loaded and the note says why (the stage's control term stays NOT_ASSESSED)."""
    labels = list((plan["sequences"].get("BH") or {}).get("labels") or [])
    names = sorted(n for n, c in plan["controls"].items() if c.get("field") == "psi" and c.get("base") in labels)
    if not names:
        return [], "no control of the block's BH sequence in the plan"
    out = []
    for name in names:
        c = plan["controls"][name]
        lv = LEVEL_NAMES[labels.index(c["base"])] if len(labels) == 3 else None
        nat = (getattr(entry, "native", None) or {}).get(f"bh_{lv}") if lv else None
        try:
            pb, hb = _payload(off, root, plan, c["base"])
            pv, hv = _payload(off, root, plan, c["variant"])
        except FileNotFoundError as ex:
            return [], f"{name} not run ({ex})"
        except JobRejected as ex:
            return [], f"{name} rejected ({ex})"
        tb, yb = _series(pb, "psi", shift)
        _, why = _compare(pb, nat, "psi", shift)
        if why:
            return [], f"{name}: its base record does not reproduce the entry's BH stage ({why})"
        tv, yv = _series(pv, "psi", shift)
        diff = CubicSpline(tv, yv, extrapolate=False)(entry.t) - CubicSpline(tb, yb, extrapolate=False)(entry.t)
        if not np.all(np.isfinite(diff[span])):
            return [], f"{name}: base/variant records do not cover F"
        out.append(ControlWave(name, "bh", 0.0, c["base"], c["variant"], c["factor"], diff,
                               {c["base"]: hb, c["variant"]: hv}))
    return out, ""


def load_controls(entry, root: Optional[Path] = None, shift: float = 0.0, experiment: Optional[dict] = None) -> ControlSet:
    """Actual control-difference waveforms of an E0 entry from its re-run block root (or NOT_ASSESSED).

    Every control the plan lists for the point is loaded, skipped by design (QH psi-field controls: the QH observable
    is the stored correction, whose own *_CORRECTION controls are loaded) or missing: absent from the plan's control
    table, a prefix mapping to no member, a record not run, or base/variant records that do not cover the analysis
    span F.  Any missing control makes the set NOT_ASSESSED (loaded waves kept for inspection, names in ``missing``):
    a listed control never drops out silently.  Differences keep NaN outside a record (never zero-filled).  The block
    must also reproduce the exported entry (``_reproduction``: every production level of the ECO/record, BH-reference
    and QH correction sequences to CONTROLS_REPRODUCTION_REL); otherwise the set is NOT_ASSESSED with the failures in
    ``reproduction_failures`` (waves kept for inspection), and every comparison is in ``reproduction``.

    A control experiment's own root (controls.load_control) passes ``shift`` (its retarded-time shift: every re-run
    series is read at t - shift, the record's analysis time) and ``experiment`` (the plan's experiment as validated
    there; the record's own is in the retarded frame).  A plan without a control list for the point is NOT_ASSESSED."""
    if root is None:
        block = getattr(entry, "block", None)
        if block not in BLOCK_ROOT:
            return ControlSet("NOT_ASSESSED", f"no re-run block root for block {block!r}")
        root = paths.EXTRA_RUNS / BLOCK_ROOT[block]
    if not (root / "plan.json").exists():
        return ControlSet("NOT_ASSESSED", f"no re-run block root {root.name}")
    off = _lib()
    plan_raw = (root / "plan.json").read_bytes()
    plan = json.loads(plan_raw)
    point = plan["points"][entry.model]
    if point["params"] != entry.params:
        raise ValueError(f"{root.name}: block point {point['params']} is not the entry's {entry.params}")
    if plan["experiment"] != (entry.experiment if experiment is None else experiment):
        raise ValueError(f"{root.name}: block experiment differs from the entry's")
    names = point.get("controls")
    if not names or not isinstance(plan.get("controls"), dict):
        return ControlSet("NOT_ASSESSED", f"{root.name}: the plan lists no systematic controls for {entry.model}")
    waves, inputs, skipped, missing = [], {}, {}, {}
    lo, hi = rules.WINDOWS["F"][:2]
    span = (entry.t >= lo) & (entry.t <= hi)
    for name in names:
        c = plan["controls"].get(name)
        if c is None:
            missing[name] = "not in the plan's control table"
            continue
        if entry.model == "QH":
            if c["field"] != "correction":
                skipped[name] = ("psi-field control of the QH record; the observable is the stored correction, "
                                 "whose *_CORRECTION controls are loaded")
                continue
            member, sign = "correction", 1.0
        elif name.startswith(ECO_PREFIX[entry.model]):
            member, sign = "eco", 1.0
        elif name.startswith(BH_PREFIX[entry.model]):
            member, sign = "bh", -1.0
        else:
            missing[name] = "prefix maps to neither the ECO nor the BH member"
            continue
        try:
            pb, hb = _payload(off, root, plan, c["base"])
            pv, hv = _payload(off, root, plan, c["variant"])
        except FileNotFoundError as ex:
            missing[name] = f"not run ({ex})"
            continue
        except JobRejected as ex:
            missing[name] = f"record rejected ({ex})"
            continue
        tb, yb = _series(pb, c["field"], shift)
        tv, yv = _series(pv, c["field"], shift)
        db = CubicSpline(tb, yb, extrapolate=False)(entry.t)
        dv = CubicSpline(tv, yv, extrapolate=False)(entry.t)
        diff = dv - db                     # NaN where a record does not reach the sample: unknown, not zero
        n_bad = int(np.sum(~np.isfinite(diff[span])))
        if n_bad:
            missing[name] = f"base/variant records do not cover [{lo:g}, {hi:g}] ({n_bad} samples)"
            continue
        inputs.update({c["base"]: hb, c["variant"]: hv})
        waves.append(ControlWave(name, member, sign, c["base"], c["variant"], c["factor"], diff,
                                 {c["base"]: hb, c["variant"]: hv}))
    if missing:
        return ControlSet("NOT_ASSESSED", f"{root.name}: listed control(s) not loaded: " +
                          "; ".join(f"{k} ({v})" for k, v in missing.items()), waves, skipped=skipped, missing=missing)
    member, note = _stage_controls(off, root, plan, entry, span, shift) if entry.model == "QH" else ([], "")
    if not waves:
        return ControlSet("NOT_ASSESSED", f"{root.name}: no control applies to {entry.model}", skipped=skipped)
    # the re-run block must reproduce the exported entry (every production level, ECO and BH reference): otherwise its
    # control differences describe another computation and are not this entry's control term
    tol = rules.CONTROLS_REPRODUCTION_REL
    rep, bad, rep_inputs = _reproduction(off, root, plan, entry, point, shift)
    inputs.update(rep_inputs)
    for w in member:
        inputs.update(w.inputs)
    prov = {"root": f"signatures/runs/{root.name}", "plan_sha256": hashlib.sha256(plan_raw).hexdigest(),
            "archives": inputs, "archive_files": {lb: archive_file(plan, lb) for lb in sorted(inputs)},
            **({"retarded_time_shift_M": shift} if shift else {})}
    if bad:
        return ControlSet("NOT_ASSESSED", f"{root.name}: the re-run production does not reproduce the exported entry "
                          f"(tolerance {tol:g}): " + "; ".join(f"{k} ({v})" for k, v in bad.items()), waves, rep, prov,
                          skipped=skipped, member_waves=member, member_note=note, reproduction_failures=bad,
                          reproduction_tolerance=tol)
    return ControlSet("ASSESSED", f"{len(waves)} control-difference waveforms from {root.name}"
                      + (f" ({len(skipped)} listed controls skipped by design)" if skipped else "")
                      + (f"; {len(member)} controls of the block BH sequence on the BH stage (not on the residual)"
                         if member else ""), waves, rep, prov, skipped=skipped, member_waves=member, member_note=note,
                      reproduction_tolerance=tol)


# ------------------------------------------------------------------ cached per-entry accessors
def _cache(entry) -> dict:
    c = getattr(entry, "_numerics_cache", None)
    if c is None:
        c = {}
        entry._numerics_cache = c
    return c


def get_controls(entry) -> ControlSet:
    """The entry's control set: an explicit override (``entry.controls_override``), the block root named by
    ``entry.controls_root``, or the E0 block re-run root; NOT_ASSESSED when none exists."""
    c = _cache(entry)
    if "controls" not in c:
        override = getattr(entry, "controls_override", None)
        if override is not None:
            c["controls"] = override
        else:
            root = getattr(entry, "controls_root", None)
            c["controls"] = load_controls(entry, Path(root) if root else None)
    return c["controls"]


def _signed_interp(entry) -> dict:
    c = _cache(entry)
    if "interp_signed" in c:
        return c["interp_signed"]
    out = {}
    nat = getattr(entry, "native", {}) or {}

    def one(key):
        n = nat.get(key)
        if n is None:
            return None
        s1 = CubicSpline(n["t"], n["psi"], extrapolate=False)(entry.t)
        s2 = CubicSpline(n["t"][::2], n["psi"][::2], extrapolate=False)(entry.t)
        return (s1 - s2) / 15.0          # NaN outside the native samples: unknown there (each window checks coverage)
    out["eco"], out["bh"] = one("eco_fine"), one("bh_fine")
    if entry.residual_source == "STORED_CORRECTION":
        out["res"] = one("correction_fine")
    else:
        out["res"] = None if (out["eco"] is None or out["bh"] is None) else out["eco"] - out["bh"]
    c["interp_signed"] = out
    return out


def get_interp_signed(entry) -> dict:
    """Signed interpolation-error estimates per signal ("res", "eco", "bh"); None where native data are absent, NaN at
    samples the native records do not reach (never zero-filled: a window containing one has no interpolation term)."""
    return _signed_interp(entry)


def get_interp(entry) -> dict:
    """|interpolation-error estimate| per signal; the residual's is |eco| + |bh| (no cancellation)."""
    s = _signed_interp(entry)
    out = {k: (None if v is None else np.abs(v)) for k, v in s.items()}
    if entry.residual_source != "STORED_CORRECTION" and s["eco"] is not None and s["bh"] is not None:
        out["res"] = np.abs(s["eco"]) + np.abs(s["bh"])
    return out
