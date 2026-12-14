"""Inputs: the accepted E0 entries through the checked stage-3 adapter, decomposed into runs (METHOD.md, secs. 1, 7).

A *run* is one numerical computation with three refinement levels, its signed interpolation-error estimate and its
systematic control-difference waveforms.  A *signal* is a signed sum of runs: the ECO total T, the matched BH B and
the residual R.  WH, BS and QH share one BH run (bitwise, verified here and by the adapter); each GS entry has its own
BHGS run.  For QH, T = BH + correction and R = correction (the stored correction is never re-derived by subtracting
near-equal totals).  A run that two signals share is varied in both at once.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

from . import conventions as C


class InputError(RuntimeError):
    pass


@dataclass
class Run:
    rid: str
    levels: Tuple[np.ndarray, np.ndarray, np.ndarray]     # coarse, medium, fine on the common grid (N_SAMPLES)
    order: float                                          # declared convergence order
    interp: Optional[np.ndarray]                          # signed interpolation-error estimate (None: not assessed)
    controls: List[Tuple[str, np.ndarray]] = field(default_factory=list)   # (name, signed variant - base)
    controls_state: str = "NOT_ASSESSED"
    controls_reason: str = ""
    native: Optional[Tuple[np.ndarray, np.ndarray]] = None   # (t, psi) of the fine level's native samples


@dataclass
class Signal:
    sid: str
    entry_id: str
    kind: str                                  # "T", "B" or "R"
    terms: Tuple[Tuple[Run, float], ...]

    @property
    def runs(self) -> List[Run]:
        return [r for r, _ in self.terms]

    def value(self, levels: Optional[Dict[str, int]] = None, perturb: Optional[Dict[str, np.ndarray]] = None
              ) -> np.ndarray:
        """The signal with each run at its level (default fine) plus a perturbation of named runs."""
        levels = levels or {}
        perturb = perturb or {}
        out = np.zeros(self.terms[0][0].levels[2].size)
        for run, c in self.terms:
            x = run.levels[levels.get(run.rid, 2)]
            if run.rid in perturb:
                x = x + perturb[run.rid]
            out = out + c * x
        return out

    def native(self):
        """The fine signal read from its runs' native samples (core.NativeSum: each run its own spline, so a QH total
        stays the BH stage plus the stored correction).  InputError when a run has no native record."""
        from .core import NativeSum
        missing = [r.rid for r, _ in self.terms if r.native is None]
        if missing:
            raise InputError(f"{self.sid}: no native fine record for {', '.join(missing)}")
        return NativeSum([(r.native[0], r.native[1], c) for r, c in self.terms])


def difference_terms(a: Signal, b: Signal) -> Tuple[Tuple[Run, float], ...]:
    """Run terms of a - b with shared runs cancelled exactly (QH - BH = correction at every level)."""
    acc: Dict[str, list] = {}
    for run, c in a.terms:
        acc.setdefault(run.rid, [run, 0.0])[1] += c
    for run, c in b.terms:
        acc.setdefault(run.rid, [run, 0.0])[1] -= c
    return tuple((r, c) for r, c in acc.values() if c != 0.0)


def difference(a: Signal, b: Signal) -> Signal:
    return Signal(f"{a.sid}-{b.sid}", a.entry_id, "D", difference_terms(a, b))


@dataclass
class Entry:
    entry_id: str
    model: str
    value: float
    label: str
    block: str
    T: Signal
    B: Signal
    R: Signal


@dataclass
class Inputs:
    experiment: str                     # "E0", "S3", "S5", "O120"
    entries: Dict[str, Entry]
    runs: Dict[str, Run]
    t: np.ndarray
    excluded: Dict[str, str]
    checks: List[str]
    provenance: dict

    def ordered(self) -> List[Entry]:
        return sorted(self.entries.values(), key=lambda e: (C.MODEL_ORDER.index(e.model), e.value))


def _trim(x, n: int) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if x.size < n:
        raise InputError(f"record has {x.size} samples; {n} are required")
    return np.array(x[:n])


def _levels(arrs, n: int) -> tuple:
    if len(arrs) != 3:
        raise InputError("three refinement levels are required")
    return tuple(_trim(a, n) for a in arrs)


def _controls_for(cs, member: str, n: int) -> Tuple[List[Tuple[str, np.ndarray]], str, str]:
    if cs is None or cs.state != "ASSESSED":
        return [], "NOT_ASSESSED", (cs.reason if cs is not None else "no control set")
    waves = [w for w in list(cs.waves) + list(cs.member_waves) if w.member == member]
    if not waves:
        return [], "NOT_ASSESSED", f"no control acts on the {member} member"
    return [(w.name, _trim(w.diff, n)) for w in waves], "ASSESSED", ""


def _same(a: Run, b: Run) -> bool:
    if not all(np.array_equal(x, y) for x, y in zip(a.levels, b.levels)):
        return False
    if (a.interp is None) != (b.interp is None):
        return False
    if a.interp is not None and not np.array_equal(a.interp, b.interp, equal_nan=True):
        return False
    if a.controls_state != b.controls_state or len(a.controls) != len(b.controls):
        return False
    if (a.native is None) != (b.native is None) or (a.native is not None and not all(
            np.array_equal(x, y) for x, y in zip(a.native, b.native))):
        return False
    da = dict(a.controls)
    return all(n in da and np.array_equal(da[n], d, equal_nan=True) for n, d in b.controls)


def build(records, experiment: str, provenance: dict, excluded: Optional[Dict[str, str]] = None) -> Inputs:
    """Decompose adapter records (EntryRecord or stage-3 control records) into runs and signals."""
    from eco_signatures import numerics
    runs: Dict[str, Run] = {}
    entries: Dict[str, Entry] = {}
    checks: List[str] = []
    t_ref = None
    records = list(records)
    # E0: 7428 samples (t <= 519.89 M).  The O120 GS record ends one sample earlier; every window ends by 500 M.
    n = min([C.N_SAMPLES] + [len(r.t) for r in records])
    if n < C.N_SAMPLES - 2:
        raise InputError(f"records of {experiment} are shorter than expected ({n} samples)")
    for rec in records:
        if not getattr(rec, "usable_for_claims", True):
            raise InputError(f"{rec.entry_id} is not an accepted entry; it is never compared")
        t = _trim(rec.t, n)
        if t_ref is None:
            t_ref = t
        elif not np.allclose(t, t_ref, rtol=0, atol=1e-9):
            raise InputError(f"{rec.entry_id}: time grid differs from the first record of {experiment}")
        if abs((t[1] - t[0]) - C.DT) > 1e-12:
            raise InputError(f"{rec.entry_id}: grid spacing is not {C.DT}")
        cs = numerics.get_controls(rec)
        it = numerics.get_interp_signed(rec)

        def interp(key):
            v = it.get(key)
            return None if v is None else _trim(v, n)

        nat = getattr(rec, "native", None) or {}

        def native(key):
            v = nat.get(key)
            return None if v is None else (np.asarray(v["t"], dtype=float), np.asarray(v["psi"], dtype=float))

        ref = rec.bh_reference.get("library_reference")
        model = rec.model
        if model == "GS":
            if ref != "BHGS":
                raise InputError(f"{rec.entry_id}: GS must be paired with its BHGS run, got {ref}")
            bh_rid = f"BHGS:{rec.entry_id}"
        else:
            if ref not in ("BH", "INTERNAL"):
                raise InputError(f"{rec.entry_id}: unexpected BH reference {ref}")
            bh_rid = "BH"
        ctl, st, why = _controls_for(cs, "bh", n)
        bh = Run(bh_rid, _levels(rec.bh, n), float(rec.declared_order["bh"]), interp("bh"), ctl, st, why,
                 native("bh_fine"))
        if bh_rid in runs:
            if not _same(runs[bh_rid], bh):
                raise InputError(f"{rec.entry_id}: the shared {bh_rid} run differs from another entry's (levels, "
                                 "interpolation or controls)")
        else:
            runs[bh_rid] = bh
        bh = runs[bh_rid]
        if rec.residual_source == "STORED_CORRECTION":
            ctl, st, why = _controls_for(cs, "correction", n)
            corr = Run(f"CORR:{rec.entry_id}", _levels(rec.res, n), float(rec.declared_order["residual"]),
                       interp("res"), ctl, st, why, native("correction_fine"))
            runs[corr.rid] = corr
            T = Signal(f"T:{rec.entry_id}", rec.entry_id, "T", ((bh, 1.0), (corr, 1.0)))
            R = Signal(f"R:{rec.entry_id}", rec.entry_id, "R", ((corr, 1.0),))
            for lv in range(3):
                d = float(np.max(np.abs(T.value({bh.rid: lv, corr.rid: lv}) - _trim(rec.eco[lv], n))))
                if d > 1e-14:
                    raise InputError(f"{rec.entry_id}: stage + correction differs from the exported total by {d}")
            checks.append(f"{rec.entry_id}: total = BH stage + stored correction on every level (<= 1e-14)")
        elif rec.residual_source == "ECO_MINUS_MATCHED_BH":
            ctl, st, why = _controls_for(cs, "eco", n)
            eco = Run(f"ECO:{rec.entry_id}", _levels(rec.eco, n), float(rec.declared_order["eco"]), interp("eco"),
                      ctl, st, why, native("eco_fine"))
            runs[eco.rid] = eco
            T = Signal(f"T:{rec.entry_id}", rec.entry_id, "T", ((eco, 1.0),))
            R = Signal(f"R:{rec.entry_id}", rec.entry_id, "R", ((eco, 1.0), (bh, -1.0)))
            for lv in range(3):
                d = float(np.max(np.abs(R.value({bh.rid: lv, eco.rid: lv}) - _trim(rec.res[lv], n))))
                if d > 1e-14:
                    raise InputError(f"{rec.entry_id}: ECO - BH differs from the exported residual by {d}")
            checks.append(f"{rec.entry_id}: residual = ECO - matched BH on every level (<= 1e-14)")
        else:
            raise InputError(f"{rec.entry_id}: unknown residual source {rec.residual_source}")
        B = Signal(f"B:{rec.entry_id}", rec.entry_id, "B", ((bh, 1.0),))
        entries[rec.entry_id] = Entry(rec.entry_id, model, float(rec.value), rec.label, getattr(rec, "block", ""),
                                      T, B, R)
    return Inputs(experiment, entries, runs, t_ref, dict(excluded or {}), checks, provenance)


def load_e0(run_library_audit: bool = True) -> Inputs:
    """The 14 accepted E0 entries.  The two INCONCLUSIVE entries are listed as excluded and never loaded as signals."""
    from eco_signatures import adapter
    lib = adapter.load_library(run_library_audit=run_library_audit)
    accepted = [e for e in lib.entries.values() if e.usable_for_claims]
    excluded = {e.entry_id: e.state for e in lib.entries.values() if not e.usable_for_claims}
    if sorted(excluded) != sorted(C.EXPECTED_EXCLUDED) or len(accepted) != 14:
        raise InputError(f"expected 14 accepted entries and the excluded {C.EXPECTED_EXCLUDED}; got "
                         f"{len(accepted)} accepted, excluded {sorted(excluded)}")
    prov = {"catalogue_sha256": lib.catalogue_sha256, "index_sha256": lib.index_sha256,
            "library_audit_run": bool(run_library_audit), "cross_checks": _jsonable(lib.cross_checks)}
    inp = build(accepted, "E0", prov, excluded)
    inp.checks.append("WH, BS and QH share one BH run: levels, interpolation and controls identical across entries")
    return inp


def load_source_control(tag: str, e0: Optional[Dict[str, object]] = None) -> Inputs:
    """The stage-3 targeted records of experiment ``tag`` (S3, S5, O120) at the four B0 points (needs the raw runs)."""
    from eco_signatures import adapter, controls
    if e0 is None:
        lib = adapter.load_library(run_library_audit=False)
        e0 = lib.entries
    recs = []
    shifts = {}
    for model in C.MODEL_ORDER:
        eid = controls.B0[model]
        rec = controls.load_control(tag, model, e0[eid])
        recs.append(rec)
        shifts[eid] = (getattr(rec, "provenance", {}) or {}).get("retarded_time_shift_M")
    prov = {"experiment": controls.EXPERIMENTS[tag], "retarded_time_shift_M": shifts}
    return build(recs, tag, prov)


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist() if x.size < 50 else f"array{x.shape}"
    return x
