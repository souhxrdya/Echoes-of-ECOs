"""Numerical evidence: what is known about the numerical error of a waveform or of a derived observable.

A coarse-minus-fine difference measures how far a quantity moved between resolutions; it is not a
bound on the error of the finest level.  The response library's estimates are Richardson-type
estimates conditional on the asymptotic range (docs/METHOD.md); so are these.  Nothing here is a
rigorous error bound, and a missing estimate is never treated as zero: it changes the state.

Refinement evidence (per window, RMS form on the common grid):

* ``CONVERGED``: three levels, d_cm > d_mf > 0, observed order within ORDER_BAND of the declared order;
  estimate = 1.25 d_mf / (2^p - 1) (the library's rule);
* ``NON_ASYMPTOTIC``: three distinguishable levels whose differences do not show the declared order
  (non-monotone, or order outside the band); estimate = max(d_cm, d_mf), or max(d_cm, 1.25 d_mf / (2^p - 1)) when
  the observed order p is below the band (slow convergence leaves more than the last difference).  This is a
  descriptive level spread (``sigma_kind`` DESCRIPTIVE_SPREAD), not demonstrated asymptotic convergence, not a bound;
* ``UNQUANTIFIED``: fewer than three finite levels, levels indistinguishable from roundoff (the order and the error
  are unidentifiable), or an observed order below LOW_ORDER_MIN (the Richardson remainder exceeds d_cm: the levels
  bound nothing).  No zero estimate is inferred.

Residual composition: the BH reference is a separate run at matched resolution, so equal nominal spacing is
not evidence of cancelling errors: e_res = max(e_ECO + e_BH, e_r), e_r the residual's own level estimate.  When the
residual's own levels agree to roundoff, e_ECO + e_BH alone is used, labelled MEMBER_BOUND_ONLY (descriptive); any
other unquantified own ladder leaves the floor UNQUANTIFIED (the member sum is never substituted by default).  The
QH observable is the stored correction, graded on its own levels (record = stage + correction exactly).

Two further terms enter every floor, each with its own state: the library's systematic controls (actual
control-difference waveforms re-run with the library's block runner, acting on the signal and covering the window:
ASSESSED; the library's finite window L2 norms as an RMS estimate: LIBRARY_NORMS; otherwise NOT_ASSESSED, never 0)
and the common-grid interpolation (numerics.py).  A floor is COMPLETE only when every term is assessed;
REFINEMENT_ONLY values are kept, labelled as such, and read through the shared gate (``resolved_gated``): a positive
finding needs a COMPLETE floor, a negative one stands (a missing term can only raise the floor), UNQUANTIFIED
decides nothing.  The library's own resolution state of the same window is recorded beside ours as a cross-check.

Pointwise floors (``error_waveforms``, ``local_floor``) grade every member on each window of FLOOR_SEGMENTS and on
the record before and after them, never on the full record at once, and carry the state of the window they are
evaluated on (``ErrorWaveforms.over``).  The ladder's roundoff rule holds locally (over FLOOR_CREST_M): where all three
levels agree to roundoff the refinement term is undefined (NaN), never a zero floor; where only the medium and fine
levels agree, the coarse-medium difference is used (descriptive).  A control or interpolation waveform that does not
cover the window is not assessed there.  The non-QH residual's refinement term is composed sample by sample as the
window composes it: max(|e_ECO| + |e_BH|, |e_own|), the residual's own term graded per segment with its declared
order and the same local roundoff rule; where the residual's own levels agree to roundoff (locally, or on a segment
whose ladder finds them indistinguishable) the member sum alone is used (MEMBER_BOUND_ONLY, descriptive); where the
own term is otherwise unknown the floor is undefined there (NaN), never the member sum.  A floor sample that is not
finite or not positive is undefined (``LocalFloor.undefined``): a zero floor is not a known floor.  Where a segment's
ladder is NON_ASYMPTOTIC the floor's refinement term there is the larger level difference: the window's states label
it (``refinement_term`` DESCRIPTIVE_SPREAD, against ESTIMATE on a CONVERGED window), a descriptive level spread that
neither demonstrates asymptotic convergence nor guarantees a bound; a decision against such a floor says so.

Scalar observables get their refinement uncertainty only from their own values on the three levels, in their
own units (``scalar_uncertainty``); a waveform estimate is never copied into a frequency, delay or ratio.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import NamedTuple, Optional, Sequence

import numpy as np

from . import rules

CONVERGED = "CONVERGED"
NON_ASYMPTOTIC = "NON_ASYMPTOTIC"
UNQUANTIFIED = "UNQUANTIFIED"
QUANTIFIED = (CONVERGED, NON_ASYMPTOTIC)
ASSESSED, LIBRARY_NORMS, NOT_ASSESSED = "ASSESSED", "LIBRARY_NORMS", "NOT_ASSESSED"
COMPLETE, REFINEMENT_ONLY = "COMPLETE", "REFINEMENT_ONLY"
MEMBER_BOUND_ONLY = "MEMBER_BOUND_ONLY"
SIGMA_KIND = {CONVERGED: "RICHARDSON_ESTIMATE", NON_ASYMPTOTIC: "DESCRIPTIVE_SPREAD"}
_RANK = {UNQUANTIFIED: 0, NON_ASYMPTOTIC: 1, CONVERGED: 2}


@dataclass(frozen=True)
class Ladder:
    state: str
    estimate: Optional[float]          # estimate of the finest level's error (same units/norm as the input)
    d_cm: Optional[float] = None
    d_mf: Optional[float] = None
    p_obs: Optional[float] = None
    reason: str = ""

    def __post_init__(self):
        if self.state in QUANTIFIED:
            if self.estimate is None or not math.isfinite(self.estimate) or not self.estimate > 0:
                raise ValueError(f"{self.state} needs a finite positive estimate (a zero estimate is UNQUANTIFIED)")
        elif self.estimate is not None:
            raise ValueError(f"{self.state} carries no estimate")

    @property
    def quantified(self) -> bool:
        return self.state in QUANTIFIED


def ladder(values: Sequence, p_decl: float, ratio: float = 2.0, scale: Optional[float] = None,
           norm=None) -> Ladder:
    """Grade three levels (coarse, medium, fine).  ``values`` are arrays (graded with ``norm``) or scalars.

    ``scale`` is the size of the quantity used for the roundoff test (default: norm of the finest level).  An observed
    order exists only when the differences decrease by more than roundoff (d_cm - d_mf > ROUNDOFF_REL x scale);
    otherwise the differences "do not decrease" (descriptive level spread).  A resolved decrease with an order below
    LOW_ORDER_MIN is UNQUANTIFIED: the data then support a slow-convergence model under which the remaining error
    exceeds the spread, so the spread is a demonstrated underestimate.  Differences that do not decrease support no
    convergence model at all (on the library's levels: roundoff plateaus near 1e-15 and grid-quantised scalar
    timings); their spread is kept as a descriptive level spread (NON_ASYMPTOTIC, sigma_kind DESCRIPTIVE_SPREAD), never
    an error estimate or a bound.
    """
    vals = list(values)
    if len(vals) != 3:
        return Ladder(UNQUANTIFIED, None, reason=f"{len(vals)} levels; three are required")
    if any(v is None for v in vals):
        return Ladder(UNQUANTIFIED, None, reason="undefined on a level")
    arr = [np.atleast_1d(np.asarray(v, dtype=float)) for v in vals]
    if any(a.shape != arr[0].shape for a in arr):
        raise ValueError("levels must share one grid")
    if arr[0].size == 0:
        return Ladder(UNQUANTIFIED, None, reason="NO_SAMPLES")
    if not all(np.all(np.isfinite(a)) for a in arr):
        return Ladder(UNQUANTIFIED, None, reason="NON_FINITE_LEVEL_DATA")
    nrm = norm or (lambda x: float(np.sqrt(np.mean(x * x))))
    c, m, f = arr
    d_cm, d_mf = nrm(c - m), nrm(m - f)
    size = nrm(f) if scale is None else float(scale)
    tiny = rules.ROUNDOFF_REL * max(size, 1e-300)
    if d_cm <= tiny and d_mf <= tiny:
        return Ladder(UNQUANTIFIED, None, d_cm, d_mf, None,
                      "LEVELS_INDISTINGUISHABLE: the levels agree to roundoff; order and error unidentifiable")
    if d_mf <= tiny:
        return Ladder(NON_ASYMPTOTIC, d_cm, d_cm, d_mf, None,
                      "fine levels agree to roundoff; the coarse-medium difference is used (descriptive)")
    if d_cm - d_mf > tiny:
        p = math.log(d_cm / d_mf) / math.log(ratio)
        if abs(p - p_decl) <= rules.ORDER_BAND:
            est = rules.SAFETY_3LEVEL * d_mf / (ratio ** p - 1.0)
            return Ladder(CONVERGED, est, d_cm, d_mf, p, "observed order within the declared band")
        if p < rules.LOW_ORDER_MIN:
            return Ladder(UNQUANTIFIED, None, d_cm, d_mf, p,
                          f"LOW_OBSERVED_ORDER: p_obs {p:.2f} < {rules.LOW_ORDER_MIN}: the Richardson remainder "
                          "1.25 d_mf/(2^p - 1) exceeds d_cm; the levels bound nothing")
        if p < p_decl - rules.ORDER_BAND:
            est = max(d_cm, rules.SAFETY_3LEVEL * d_mf / (ratio ** p - 1.0))
            return Ladder(NON_ASYMPTOTIC, est, d_cm, d_mf, p,
                          f"observed order {p:.2f} below {p_decl}-{rules.ORDER_BAND}: max(d_cm, 1.25 d_mf/(2^p - 1)), "
                          "descriptive level spread")
        return Ladder(NON_ASYMPTOTIC, max(d_cm, d_mf), d_cm, d_mf, p,
                      f"observed order {p:.2f} outside {p_decl}+-{rules.ORDER_BAND}; descriptive level spread")
    return Ladder(NON_ASYMPTOTIC, max(d_cm, d_mf), d_cm, d_mf, None,
                  "differences do not decrease; descriptive level spread")


@dataclass(frozen=True)
class ScalarEvidence:
    """Refinement uncertainty of one scalar observable from its three level values."""
    state: str
    sigma: Optional[float]
    values: tuple
    p_obs: Optional[float]
    reason: str

    def as_dict(self) -> dict:
        return {"state": self.state, "sigma_num": self.sigma, "levels": list(self.values), "p_obs": self.p_obs,
                "reason": self.reason, "sigma_kind": SIGMA_KIND.get(self.state)}


def scalar_uncertainty(values: Sequence, p_decl: float, ratio: float = 2.0) -> ScalarEvidence:
    """Ladder applied to a scalar evaluated on (coarse, medium, fine); sigma in the observable's units."""
    vals = tuple(None if v is None else float(v) for v in values)
    if any(v is None or not math.isfinite(v) for v in vals):
        return ScalarEvidence(UNQUANTIFIED, None, vals, None, "undefined or non-finite on a level")
    lad = ladder(vals, p_decl, ratio, scale=abs(vals[-1]), norm=lambda x: float(abs(x[0])))
    return ScalarEvidence(lad.state, lad.estimate, vals, lad.p_obs, lad.reason)


@dataclass
class WindowEvidence:
    """Numerical floor of a signal in one window (RMS form), term by term.  See the module doc."""
    window: str
    signal_rms: float
    refinement_state: str
    e_refinement: Optional[float]
    e_residual_own: Optional[float]
    e_members: Optional[float]
    p_obs_residual: Optional[float]
    controls_state: str
    e_controls: Optional[float]
    interp_state: str
    e_interp: Optional[float]
    reason: str
    detail: dict = field(default_factory=dict)

    @property
    def state(self) -> str:
        if self.refinement_state not in QUANTIFIED or self.e_refinement is None:
            return UNQUANTIFIED
        if self.controls_state in (ASSESSED, LIBRARY_NORMS) and self.interp_state == ASSESSED:
            return COMPLETE
        return REFINEMENT_ONLY

    @property
    def quantified(self) -> bool:
        return self.state != UNQUANTIFIED

    @property
    def missing_terms(self) -> list:
        """Floor terms not in ``e_rms`` (REFINEMENT_ONLY lists them; a missing term is unknown, not zero)."""
        out = [] if self.refinement_state in QUANTIFIED else ["refinement"]
        if self.controls_state not in (ASSESSED, LIBRARY_NORMS):
            out.append("controls")
        if self.interp_state != ASSESSED:
            out.append("interpolation")
        return out

    @property
    def e_rms(self) -> Optional[float]:
        """Sum of the assessed terms (RMS); None when unquantified.  Under REFINEMENT_ONLY it leaves out
        ``missing_terms`` and is a lower value of the floor: read it together with ``state``."""
        if not self.quantified:
            return None
        return float(self.e_refinement
                     + (self.e_controls if self.controls_state in (ASSESSED, LIBRARY_NORMS) else 0.0)
                     + (self.e_interp if self.interp_state == ASSESSED else 0.0))

    @property
    def snr_num(self) -> Optional[float]:
        return None if not self.quantified else self.signal_rms / self.e_rms

    @property
    def resolved(self) -> Optional[bool]:
        """True/False against K_FLOOR x e_rms; None when the floor is unknown.  ``state`` gives its basis."""
        if not self.quantified:
            return None
        return self.signal_rms >= rules.K_FLOOR * self.e_rms

    @property
    def resolved_gated(self) -> Optional[bool]:
        """``resolved`` read with its basis (shared contract): COMPLETE as computed; REFINEMENT_ONLY only False stands
        (the missing terms can only raise the floor); UNQUANTIFIED None.  A library UNRESOLVED of the same window is
        therefore overridden only by a COMPLETE floor."""
        r = self.resolved
        if r is None or self.state == COMPLETE:
            return r
        return False if not r else None

    def as_dict(self) -> dict:
        return {"window": self.window, "state": self.state, "e_rms": self.e_rms, "signal_rms": self.signal_rms,
                "snr_num": self.snr_num, "resolved": self.resolved, "resolved_gated": self.resolved_gated,
                "missing_terms": self.missing_terms,
                "refinement": {"state": self.refinement_state, "e_rms": self.e_refinement,
                               "e_residual_own_rms": self.e_residual_own, "e_members_rms": self.e_members,
                               "p_obs_residual": self.p_obs_residual,
                               "sigma_kind": SIGMA_KIND.get(self.refinement_state)},
                "controls": {"state": self.controls_state, "e_rms": self.e_controls},
                "interpolation": {"state": self.interp_state, "e_rms": self.e_interp},
                "reason": self.reason, **self.detail}


LIBRARY_WINDOW_FOR = {"P": "prompt", "PR": "prompt", "R": "ringdown", "L": "late", "L1": "late", "L2": "late",
                      "F": "full"}
LIBRARY_WINDOW_EXACT = {"PR": "prompt", "R": "ringdown", "L": "late", "F": "full"}   # same bounds as the library's


def window_mask(t: np.ndarray, name: str) -> np.ndarray:
    lo, hi, closed = rules.WINDOWS[name]
    return (t >= lo) & ((t <= hi) if closed else (t < hi))


def _library_window(name: str, bounds: Optional[tuple]) -> Optional[str]:
    """The library window an analysis window lies in: LIBRARY_WINDOW_FOR for a named window, the smallest library
    window containing custom ``bounds`` (None when they leave every library window)."""
    if bounds is None:
        return LIBRARY_WINDOW_FOR.get(name)
    lo, hi = float(bounds[0]), float(bounds[1])
    inside = [(b - a, k) for k, (a, b) in rules.LIBRARY_WINDOW_BOUNDS.items() if a <= lo and hi <= b]
    return min(inside)[1] if inside else None


def _finite_nonneg(x) -> Optional[float]:
    if isinstance(x, bool) or not isinstance(x, (int, float, np.integer, np.floating)):
        return None
    v = float(x)
    return v if (math.isfinite(v) and v >= 0) else None


def _library_rows(entry) -> dict:
    rows = (getattr(entry, "library_windows", None) or {}).get("observable_resolution") or {}
    return rows if isinstance(rows, dict) else {}


def library_controls_rms(entry, name: str, length: float, bounds: Optional[tuple] = None) -> Optional[float]:
    """The library's non-subdominant control L2 (sqrt(trapezoid(y^2)) over its own window) as an RMS estimate over an
    analysis window of ``length`` inside that library window (the L2 over a sub-window is at most the library
    window's L2, so this over-estimates the RMS).  Custom ``bounds`` use the smallest library window containing them
    and get None when they leave every library window.  None unless the library gives a finite value >= 0: a missing,
    None, NaN or negative value is unknown, never zero."""
    lib = _library_window(name, bounds)
    row = _library_rows(entry).get(lib) if lib else None
    v = _finite_nonneg(row.get("non_subdominant_controls_L2")) if isinstance(row, dict) else None
    if v is None or not length > 0:
        return None
    return v / math.sqrt(length)


def controls_rms(entry, name: str, bounds: Optional[tuple] = None) -> Optional[float]:
    """The library's control norms as an RMS over the analysis window ``name`` (or ``bounds``): kept API, now
    ``library_controls_rms`` over that window's length.  None, never 0.0, when the library window, its row or a finite
    value >= 0 is absent (a reported 0.0 stays 0.0: reported, not missing)."""
    lo, hi = rules.WINDOWS[name][:2] if bounds is None else (float(bounds[0]), float(bounds[1]))
    return library_controls_rms(entry, name, float(hi - lo), bounds)


def library_state(entry, name: str, bounds: Optional[tuple] = None, resolved: Optional[bool] = None) -> dict:
    """The library's own observable-resolution state of the window, read as a cross-check (never as our evidence):
    comparable only for PR, R, L and F, which coincide with its prompt, ringdown, late and full windows; P, L1, L2
    and custom bounds are sub-windows (a library window's state says nothing about each sub-window)."""
    exact = LIBRARY_WINDOW_EXACT.get(name) if bounds is None else None
    lib = exact or _library_window(name, bounds)
    row = _library_rows(entry).get(lib) if lib else None
    st = row.get("state") if isinstance(row, dict) else None
    out = {"library_window": lib, "library_state": st, "comparable": bool(exact and st)}
    if out["comparable"] and resolved is not None:
        out["agrees"] = bool(resolved) == (st == "RESOLVED")
    return out


def _rms(x) -> float:
    return float(np.sqrt(np.mean(np.asarray(x, float) ** 2)))


def _controls_term(entry, name, m, length, signal="res", bounds=None):
    """(state, rms, reason) of the control term of ``signal`` over the mask ``m``: the actual control-difference
    waveforms acting on the signal, when they cover every sample of the window (ASSESSED); else, for the residual,
    the library's window norms (LIBRARY_NORMS); else NOT_ASSESSED.  No control acting on a signal is NOT_ASSESSED with
    that reason, never ASSESSED with 0.0."""
    from . import numerics
    if not np.any(m):
        return NOT_ASSESSED, None, "empty window"
    cs = numerics.get_controls(entry)
    arrs, why = cs.acting_on(signal)
    if arrs:
        tot = np.sum([np.abs(a[m]) for a in arrs], axis=0)
        n_bad = int(np.sum(~np.isfinite(tot)))
        if not n_bad:
            return ASSESSED, _rms(tot), cs.reason
        why = f"control waveforms do not cover the window ({n_bad} samples)"
    if signal == "res":
        lib = library_controls_rms(entry, name, length, bounds)
        if lib is not None:
            return (LIBRARY_NORMS, lib,
                    f"{why}; library window L2 norms of its non-subdominant controls, as an RMS estimate")
    return NOT_ASSESSED, None, why


def _interp_term(entry, m, signal="res"):
    from . import numerics
    arr = numerics.get_interp(entry).get(signal)
    if arr is None or not np.any(m) or not np.all(np.isfinite(arr[m])):
        return NOT_ASSESSED, None
    return ASSESSED, _rms(arr[m])


def _refinement(entry, m: np.ndarray, signal: str) -> tuple:
    """(state, e_ref, e_own, e_mem, p_obs, reason, detail) of the refinement term of ``signal`` over the mask ``m``
    (RMS form; see the module doc for the residual composition)."""
    detail = {}
    if signal != "res":
        lad = ladder([y[m] for y in {"eco": entry.eco, "bh": entry.bh}[signal]], entry.declared_order[signal])
        detail["own_reason"] = lad.reason
        return lad.state, lad.estimate, lad.estimate, None, lad.p_obs, f"{signal} graded on its own levels", detail
    own = ladder([r[m] for r in entry.res], entry.declared_order["residual"])
    detail.update(own_state=own.state, own_reason=own.reason)
    if entry.residual_source == "STORED_CORRECTION":
        return (own.state, own.estimate, own.estimate, None, own.p_obs,
                "stored correction graded on its own levels (record = stage + correction exactly)", detail)
    eco = ladder([y[m] for y in entry.eco], entry.declared_order["eco"])
    bh = ladder([y[m] for y in entry.bh], entry.declared_order["bh"])
    detail.update(eco_state=eco.state, bh_state=bh.state, eco_p_obs=eco.p_obs, bh_p_obs=bh.p_obs)
    if not (eco.quantified and bh.quantified):
        return (UNQUANTIFIED, None, own.estimate, None, own.p_obs,
                "a member (ECO or BH) is UNQUANTIFIED: the residual floor is unknown, not small", detail)
    e_mem = eco.estimate + bh.estimate
    if own.quantified:
        state = CONVERGED if (eco.state == bh.state == own.state == CONVERGED) else NON_ASYMPTOTIC
        return (state, max(e_mem, own.estimate), own.estimate, e_mem, own.p_obs,
                "max(e_ECO + e_BH, e_residual): matched-resolution reference, no cancellation credited", detail)
    if own.reason.startswith("LEVELS_INDISTINGUISHABLE"):
        detail["refinement_basis"] = MEMBER_BOUND_ONLY
        return (NON_ASYMPTOTIC, e_mem, None, e_mem, None,
                "MEMBER_BOUND_ONLY: the residual's own levels agree to roundoff; e_ECO + e_BH alone (descriptive)",
                detail)
    return (UNQUANTIFIED, None, None, e_mem, own.p_obs,
            f"the residual's own ladder is UNQUANTIFIED ({own.reason}): the floor is unknown, not the member sum",
            detail)


def window_evidence(entry, name: str, bounds: Optional[tuple] = None, signal: str = "res") -> WindowEvidence:
    """Floor of ``signal`` ("res" residual observable, "eco" or "bh" totals) of an entry in a window.
    ``bounds`` = (lo, hi) gives a custom half-open window; library control norms then come from the smallest library
    window containing the bounds (none outside them).  For the residual, the library's own resolution state of the
    window is recorded in ``detail["library"]`` (cross-check; comparable for PR, R, L and F only; ``agrees`` compares
    it with ``resolved_gated`` and is absent when that is None)."""
    m = window_mask(entry.t, name) if bounds is None else (entry.t >= bounds[0]) & (entry.t < bounds[1])
    lo, hi = (rules.WINDOWS[name][:2] if bounds is None else bounds)
    length = float(hi - lo)
    data = {"res": entry.res, "eco": entry.eco, "bh": entry.bh}[signal]
    n = int(m.sum())
    signal_rms = _rms(data[2][m]) if n else float("nan")
    detail = {"n_samples": n, "signal": signal}
    ref_state, e_ref, e_own, e_mem, p_obs, reason, d = _refinement(entry, m, signal)
    detail.update(d)
    if ref_state not in QUANTIFIED:
        e_ref = None
    c_state, e_c, c_reason = _controls_term(entry, name, m, length, signal, bounds)
    i_state, e_i = _interp_term(entry, m, signal)
    detail["controls_reason"] = c_reason
    ev = WindowEvidence(name, signal_rms, ref_state, e_ref, e_own, e_mem, p_obs, c_state, e_c, i_state, e_i,
                        reason, detail)
    if signal == "res":       # compared on the gated reading: a REFINEMENT_ONLY 'resolved' is no finding to compare
        ev.detail["library"] = library_state(entry, name, bounds, ev.resolved_gated)
    return ev


def all_windows(entry, names=("P", "R", "PR", "L", "L1", "L2", "F"), signal: str = "res") -> dict:
    return {n: window_evidence(entry, n, signal=signal) for n in names}


# ------------------------------------------------------------------ pointwise floors and error waveforms
@dataclass
class LocalFloor:
    """Pointwise numerical floor of a signal (amplitude units), with the state of each term on the requested window.
    ``total`` is NaN where a term is undefined; ``undefined`` marks every sample whose total is not finite or not
    positive (unknown: a zero floor is not a known floor); ``total`` is None when the window's floor is UNQUANTIFIED and
    no partial floor was requested."""
    state: str                       # COMPLETE, REFINEMENT_ONLY or UNQUANTIFIED (on the requested window)
    total: Optional[np.ndarray]
    terms: dict
    states: dict
    undefined: Optional[np.ndarray] = None


def _members(entry, signal):
    if signal == "res" and entry.residual_source == "STORED_CORRECTION":
        return [("res", entry.res, entry.declared_order["residual"])]
    if signal == "res":
        return [("eco", entry.eco, entry.declared_order["eco"]), ("bh", entry.bh, entry.declared_order["bh"])]
    return [(signal, {"eco": entry.eco, "bh": entry.bh}[signal], entry.declared_order[signal])]


def segment_masks(t: np.ndarray) -> dict:
    """Grading segments of the pointwise floor: half-open intervals between the sorted edges of the FLOOR_SEGMENTS
    windows, plus the record before and after them."""
    edges = sorted({float(x) for s in rules.FLOOR_SEGMENTS for x in rules.WINDOWS[s][:2]})
    out = {}
    for lo, hi in zip([-np.inf] + edges, edges + [np.inf]):
        mk = (t >= lo) & (t < hi)
        if mk.any():
            out[f"[{lo:g},{hi:g})"] = mk
    return out


def _crest(y, width: int) -> np.ndarray:
    """Running maximum of |y| over ``width`` samples (odd, centred); NaN wherever that span touches a non-finite
    sample (unknown stays unknown)."""
    from scipy.ndimage import maximum_filter1d
    size = max(int(width) | 1, 1)
    a = np.abs(np.asarray(y, float))
    bad = ~np.isfinite(a)
    out = maximum_filter1d(np.where(bad, 0.0, a), size=size, mode="nearest")
    if bad.any():
        out[maximum_filter1d(bad.astype(np.uint8), size=size, mode="nearest") > 0] = np.nan
    return out


def _member_term(lv, p, lad) -> Optional[np.ndarray]:
    """Signed pointwise refinement term of one member on one segment from its ladder there (None if UNQUANTIFIED).
    CONVERGED: 1.25 / (2^(p - band) - 1) x (y_medium - y_fine), the declared order minus the band (conservative);
    NON_ASYMPTOTIC: the larger level difference, the medium-fine one scaled by 1.25 / (2^p_obs - 1) when the observed
    order is below the band (the ladder's rule, descriptive)."""
    c, mid, f = lv
    if lad.state == CONVERGED:
        return rules.SAFETY_3LEVEL / (2.0 ** (p - rules.ORDER_BAND) - 1.0) * (mid - f)
    if lad.state == NON_ASYMPTOTIC:
        a, b = c - mid, mid - f
        if lad.p_obs is not None and lad.p_obs < p - rules.ORDER_BAND:
            b = rules.SAFETY_3LEVEL / (2.0 ** lad.p_obs - 1.0) * b
        return np.where(np.abs(a) >= np.abs(b), a, b)
    return None


def _grade(lv, p, segs: dict, w_crest: int, seg_states: dict, name: str) -> tuple:
    """One three-level ladder graded segment by segment: (signed term, per-sample code, moves, still).

    code: 2 CONVERGED, 1 NON_ASYMPTOTIC (descriptive), 0 no term (the segment's ladder UNQUANTIFIED).  The ladder's
    roundoff rule applied locally (crests over FLOOR_CREST_M, roundoff = ROUNDOFF_REL x the crest of the fine level):
    ``moves`` where a level difference exceeds roundoff; ``still`` where all three levels agree to roundoff, or on a
    segment whose ladder finds them indistinguishable; where only the medium and fine levels agree, the coarse-medium
    difference is used (code 1), as ``ladder`` does for d_mf at roundoff.  A span touching non-finite data is neither
    (unknown stays unknown)."""
    shape = lv[0].shape
    term, code, indist = np.full(shape, np.nan), np.zeros(shape, dtype=np.int8), np.zeros(shape, dtype=bool)
    for sname, sm in segs.items():
        part = [y[sm] for y in lv]
        lad = ladder(part, p)
        seg_states.setdefault(sname, {})[name] = lad.state
        x = _member_term(part, p, lad)
        if x is not None:
            term[sm], code[sm] = x, (2 if lad.state == CONVERGED else 1)
        indist[sm] = x is None and lad.reason.startswith("LEVELS_INDISTINGUISHABLE")
    with np.errstate(invalid="ignore"):          # NaN crests compare False: unknown stays unknown
        tiny = rules.ROUNDOFF_REL * _crest(lv[2], w_crest)
        d_cm, d_mf = _crest(lv[0] - lv[1], w_crest), _crest(lv[1] - lv[2], w_crest)
        moves_cm, moves_mf = d_cm > tiny, d_mf > tiny
        still = ((d_cm <= tiny) & (d_mf <= tiny)) | indist
    coarse_only = moves_cm & ~moves_mf & np.isfinite(term)
    term[coarse_only], code[coarse_only] = (lv[0] - lv[1])[coarse_only], 1
    return term, code, moves_cm | moves_mf, still


def _pointwise(entry, signal: str) -> tuple:
    """(waves, code, seg_states, segs, own): per member, the signed refinement waveform graded segment by segment
    (``_grade``; undefined, NaN, where all three levels agree to roundoff locally or the member's segment ladder is
    UNQUANTIFIED: order and error unidentifiable, never a zero floor); the per-sample state code of the composed term
    (2 CONVERGED, 1 NON_ASYMPTOTIC, 0 undefined); the segment ladder states; the segment masks.

    ``own`` (non-QH residual only, else None): the residual's own term, graded the same way with its declared order,
    {"wave", "code", "member_bound"}.  It enters the floor as max(|e_ECO| + |e_BH|, |e_own|) (``_refinement_abs``), the
    window rule of ``_refinement``.  Where the own levels agree to roundoff (``still``) the wave holds their tiny level
    spread, so the member sum alone sets the floor there (member_bound, MEMBER_BOUND_ONLY: code 1, descriptive); where
    the own term is otherwise unknown (its segment ladder UNQUANTIFIED, or non-finite data) it is NaN, code 0: the
    floor is undefined there, never the member sum."""
    t = entry.t
    segs = segment_masks(t)
    w_crest = max(int(round(rules.FLOOR_CREST_M / float(t[1] - t[0]))), 1)
    waves, code, seg_states = {}, np.full(t.shape, 2, dtype=np.int8), {}
    for name, lv, p in _members(entry, signal):
        lv = [np.asarray(y, float) for y in lv]
        term, mcode, moves, _ = _grade(lv, p, segs, w_crest, seg_states, name)
        term[~moves] = np.nan
        mcode[~np.isfinite(term)] = 0
        waves[name] = term
        code = np.minimum(code, mcode)
    own = None
    if signal == "res" and entry.residual_source != "STORED_CORRECTION":
        lv = [np.asarray(y, float) for y in entry.res]
        term, ocode, moves, still = _grade(lv, entry.declared_order["residual"], segs, w_crest, seg_states, "own")
        a, b = lv[0] - lv[1], lv[1] - lv[2]
        known = moves & np.isfinite(term)
        wave = np.where(still, np.where(np.abs(a) >= np.abs(b), a, b), np.where(known, term, np.nan))
        ocode = np.where(still, 1, np.where(known, ocode, 0)).astype(np.int8)
        own = {"wave": wave, "code": ocode, "member_bound": still}
        code = np.minimum(code, ocode)
    return waves, code, seg_states, segs, own


def _refinement_abs(waves: dict, own: Optional[dict]) -> np.ndarray:
    """Per-sample |refinement term|: the sum of |member terms| (no ECO/BH cancellation credited) and, for a non-QH
    residual, max(that, |own term|), the window rule max(e_ECO + e_BH, e_own) sample by sample.  NaN wherever a member
    term or the own term is undefined (the own wave holds a roundoff spread where it is MEMBER_BOUND_ONLY)."""
    r = np.sum([np.abs(a) for a in waves.values()], axis=0)
    return r if own is None else np.maximum(r, np.abs(own["wave"]))


class _Raw(NamedTuple):
    """Per-segment error waveforms of one signal (``error_waveforms``), re-assessed on any window."""
    waves: dict                      # member -> signed refinement term (NaN where undefined)
    code: np.ndarray                 # per-sample code of the composed refinement term (2, 1, 0 undefined)
    seg_states: dict
    segs: dict
    own: Optional[dict]              # the non-QH residual's own term (``_pointwise``), else None
    ctl: list                        # control-difference waveforms acting on the signal
    ctl_why: str
    ie: Optional[np.ndarray]         # signed interpolation estimate


def _window_bounds(window) -> tuple:
    if isinstance(window, str):
        return tuple(float(x) for x in rules.WINDOWS[window][:2])
    return float(window[0]), float(window[1])


def _own_state(own: dict, w: np.ndarray) -> str:
    """Grade of the residual's own term on the mask ``w``: UNQUANTIFIED if it is undefined on a sample,
    MEMBER_BOUND_ONLY if the own levels agree to roundoff on every sample, else CONVERGED or NON_ASYMPTOTIC."""
    oc = own["code"][w]
    if not oc.size or np.any(oc == 0):
        return UNQUANTIFIED
    if np.all(own["member_bound"][w]):
        return MEMBER_BOUND_ONLY
    return CONVERGED if np.all(oc == 2) else NON_ASYMPTOTIC


def _assess(entry, signal: str, raw: _Raw, lo: float, hi: float) -> tuple:
    """(state, terms, states) of the error waveforms on [lo, hi] (closed); the residual's own term is re-graded on the
    window (``refinement_own``, with its MEMBER_BOUND_ONLY and undefined sample counts)."""
    waves, code, seg_states, segs, own, ctl, ctl_why, ie = raw
    t = entry.t
    w = (t >= lo) & (t <= hi)
    states = {"window": [lo, hi], "refinement_basis": "per segment " + ", ".join(segs)}
    n_undef = int(np.sum(code[w] == 0))
    rw = _refinement(entry, w, signal) if w.any() else (UNQUANTIFIED, None, None, None, None, "empty window", {})
    for name in waves:
        st = [seg_states[s][name] for s, sm in segs.items() if np.any(sm & w)]
        states[f"refinement_{name}"] = min(st, key=_RANK.get) if st else UNQUANTIFIED
    if own is not None:
        states.update(refinement_own=_own_state(own, w),
                      own_member_bound_samples=int(np.sum(own["member_bound"][w])),
                      own_undefined_samples=int(np.sum(own["code"][w] == 0)),
                      refinement_composition="max(|e_ECO| + |e_BH|, |e_own|) per sample; e_ECO + e_BH alone where the "
                                             "residual's own levels agree to roundoff (MEMBER_BOUND_ONLY)")
    states.update(window_refinement=rw[0], undefined_samples=n_undef)
    if not w.any() or n_undef or rw[0] not in QUANTIFIED:
        ref_state = UNQUANTIFIED
        states["reason"] = ("empty window" if not w.any() else
                            f"{n_undef} samples without a refinement term (a member or the residual's own ladder "
                            f"UNQUANTIFIED on a segment, or all three levels of a member equal to roundoff over "
                            f"{rules.FLOOR_CREST_M:g} M)" if n_undef else
                            f"window refinement UNQUANTIFIED: {rw[5]}")
    else:
        ref_state = NON_ASYMPTOTIC if (np.any(code[w] == 1) or rw[0] == NON_ASYMPTOTIC) else CONVERGED
    states["refinement"] = ref_state
    # what the floor's refinement term is (re-audit I2-F1): on a CONVERGED window the Richardson-type estimate; on a
    # NON_ASYMPTOTIC one (some segment not CONVERGED) the larger level difference there -- a descriptive level spread,
    # neither demonstrated asymptotic convergence nor a guaranteed bound; None when it is unknown
    states["refinement_term"] = {CONVERGED: "ESTIMATE", NON_ASYMPTOTIC: "DESCRIPTIVE_SPREAD"}.get(ref_state)
    terms = {"refinement": None if ref_state == UNQUANTIFIED else list(waves.values())}
    if own is not None:
        terms["refinement_own"] = None if ref_state == UNQUANTIFIED else [own["wave"]]
    if ctl and w.any() and all(np.all(np.isfinite(a[w])) for a in ctl):
        terms["controls"], states["controls"] = list(ctl), ASSESSED
    else:
        terms["controls"], states["controls"] = None, NOT_ASSESSED
        states["controls_reason"] = ctl_why or "control waveforms do not cover the window"
    if ie is not None and w.any() and np.all(np.isfinite(ie[w])):
        terms["interpolation"], states["interpolation"] = [ie], ASSESSED
    else:
        terms["interpolation"], states["interpolation"] = None, NOT_ASSESSED
    if ref_state == UNQUANTIFIED:
        state = UNQUANTIFIED
    elif states["controls"] == ASSESSED and states["interpolation"] == ASSESSED:
        state = COMPLETE
    else:
        state = REFINEMENT_ONLY
    return state, terms, states


class ErrorWaveforms(tuple):
    """``(state, terms, states)`` of :func:`error_waveforms` on one window (unpacks as before), with ``over(lo, hi)``:
    the same waveforms with every state, the residual's own term's included, re-evaluated on [lo, hi]; ``raw``
    (``_Raw``) keeps the per-segment refinement waveforms (NaN where undefined) for partial floors."""

    def __new__(cls, entry, signal: str, raw: _Raw, lo: float, hi: float):
        obj = super().__new__(cls, _assess(entry, signal, raw, lo, hi))
        obj.entry, obj.signal, obj.raw, obj.bounds = entry, signal, raw, (lo, hi)
        return obj

    def over(self, lo: float, hi: float) -> "ErrorWaveforms":
        return ErrorWaveforms(self.entry, self.signal, self.raw, float(lo), float(hi))


def error_waveforms(entry, signal: str = "res", window="F") -> ErrorWaveforms:
    """Signed error-estimate waveforms of a signal on the common grid: (state, {term: [arrays] or None}, states),
    every state evaluated on ``window`` (a WINDOWS name or (lo, hi), closed).

    refinement: per member and per segment (FLOOR_SEGMENTS and the record outside them), 1.25 / (2^(p - band) - 1) x
    (y_medium - y_fine) where the segment's ladder is CONVERGED, the larger level difference where NON_ASYMPTOTIC
    (descriptive), undefined (NaN) where UNQUANTIFIED or where all three levels agree to roundoff over FLOOR_CREST_M
    (the coarse-medium difference where only the medium and fine levels do); any undefined sample in the window, or an
    UNQUANTIFIED window ladder (window_evidence's composition), makes the window UNQUANTIFIED.  Non-QH residuals carry
    the ECO and BH member terms separately (no cancellation) in ``refinement`` and the residual's own term, graded the
    same way, in ``refinement_own``: the floor uses max(|e_ECO| + |e_BH|, |e_own|) (``_pointwise``).  controls: the
    actual control-difference waveforms acting on the signal when they cover the window (ASSESSED), else none
    (NOT_ASSESSED).  interpolation: the signed spline estimate when it covers the window.  ``states['refinement_term']``
    names what the refinement term is on the window: ESTIMATE (CONVERGED), DESCRIPTIVE_SPREAD (NON_ASYMPTOTIC: a level
    difference, not a bound), None (unknown)."""
    from . import numerics
    waves, code, seg_states, segs, own = _pointwise(entry, signal)
    ctl, ctl_why = numerics.get_controls(entry).acting_on(signal)
    ie = numerics.get_interp_signed(entry).get(signal)
    lo, hi = _window_bounds(window)
    return ErrorWaveforms(entry, signal, _Raw(waves, code, seg_states, segs, own, ctl, ctl_why, ie), lo, hi)


def floor_of(err: ErrorWaveforms, width: int = 1, partial: bool = False) -> LocalFloor:
    """Pointwise floor of error waveforms (as assessed on their window): sum over terms of the crest envelope (running
    max over ``width`` samples) of the summed |waveforms|, the refinement term composed per sample as
    max(|e_ECO| + |e_BH|, |e_own|) for a non-QH residual (``_refinement_abs``).  NaN where a term is undefined, never
    zero; ``undefined`` also marks a total that is not positive; None when the window's floor is UNQUANTIFIED unless
    ``partial`` (NaN then marks the undefined samples, state UNQUANTIFIED)."""
    state, terms, states = err
    if state == UNQUANTIFIED and not partial:
        return LocalFloor(state, None, {}, states)
    parts = {"refinement": _crest(_refinement_abs(err.raw.waves, err.raw.own), width)}
    parts.update({k: _crest(np.sum([np.abs(a) for a in v], axis=0), width) for k, v in terms.items()
                  if v and k not in ("refinement", "refinement_own")})
    total = np.sum(list(parts.values()), axis=0)
    with np.errstate(invalid="ignore"):
        undefined = ~(np.isfinite(total) & (total > 0))
    # ``state`` grades the terms on the window; the crest of a sample near an edge also reaches an undefined term just
    # outside it (a span that touches an undefined sample is undefined), so the samples of the window whose floor is
    # undefined are counted here: the per-sample ``undefined`` mask, not ``state``, governs a sample
    t = err.entry.t
    w = (t >= err.bounds[0]) & (t <= err.bounds[1])
    states = {**states, "floor_undefined_samples": int(np.sum(undefined & w)),
              "floor_undefined_spans": _true_spans(t, undefined & w)}
    return LocalFloor(state, total, parts, states, undefined)


def _true_spans(t: np.ndarray, mask: np.ndarray) -> list:
    """[[t_start, t_end], ...] of the contiguous True stretches of ``mask``."""
    if not np.any(mask):
        return []
    d = np.diff(np.concatenate(([0], mask.astype(np.int8), [0])))
    return [[float(t[a]), float(t[b - 1])] for a, b in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1))]


def local_floor(entry, signal: str = "res", width: int = 1, window="F", partial: bool = False) -> LocalFloor:
    """Pointwise floor = sum over terms of the crest envelope (running max over ``width`` samples) of the summed
    |error waveforms|, each term as assessed on ``window`` (a WINDOWS name or (lo, hi)); the non-QH residual's
    refinement term is max(|e_ECO| + |e_BH|, |e_own|) per sample (``floor_of``).  ``total`` is NaN where the refinement
    term (or an included term) is undefined, never zero, and ``undefined`` marks every sample whose total is not finite
    or not positive; when the window's floor is UNQUANTIFIED, total is None unless ``partial`` (then NaN marks the
    undefined samples and ``state`` stays UNQUANTIFIED)."""
    return floor_of(error_waveforms(entry, signal, window), width, partial)


def combine(*sigmas) -> Optional[float]:
    """Linear sum of uncertainty terms (conservative); None if any term is unknown."""
    if any(s is None or not math.isfinite(s) for s in sigmas):
        return None
    return float(sum(sigmas))


# ------------------------------------------------------------------ decisions on laddered scalars
# A NON_ASYMPTOTIC sigma_num is a descriptive level spread, never an error estimate or a bound (``ladder``).  It is
# kept in every record, but no decision uses it as an uncertainty: a decision on a quantity computed from such a
# ladder is made on the three refinement levels themselves, with the other uncertainty terms only (``decide``), the
# rule ``_levels_tol`` (atlas) already applies to level-wise mismatches.
ESTIMATE, LEVELS = "ESTIMATE", "LEVELS"
LEVEL_DEPENDENT = "LEVEL_DEPENDENT"
WITHIN, BEYOND = "WITHIN", "BEYOND"


def _lad(x) -> dict:
    """A scalar ladder as a dict (accepts the stored dict, a ScalarEvidence or None)."""
    if x is None:
        return {}
    if isinstance(x, ScalarEvidence):
        return x.as_dict()
    return x


def decision_sigma(lad) -> Optional[float]:
    """The refinement term of a scalar ladder that a decision may use as an uncertainty: the sigma_num of a CONVERGED
    ladder (the Richardson-type estimate).  NON_ASYMPTOTIC (descriptive spread: decided on the levels, ``decide``) and
    UNQUANTIFIED give None."""
    d = _lad(lad)
    s = d.get("sigma_num")
    return s if d.get("state") == CONVERGED and isinstance(s, (int, float)) and math.isfinite(s) else None


def ladder_levels(lad) -> Optional[list]:
    """[coarse, medium, fine] of a scalar ladder when all three are finite numbers, else None."""
    lv = _lad(lad).get("levels")
    if not isinstance(lv, (list, tuple)) or len(lv) != 3:
        return None
    if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in lv):
        return None
    return [float(v) for v in lv]


def refinement_mode(*lads) -> Optional[str]:
    """How a decision treats the refinement evidence of these ladders: ESTIMATE when every ladder is CONVERGED (their
    sigma_num enter the uncertainty); LEVELS when none is UNQUANTIFIED or missing, at least one is NON_ASYMPTOTIC and
    every one has three finite levels (decided level by level, ``decide``); None otherwise (a refinement term is
    unknown: no decision).  No ladder at all: ESTIMATE (nothing to refine)."""
    ds = [_lad(x) for x in lads]
    st = [d.get("state") for d in ds]
    if all(s == CONVERGED for s in st):
        return ESTIMATE
    if all(s in QUANTIFIED for s in st) and all(ladder_levels(d) is not None for d in ds):
        return LEVELS
    return None


def _finite_q(q) -> bool:
    """A usable decision input: a finite real or complex number, or a non-empty tuple/list of them (for a rule that
    needs more than one number per level, e.g. a sum and its tolerance)."""
    if isinstance(q, bool) or q is None:
        return False
    if isinstance(q, (int, float)):
        return math.isfinite(q)
    if isinstance(q, complex):
        return math.isfinite(q.real) and math.isfinite(q.imag)
    if isinstance(q, (list, tuple)):
        return len(q) > 0 and all(_finite_q(x) for x in q)
    return False


def decide(rule, q, u_other, lads=(), q_levels=None) -> dict:
    """Decide with ``rule(q, u) -> state`` on the refinement evidence of ``lads``, the ladders q is computed from.

    * ESTIMATE (every ladder CONVERGED): rule(q, u_other + their sigma_num) on the fine value q;
    * LEVELS (a ladder NON_ASYMPTOTIC, none UNQUANTIFIED): the descriptive spread is not an uncertainty; q recomputed
      on each refinement level (``q_levels``: coarse, medium, fine, built by the caller from every ladder's level
      values, same index = same resolution) is decided with the other terms alone, rule(q_l, u_other); the decision
      is the state the three levels share, else LEVEL_DEPENDENT (it changes with resolution: not decisive);
    * state None (no decision) when a ladder is UNQUANTIFIED or missing, when u_other is None (an unknown other term,
      never zero), or when the levels are missing in LEVELS mode.

    ``u_other`` combines every term other than these ladders' refinement (method, controls, interpolation, the solver
    spread of a non-laddered input).  q and each q_l may be a real or complex number or a tuple of them (``_finite_q``),
    as the rule needs.  Returns {"state", "refinement_mode", "uncertainty" (the u given to the rule), "q_levels",
    "level_states"}."""
    mode = refinement_mode(*lads)
    out = {"state": None, "refinement_mode": mode, "uncertainty": None, "q_levels": None, "level_states": None}
    if mode is None or u_other is None or not math.isfinite(u_other):
        return out
    if mode == ESTIMATE:
        u = combine(u_other, *(decision_sigma(x) for x in lads))
        if u is None or not _finite_q(q):
            return out
        out.update(state=rule(q, u), uncertainty=u)
        return out
    ql = list(q_levels) if q_levels is not None else None
    if ql is None or len(ql) != 3 or not all(_finite_q(v) for v in ql):
        return out
    sts = [rule(v, u_other) for v in ql]
    out.update(state=sts[0] if len(set(sts)) == 1 else LEVEL_DEPENDENT, uncertainty=u_other, q_levels=ql,
               level_states=sts)
    return out


def forward_status(levels, u_controls, u_method, tol: float) -> tuple:
    """(status, basis) of a forward-prediction mismatch 'max|c - prediction| / max|c| <= tol on every level', the rule
    both producers grade with (signatures._qh_forward in E0, qhlong for the long record; atlas QH-2 and QH-3 re-decide
    it from the same numbers).  ``levels``: the mismatch on the three refinement levels; ``u_controls``: its
    sensitivity to the controls (None: not assessed); ``u_method``: its comparison-window edge term
    (rules.QH_FP_EDGE_SHIFT_CARRIER; None: unknown).  NOT_RUN (UNQUANTIFIED) without three finite levels; an unknown
    method term, or a control sensitivity that is present but not finite (a failed computation, not 'not assessed'),
    decides nothing (NOT_DECISIVE, UNQUANTIFIED); without the control sensitivity the levels + method term decide a PASS
    only (REFINEMENT_ONLY: the missing term can only add); with both, PASS when max + u <= tol, FAIL when every level
    exceeds tol by more than u, otherwise NOT_DECISIVE (COMPLETE)."""
    fin = lambda x: (x is not None and not isinstance(x, (bool, np.bool_)) and isinstance(x, (int, float, np.number))
                     and math.isfinite(x))
    lv = list(levels) if isinstance(levels, (list, tuple)) else []
    if len(lv) != 3 or not all(fin(x) for x in lv):
        return "NOT_RUN", UNQUANTIFIED
    if not fin(u_method) or (u_controls is not None and not fin(u_controls)):
        return "NOT_DECISIVE", UNQUANTIFIED
    if u_controls is None:
        return ("PASS" if max(lv) + u_method <= tol else "NOT_DECISIVE"), REFINEMENT_ONLY
    u = u_controls + u_method
    return ("PASS" if max(lv) + u <= tol else "FAIL" if min(lv) - u > tol else "NOT_DECISIVE"), COMPLETE


def within_rule(k: Optional[float] = None):
    """Agreement rule for a difference: WITHIN when |q| <= k u, else BEYOND (k defaults to K_SIG)."""
    k = rules.K_SIG if k is None else k
    return lambda q, u: WITHIN if abs(q) <= k * u else BEYOND
