"""Numerical evidence: what is known about the numerical error of a waveform or of a derived observable.

A coarse-minus-fine difference measures how far a quantity moved between resolutions; it is not a
bound on the error of the finest level.  The response library's estimates are Richardson-type
estimates conditional on the asymptotic range (docs/METHOD.md); so are these.  Nothing here is a
rigorous error bound, and a missing estimate is never treated as zero.

Waveform evidence (per window, RMS form on the common grid):

* ``CONVERGED``: three levels, d_cm > d_mf > 0, observed order within ORDER_BAND of the declared order;
  estimate = 1.25 d_mf / (2^p - 1) (the library's rule);
* ``NON_ASYMPTOTIC``: three distinguishable levels whose differences do not show the declared order
  (non-monotone, or order outside the band); estimate = max(d_cm, d_mf), a conservative indicator;
* ``UNQUANTIFIED``: fewer than three finite levels, or levels indistinguishable from roundoff (the order
  and the error are unidentifiable; no zero estimate is inferred).

Residual composition (docs: the BH reference is a separate run at matched resolution, so equal nominal
spacing is not evidence of cancelling errors): e_res = max(e_ECO + e_BH, e_r), with e_r the estimate of
the residual's own level sequence.  The QH observable is the stored correction, computed directly; its
own level sequence is graded (the record = stage + correction exactly).  The library's non-subdominant
control differences (BS background sampling, QH Fourier settings) are added as a separate term.

Scalar observables get an uncertainty only from their own values on the three levels, in their own
units (``scalar_uncertainty``); a waveform estimate is never copied into a frequency, delay or ratio.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

from . import rules

CONVERGED = "CONVERGED"
NON_ASYMPTOTIC = "NON_ASYMPTOTIC"
UNQUANTIFIED = "UNQUANTIFIED"
QUANTIFIED = (CONVERGED, NON_ASYMPTOTIC)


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

    ``scale`` is the size of the quantity used for the roundoff test (default: norm of the finest level).
    """
    vals = list(values)
    if len(vals) != 3:
        return Ladder(UNQUANTIFIED, None, reason=f"{len(vals)} levels; three are required")
    if any(v is None for v in vals):
        return Ladder(UNQUANTIFIED, None, reason="undefined on a level")
    arr = [np.atleast_1d(np.asarray(v, dtype=float)) for v in vals]
    if any(a.shape != arr[0].shape for a in arr):
        raise ValueError("levels must share one grid")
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
                      "fine levels agree to roundoff; the coarse-medium difference is used (conservative)")
    if d_cm > d_mf:
        p = math.log(d_cm / d_mf) / math.log(ratio)
        if abs(p - p_decl) <= rules.ORDER_BAND:
            est = rules.SAFETY_3LEVEL * d_mf / (ratio ** p - 1.0)
            return Ladder(CONVERGED, est, d_cm, d_mf, p, "observed order within the declared band")
        return Ladder(NON_ASYMPTOTIC, max(d_cm, d_mf), d_cm, d_mf, p,
                      f"observed order {p:.2f} outside {p_decl}+-{rules.ORDER_BAND}; level spread used (conservative)")
    return Ladder(NON_ASYMPTOTIC, max(d_cm, d_mf), d_cm, d_mf, None,
                  "differences do not decrease; level spread used (conservative)")


@dataclass(frozen=True)
class ScalarEvidence:
    """Numerical uncertainty of one scalar observable from its three level values."""
    state: str
    sigma: Optional[float]
    values: tuple
    p_obs: Optional[float]
    reason: str

    def as_dict(self) -> dict:
        return {"state": self.state, "sigma_num": self.sigma, "levels": list(self.values), "p_obs": self.p_obs,
                "reason": self.reason}


def scalar_uncertainty(values: Sequence, p_decl: float, ratio: float = 2.0) -> ScalarEvidence:
    """Ladder applied to a scalar evaluated on (coarse, medium, fine); sigma in the observable's units."""
    vals = tuple(None if v is None else float(v) for v in values)
    if any(v is None or not math.isfinite(v) for v in vals):
        return ScalarEvidence(UNQUANTIFIED, None, vals, None, "undefined or non-finite on a level")
    lad = ladder(vals, p_decl, ratio, scale=abs(vals[-1]), norm=lambda x: float(abs(x[0])))
    return ScalarEvidence(lad.state, lad.estimate, vals, lad.p_obs, lad.reason)


@dataclass
class WindowEvidence:
    """Numerical floor of the residual observable in one window (RMS form)."""
    window: str
    state: str
    e_rms: Optional[float]
    e_residual_own: Optional[float]
    e_members: Optional[float]
    e_controls: float
    signal_rms: float
    p_obs_residual: Optional[float]
    reason: str
    detail: dict = field(default_factory=dict)

    @property
    def quantified(self) -> bool:
        return self.state in QUANTIFIED and self.e_rms is not None

    @property
    def snr_num(self) -> Optional[float]:
        """Signal RMS over the numerical floor (RMS); None when unquantified."""
        return None if not self.quantified else self.signal_rms / self.e_rms

    @property
    def resolved(self) -> Optional[bool]:
        """True if the residual exceeds K_FLOOR x its floor, False if not, None if the floor is unknown."""
        if not self.quantified:
            return None
        return self.signal_rms >= rules.K_FLOOR * self.e_rms

    def as_dict(self) -> dict:
        return {"window": self.window, "state": self.state, "e_rms": self.e_rms,
                "e_residual_own_rms": self.e_residual_own, "e_members_rms": self.e_members,
                "e_controls_rms": self.e_controls, "signal_rms": self.signal_rms,
                "snr_num": self.snr_num, "resolved": self.resolved, "p_obs_residual": self.p_obs_residual,
                "reason": self.reason, **self.detail}


LIBRARY_WINDOW_FOR = {"P": "prompt", "PR": "prompt", "R": "ringdown", "L": "late", "L1": "late", "L2": "late",
                      "F": "full"}


def window_mask(t: np.ndarray, name: str) -> np.ndarray:
    lo, hi, closed = rules.WINDOWS[name]
    return (t >= lo) & ((t <= hi) if closed else (t < hi))


def controls_rms(entry, name: str) -> float:
    """The library's non-subdominant control differences in the window, as an RMS (conservative).

    The library reports them as L2 = sqrt(trapezoid(y^2)) over its own window; the L2 over a sub-window is
    at most that, so dividing by sqrt(length of the analysis window) over-estimates the RMS."""
    lib = entry.library_windows["observable_resolution"].get(LIBRARY_WINDOW_FOR[name])
    if not lib:
        return 0.0
    lo, hi, _ = rules.WINDOWS[name]
    return float(lib.get("non_subdominant_controls_L2") or 0.0) / math.sqrt(hi - lo)


def window_evidence(entry, name: str, bounds: Optional[tuple] = None) -> WindowEvidence:
    """Floor of the residual observable of an entry in a window (composition rules in the module doc).
    ``bounds`` = (lo, hi) gives a custom half-open window; its controls are taken from ``name``."""
    m = window_mask(entry.t, name) if bounds is None else (entry.t >= bounds[0]) & (entry.t < bounds[1])
    res = [r[m] for r in entry.res]
    p_res = entry.declared_order["residual"]
    own = ladder(res, p_res)
    signal = float(np.sqrt(np.mean(res[2] ** 2)))
    ctrl = controls_rms(entry, name)
    detail = {"n_samples": int(m.sum()), "own_state": own.state, "own_reason": own.reason}
    if entry.residual_source == "STORED_CORRECTION":
        if not own.quantified:
            return WindowEvidence(name, UNQUANTIFIED, None, None, None, ctrl, signal, own.p_obs,
                                  "stored correction levels: " + own.reason, detail)
        e = own.estimate + ctrl
        return WindowEvidence(name, own.state, e, own.estimate, None, ctrl, signal, own.p_obs,
                              "stored correction graded on its own levels (record = stage + correction exactly)"
                              + ("; library control differences added" if ctrl else ""), detail)
    eco = ladder([y[m] for y in entry.eco], entry.declared_order["eco"])
    bh = ladder([y[m] for y in entry.bh], entry.declared_order["bh"])
    detail.update(eco_state=eco.state, bh_state=bh.state, eco_p_obs=eco.p_obs, bh_p_obs=bh.p_obs)
    if not (eco.quantified and bh.quantified):
        return WindowEvidence(name, UNQUANTIFIED, None, own.estimate, None, ctrl, signal, own.p_obs,
                              "a member (ECO or BH) is UNQUANTIFIED: the residual floor is unknown, not small", detail)
    members = eco.estimate + bh.estimate
    weaker = CONVERGED if (eco.state == bh.state == CONVERGED and own.state in (CONVERGED,)) else NON_ASYMPTOTIC
    e_own = own.estimate if own.quantified else None
    e = max(members, e_own or 0.0) + ctrl
    return WindowEvidence(name, weaker, e, e_own, members, ctrl, signal, own.p_obs,
                          "max(e_ECO + e_BH, e_residual) + controls: matched-resolution reference, no cancellation credited",
                          detail)


def all_windows(entry, names=("P", "R", "PR", "L", "L1", "L2", "F")) -> dict:
    return {n: window_evidence(entry, n) for n in names}


def combine(*sigmas) -> Optional[float]:
    """Linear sum of uncertainty terms (conservative); None if any term is unknown."""
    if any(s is None or not math.isfinite(s) for s in sigmas):
        return None
    return float(sum(sigmas))
