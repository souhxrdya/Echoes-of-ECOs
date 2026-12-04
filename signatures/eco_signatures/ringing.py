"""Late-time ringing: damped exponentials extracted from a late signal by the matrix-pencil method.

This is the waveform route to frequencies and damping rates, independent of the library's mode solver (which
works in the complex frequency plane).  The late signal is modelled as y(t) = Re sum_k a_k e^{-i omega_k (t-190)}
with Im(omega_k) < 0 (project convention), fitted by the matrix pencil (Hua & Sarkar 1990) on a decimated grid.

Fit window.  It starts at the first pre-declared start time and ends where the signal, measured *locally*, stops
exceeding MP_FLOOR_FACTOR times its own pointwise numerical floor: the local amplitude is the crest envelope
(running maximum of |y| over one carrier period) and the floor is the partial pointwise evidence.local_floor of the
same signal over the late window L (refinement estimate, actual control differences, interpolation), undefined
(NaN) where a term cannot be formed.  The end is the last sample of the first contiguous above-threshold stretch
after the start (a later re-crossing does not extend it); the stretch also ends at the first sample whose floor is
undefined, zero or non-finite (FLOOR_UNKNOWN_SAMPLE), so an unknown floor is never read as signal or as noise.  The
floor state is graded on the realized fit window [start, end] (ErrorWaveforms.over), not on the whole of L: an
undefined floor after the end no longer voids the extraction, and the late-window state and its undefined spans are
stored with the window.  The end, its reason and its margin (crest / threshold) are stored, and shortened ends are
method variants.  (An earlier version used a non-local, circular Hilbert envelope against a window-RMS floor: at
GS 0.44 it ended the ECO/BH fits at 499.94 M where the local crest was ~1.3e-7, three orders below its threshold.)
An undefined floor at the start, or one that cuts the window below the minimum span, gives FLOOR_UNKNOWN: a failed
search, never NO_SIGNAL (which is a completed search, on a defined floor, that found the signal below threshold).

Candidates are selected once, in the production run (fine level, first start, production settings): a component
is a candidate when its own envelope |a_k| e^{Im w_k (t - t0)} reaches MP_CANDIDATE_SNR x the pointwise floor
somewhere in the window.  (The earlier cut at 1e-3 of each run's own dominant component, applied per run before
the stability test, removed faster-decaying poles from the late-start runs and then rejected them everywhere:
WH 2.02 odd-3, WH 2.05 even-2.)

Stability.  A candidate is reported only if every run (each start variant on each resolution level) has a component
assigned to it one-to-one (Hungarian on relative distance) that lies within MP_STABLE_REL in Re and MP_IM_STABLE_*
in Im of it and whose complex amplitude at the run's start agrees within MP_AMP_STABLE_REL (sign and phase
included).  Rejected candidates are kept with the reason (NOT_FOUND, AMPLITUDE_INCONSISTENT, SHARED_MATCH: the only
admissible component went to another candidate), as are production components BELOW_CANDIDATE_FLOOR.  Components
with Re w < TAIL_RE_MAX are flagged ``tail_like``: approximants of the power-law tail, never poles (excluded from the
mode comparison, from BH-likeness and from ``find``).

Uncertainties.  Refinement: the level spread at the production settings, graded with the analysed signal's own
declared order, separately for Re and Im of omega and of the complex amplitude a(T_REF) (the roundoff test refers to
the size of the complex quantity, since one part can be small while the quantity is not).  Method: the spread over
the start variants on the fine level and, with ``variants``, over the method variants (window end shortened by
MP_END_VARIANTS, decimation MP_DT_VARIANTS, rank thresholds MP_RANK_VARIANTS, order caps MP_ORDER_VARIANTS), each
assigned one-to-one with the same frequency and amplitude test; a method variant that loses a component makes its
method term unknown (method_basis METHOD_VARIANT_LOST, the variants listed; the spread over the variants that kept it
is kept as a descriptive number), since the lost variant's deviation is not zero but unknown.
Control sensitivity is evaluated on the actual control-difference records (signatures.py, ``track``).  None of
these is a bound; a NON_ASYMPTOTIC refinement value (sigma_kind DESCRIPTIVE_SPREAD) is a descriptive level spread,
not an uncertainty (below).  The remainder after the stable poles (fine level, production window) is reported with
its local signal-to-floor ratio and sign-change rate, so a resolved non-oscillatory late remainder (the tail) is
visible.

Decisions on a component (one rule, evidence.decide).  Every comparison of a component's Re or Im with a target (a
verified library pole in ``compare_with_modes``; a frequency in ``tolerance``, ``is_bh_like`` and ``find``) is decided
per axis by ``decide_axis``: with a CONVERGED refinement ladder (ESTIMATE) its Richardson-type estimate is added to the
other terms (method, the control sensitivity when ASSESSED, the pole's sigma_num) and the fine value is tested; with a
NON_ASYMPTOTIC ladder (LEVELS) the descriptive spread stays in the record but enters no uncertainty: the component's
value on each refinement level (coarse, medium, fine) is compared with the same target using the other terms alone,
and an outcome that changes with resolution is LEVEL_DEPENDENT (not decisive); an UNQUANTIFIED ladder or an unknown
term decides nothing (never zero).  "Component at a frequency" (``likeness``: BH-likeness, ``find``, ``near``) is
WITHIN / BEYOND / LEVEL_DEPENDENT / UNQUANTIFIED: decided on the fine value when both ladders are CONVERGED and on each
refinement level otherwise (an UNQUANTIFIED ladder with its levels included: never more decisive than a NON_ASYMPTOTIC
one); an unknown term leaves the tolerance open above the registered disc radius, so a value outside the radius is
then undecided, never BEYOND, and missing levels decide nothing (UNQUANTIFIED).  ``find`` returns WITHIN components
only; ``near`` keeps the three readings apart (FOUND / UNDECIDED / NOT_FOUND).  ``component_sigma`` is therefore a number only for a CONVERGED ladder ((None,
"LEVELS") for a NON_ASYMPTOTIC one) and ``component_terms`` gives the non-refinement terms.  The other decisions here
(stability and candidate gates, window end, remainder, injection recovery) use relative gates and the pointwise
waveform floor, not scalar ladders.

Absence statements are limited by an injection calibration (``recoverability``): a component is "not recovered
above A_thr", where A_thr is the smallest injected amplitude this method recovers at every tested phase in that
signal and in the uninjected signal's own realized window (same end, same floor state), never "absent".  Extracted components are compared with verified
library poles by one-to-one assignment, never by index, and with the Schwarzschild l = 2 fundamental mode only as
"BH-like or not" (no overtone identification).
"""
from __future__ import annotations

import cmath
import math
from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.optimize import linear_sum_assignment

from . import rules
from .evidence import (ASSESSED, BEYOND, ESTIMATE, LEVEL_DEPENDENT, LEVELS, NON_ASYMPTOTIC, UNQUANTIFIED, WITHIN,
                       ScalarEvidence, combine, decide, decision_sigma, ladder, ladder_levels, refinement_mode,
                       within_rule)

BH_QNM = complex(0.3736716844, -0.0889623157)   # Schwarzschild l = 2, n = 0 (Leaver); RESULTS.md section 2
T_REF = rules.WINDOWS["L"][0]                    # reference time of complex amplitudes (start of L, 190 M)
HARD_END = rules.WINDOWS["L"][1]                 # no fit window extends past the late window (500 M)
CARRIER = 2 * math.pi / 0.37                     # local-envelope width (one period near the band centre)
END_VARIANTS = (0.0,) + tuple(rules.MP_END_VARIANTS)    # window end shortened by these amounts (method variants)
DT_VARIANTS = tuple(rules.MP_DT_VARIANTS)               # decimation variants (production MP_DT)
RANK_VARIANTS = tuple(rules.MP_RANK_VARIANTS)           # SVD rank thresholds (production MP_SV_REL)
ORDER_VARIANTS = tuple(rules.MP_ORDER_VARIANTS)         # order caps (production MP_MAX_ORDER)
ORDER_KEY = {"res": "residual", "eco": "eco", "bh": "bh"}
_FAR = 1e6                                              # cost of an inadmissible pair in the assignments


@dataclass
class Component:
    omega: complex
    amp: complex          # complex amplitude of e^{-i omega (t - t0)} (real-signal pair folded: x2)
    t0: float

    @property
    def amplitude(self) -> float:
        return abs(self.amp)

    def at(self, t: float) -> complex:
        return self.amp * np.exp(-1j * self.omega * (t - self.t0))


def matrix_pencil(y: np.ndarray, dt: float, t0: float, max_order: int = rules.MP_MAX_ORDER,
                  sv_rel: float = rules.MP_SV_REL) -> tuple:
    """Damped exponentials of a real uniformly sampled signal.  Returns (components, rel. fit residual)."""
    y = np.asarray(y, float)
    N = y.size
    L = N // 3
    if L < 4:
        raise ValueError("window too short for the matrix pencil")
    Y = np.lib.stride_tricks.sliding_window_view(y, L + 1)          # (N - L) x (L + 1) Hankel
    _, s, Vh = np.linalg.svd(Y, full_matrices=False)
    M = max(int(min(2 * max_order, np.sum(s > sv_rel * s[0]))), 1)
    V = Vh.conj().T[:, :M]
    A = np.linalg.pinv(V[:-1, :]) @ V[1:, :]
    z = np.linalg.eigvals(A)
    z = z[np.abs(z) > 1e-12]
    Z = np.vander(z, N, increasing=True).T                          # N x M
    h, *_ = np.linalg.lstsq(Z, y.astype(complex), rcond=None)
    fit = (Z @ h).real
    rel = float(np.sqrt(np.mean((fit - y) ** 2)) / max(np.sqrt(np.mean(y ** 2)), 1e-300))
    comps = []
    for zi, hi in zip(z, h):
        w = 1j * np.log(zi) / dt                                      # e^{-i w t} = z^k, t = k dt
        if w.real > 1e-6:
            comps.append(Component(complex(w), complex(2 * hi), t0))   # fold the conjugate partner
        elif abs(w.real) <= 1e-6:
            comps.append(Component(complex(w), complex(hi), t0))
    return comps, rel


def crest(y: np.ndarray, width: int) -> np.ndarray:
    return maximum_filter1d(np.abs(np.asarray(y, float)), size=max(int(width) | 1, 1), mode="nearest")


def _floor_terms(ew) -> frozenset:
    """The terms besides refinement that error waveforms put into a floor (controls, interpolation), as assessed on
    their window."""
    return frozenset(k for k in ("controls", "interpolation") if ew[1].get(k))


def _worse(a: str, b: str) -> str:
    order = ("COMPLETE", "REFINEMENT_ONLY", "UNQUANTIFIED")
    return max(a, b, key=lambda s: order.index(s) if s in order else len(order))


def end_detail(t: np.ndarray, y: np.ndarray, floor_local: np.ndarray, start: float, hard_end: float,
               width: int) -> dict:
    """Fit-window end: the last sample of the first contiguous stretch from ``start`` on where the local crest
    amplitude of y (running max over ``width`` samples) is at least MP_FLOOR_FACTOR x the pointwise floor (both
    local; no Hilbert transform, no last crossing).  A floor sample that is zero or non-finite is unknown and ends
    the stretch.  Returns the end, its reason (BELOW_THRESHOLD, FLOOR_UNKNOWN_SAMPLE, HARD_END,
    BELOW_THRESHOLD_AT_START, FLOOR_UNKNOWN_AT_START) and the margin crest / threshold at the end (>= 1)."""
    fl = np.asarray(floor_local, float)
    known = np.isfinite(fl) & (fl > 0)
    cr = crest(y, width)
    thr = rules.MP_FLOOR_FACTOR * np.where(known, fl, np.nan)
    with np.errstate(invalid="ignore"):
        ok = known & (cr >= np.where(known, thr, np.inf))
    idx = np.flatnonzero((t >= start) & (t <= hard_end))
    out = {"threshold_factor": rules.MP_FLOOR_FACTOR, "hard_end": float(hard_end), "start": float(start)}
    if idx.size == 0 or not ok[idx[0]]:
        why = "FLOOR_UNKNOWN_AT_START" if (idx.size and not known[idx[0]]) else "BELOW_THRESHOLD_AT_START"
        return {**out, "end": float(start), "reason": why, "margin_at_end": None, "min_margin": None,
                "crest_over_floor_after_end": None}
    bad = idx[~ok[idx]]
    if bad.size:
        k = int(bad[0] - 1)
        why = "BELOW_THRESHOLD" if known[bad[0]] else "FLOOR_UNKNOWN_SAMPLE"
        after = float(cr[bad[0]] / fl[bad[0]]) if known[bad[0]] else None
    else:
        k, why, after = int(idx[-1]), "HARD_END", None
    seg = slice(int(idx[0]), k + 1)
    return {**out, "end": float(t[k]), "reason": why, "margin_at_end": float(cr[k] / thr[k]),
            "min_margin": float(np.min(cr[seg] / thr[seg])), "crest_over_floor_after_end": after}


def fit_end(t: np.ndarray, y: np.ndarray, floor_local: np.ndarray, start: float, hard_end: float,
            width: int) -> float:
    """The fit-window end time of ``end_detail``."""
    return end_detail(t, y, floor_local, start, hard_end, width)["end"]


def _close(a: complex, b: complex) -> bool:
    re_ok = abs(a.real - b.real) <= rules.MP_STABLE_REL * abs(b.real)
    im_ok = abs(a.imag - b.imag) <= max(rules.MP_IM_STABLE_REL * abs(b.imag), rules.MP_IM_STABLE_ABS)
    return re_ok and im_ok


def _fit(t, y, lo, hi, dt_mp, sv_rel=rules.MP_SV_REL, max_order=rules.MP_MAX_ORDER):
    """Matrix pencil of y on [lo, hi] decimated to dt_mp: (every component with Im w < 0, relative fit residual).
    No amplitude cut: candidates are selected once, against the floor, in ``extract``."""
    step = max(int(round(dt_mp / (t[1] - t[0]))), 1)
    m = (t >= lo) & (t <= hi)
    tt, yy = t[m][::step], np.asarray(y)[m][::step]
    comps, rel = matrix_pencil(yy, tt[1] - tt[0], tt[0], max_order=max_order, sv_rel=sv_rel)
    return [c for c in comps if c.omega.imag < 0], rel


def _amps(comps, t: float) -> np.ndarray:
    return np.array([c.amp * np.exp(-1j * c.omega * (t - c.t0)) for c in comps], complex)


def _assign(cands, comps, t_cmp: float) -> tuple:
    """One-to-one assignment of a run's components to candidates (Hungarian on relative distance).  A pair is
    admissible only if the frequencies agree (Re within MP_STABLE_REL, Im within max(MP_IM_STABLE_REL |Im|,
    MP_IM_STABLE_ABS), as ``_close``) and the complex amplitudes at ``t_cmp`` agree within MP_AMP_STABLE_REL of the
    candidate's.  Returns ({candidate index: component}, {candidate index: reason it has none})."""
    n, m = len(cands), len(comps)
    if n == 0:
        return {}, {}
    if m == 0:
        return {}, {i: "NOT_FOUND" for i in range(n)}
    wc = np.array([c.omega for c in cands])[:, None]
    wd = np.array([d.omega for d in comps])[None, :]
    near = ((np.abs(wd.real - wc.real) <= rules.MP_STABLE_REL * np.abs(wc.real)) &
            (np.abs(wd.imag - wc.imag) <= np.maximum(rules.MP_IM_STABLE_REL * np.abs(wc.imag), rules.MP_IM_STABLE_ABS)))
    ac, ad = _amps(cands, t_cmp)[:, None], _amps(comps, t_cmp)[None, :]
    with np.errstate(invalid="ignore", over="ignore"):
        ok = near & (np.abs(ac) > 0) & (np.abs(ad - ac) <= rules.MP_AMP_STABLE_REL * np.abs(ac))
    cost = np.where(ok, np.abs(wd - wc) / np.abs(wc), _FAR)
    ri, ci = linear_sum_assignment(cost)
    pairs = {int(i): comps[int(j)] for i, j in zip(ri, ci) if ok[i, j]}
    why = {i: ("NOT_FOUND" if not near[i].any() else "AMPLITUDE_INCONSISTENT" if not ok[i].any() else "SHARED_MATCH")
           for i in range(n) if i not in pairs}
    return pairs, why


def _graded(values, p: float, scale: float, ratio: float = 2.0) -> ScalarEvidence:
    """Refinement uncertainty of one part of a complex scalar from its three level values (evidence.ladder at the
    declared order ``p``), with the roundoff test referred to ``scale``, the size of the complex quantity."""
    vals = tuple(None if v is None else float(v) for v in values)
    if any(v is None or not math.isfinite(v) for v in vals):
        return ScalarEvidence(UNQUANTIFIED, None, vals, None, "undefined or non-finite on a level")
    lad = ladder(vals, p, ratio, scale=float(scale), norm=lambda x: float(abs(x[0])))
    return ScalarEvidence(lad.state, lad.estimate, vals, lad.p_obs, lad.reason)


@dataclass
class RingingResult:
    status: str                          # OK, NOT_MODE_DOMINATED, NO_SIGNAL, FLOOR_UNKNOWN
    window: tuple
    signal: str = "res"
    floor_state: str = "UNQUANTIFIED"
    stable: List[dict] = field(default_factory=list)
    fit_residual: Optional[float] = None
    runs: List[dict] = field(default_factory=list)
    note: str = ""
    window_end: dict = field(default_factory=dict)
    rejected: List[dict] = field(default_factory=list)
    method_variants: List[dict] = field(default_factory=list)
    remainder: Optional[dict] = None
    floor: Optional[np.ndarray] = field(default=None, repr=False)   # the pointwise floor the extraction used

    def as_dict(self) -> dict:
        return {"status": self.status, "signal": self.signal, "window": list(self.window),
                "floor_state": self.floor_state, "stable_components": self.stable,
                "fit_relative_residual": self.fit_residual, "note": self.note,
                "runs": [{k: v for k, v in r.items() if k != "components"} for r in self.runs],
                "window_end": self.window_end, "rejected_candidates": self.rejected,
                "method_variants": self.method_variants, "unmodelled_remainder": self.remainder,
                "rules": {"candidate_snr": rules.MP_CANDIDATE_SNR, "amp_stable_rel": rules.MP_AMP_STABLE_REL,
                          "fit_residual_max": rules.MP_FIT_RESIDUAL_MAX, "tail_re_max": rules.TAIL_RE_MAX}}


def _remainder(t, y, floor, comps, lo, hi, width) -> dict:
    """What the stable poles leave on the fine level in [lo, hi]: max crest / floor, rel. RMS, and the sign-change
    rate where the remainder is resolved (>= MP_CANDIDATE_SNR x floor); oscillatory when that rate exceeds a
    sinusoid's at TAIL_RE_MAX (100 TAIL_RE_MAX / pi per 100 M)."""
    m = (t >= lo) & (t <= hi)
    tw, yw = t[m], np.asarray(y, float)[m]
    rem = yw - np.sum([c.at(tw).real for c in comps], axis=0) if comps else yw.copy()
    fl = np.asarray(floor, float)[m]
    known = np.isfinite(fl) & (fl > 0)
    ratio = np.where(known, crest(rem, width) / np.where(known, fl, 1.0), np.nan)
    res = known & (ratio >= rules.MP_CANDIDATE_SNR)
    out = {"basis": "fine level, production window, after the stable non-tail components",
           "max_crest_over_floor": None if not known.any() else float(np.nanmax(ratio)),
           "t_at_max": None if not known.any() else float(tw[int(np.nanargmax(ratio))]),
           "relative_rms": float(np.sqrt(np.mean(rem ** 2)) / max(np.sqrt(np.mean(yw ** 2)), 1e-300)),
           "resolved_fraction": float(res.mean()) if res.size else None,
           "sign_changes_per_100M": None, "oscillatory": None}
    pair = res[:-1] & res[1:]
    if pair.any():
        rate = float(np.sum(pair & (np.sign(rem[:-1]) != np.sign(rem[1:]))) / (pair.sum() * (tw[1] - tw[0])) * 100)
        out.update(sign_changes_per_100M=rate, oscillatory=bool(rate > 100 * rules.TAIL_RE_MAX / math.pi))
    return out


def extract(entry, a_ref: float, starts: Sequence[float] = rules.MP_STARTS, hard_end: float = HARD_END,
            signal: str = "res", data=None, floor=None, variants: bool = True, end: Optional[float] = None,
            floor_state: Optional[str] = None) -> RingingResult:
    """Stable damped exponentials of ``signal`` ("res", "eco" or "bh") of an entry (see the module doc).
    ``data`` (3 x n levels) and ``floor`` (pointwise array, labelled ``floor_state``) override the entry's own, for
    injections; ``end`` fixes the window end (injections are analysed in the uninjected signal's window).

    The entry's own floor is the pointwise floor of the late window with undefined samples kept as NaN
    (``local_floor(..., partial=True)``): the window end rule stops at the first sample whose floor is undefined
    (FLOOR_UNKNOWN_SAMPLE), so every floor value the fit and its candidate test use is defined, and ``floor_state`` is
    graded on the realized fit window [start, end] (``ErrorWaveforms.over``), not on samples the fit never reaches;
    ``window_end`` records the late window's own state and undefined spans.  An undefined floor at the start, or one
    that cuts the window below the minimum span, is FLOOR_UNKNOWN (a failed search), never NO_SIGNAL.

    One term set for the floor and its label: a term (controls, interpolation) that the late-window floor leaves out
    because it is undefined somewhere in L, but that is defined on the realized window, is added to the floor and the
    end rule rerun (an added term only raises the floor, so the end only moves earlier and terms only become defined);
    this repeats until the term set is stable, so ``floor_state`` grades exactly the terms in the floor that the end
    rule, the candidate test and the remainder used (``window_end``: floor_terms, floor_rebuilt_on_realized_window).
    The floor itself is returned (``floor``) for the injections of ``recoverability``."""
    from .evidence import error_waveforms, floor_of
    t = entry.t
    data = {"res": entry.res, "eco": entry.eco, "bh": entry.bh}[signal] if data is None else data
    width = int(round(CARRIER / (t[1] - t[0])))
    ew, lf = None, None
    if floor is None:
        ew = error_waveforms(entry, signal, "L")
        lf = floor_of(ew, width, partial=True)
        if lf.total is None:
            return RingingResult("FLOOR_UNKNOWN", (starts[0], hard_end), signal, lf.state,
                                 note="no quantified pointwise floor for this signal")
        floor, fstate = lf.total, lf.state
    else:
        fstate = floor_state or "SUPPLIED"
    floor = np.asarray(floor, float)
    wend = end_detail(t, data[2], floor, starts[0], hard_end, width)
    fixed = end is not None
    if fixed:
        wend = {**wend, "end_by_floor_rule": wend["end"], "end": float(end), "reason": "FIXED"}
    end = wend["end"]
    if ew is not None:
        ew_f, rebuilt, ew_r = ew, 0, None
        while end > starts[0]:
            ew_r = ew.over(starts[0], end)
            if _floor_terms(ew_r) <= _floor_terms(ew_f) or rebuilt >= 8:
                break
            ew_f, rebuilt = ew_r, rebuilt + 1                  # a term defined on the realized window: add it
            floor = np.asarray(floor_of(ew_f, width, partial=True).total, float)
            if not fixed:
                wend = end_detail(t, data[2], floor, starts[0], hard_end, width)
                end = wend["end"]
        if ew_r is None:
            fstate = lf.state
        else:
            # never COMPLETE with a term left out of the floor (only reachable at the rebuild cap)
            fstate = ew_r[0] if _floor_terms(ew_r) <= _floor_terms(ew_f) else _worse(ew_r[0], "REFINEMENT_ONLY")
        gs = (ew if ew_r is None else ew_r)[2]
        wend = {**wend, "floor_state_graded_on": [float(starts[0]), float(end)], "floor_state_late_window": lf.state,
                "floor_undefined_spans_late_window": lf.states.get("floor_undefined_spans"),
                "floor_terms": sorted(_floor_terms(ew_f)), "floor_rebuilt_on_realized_window": rebuilt,
                # the refinement term's grade on the realized window (re-audit I2-F1): DESCRIPTIVE_SPREAD where a
                # segment is NON_ASYMPTOTIC (a level difference, not a bound)
                "floor_refinement_state": gs.get("refinement"), "floor_refinement_term": gs.get("refinement_term")}
    unknown_end = wend.get("reason") in ("FLOOR_UNKNOWN_AT_START", "FLOOR_UNKNOWN_SAMPLE")
    starts = [s for s in starts if end - s >= rules.MP_MIN_SPAN]
    if len(starts) < rules.MP_MIN_STARTS:
        if unknown_end:
            return RingingResult("FLOOR_UNKNOWN", (rules.MP_STARTS[0], end), signal, UNQUANTIFIED, window_end=wend,
                                 note=f"the pointwise floor is undefined from {end:.1f} M on ({wend['reason']}): "
                                      "the window is cut by an unknown floor, not by the signal")
        return RingingResult("NO_SIGNAL", (rules.MP_STARTS[0], end), signal, fstate, window_end=wend,
                             note=f"signal above {rules.MP_FLOOR_FACTOR:g}x its local floor only until {end:.1f} M",
                             floor=floor)
    s0 = starts[0]
    runs = []
    for lv in range(3):
        for s in starts:
            comps, rel = _fit(t, data[lv], s, end, rules.MP_DT, rules.MP_SV_REL)
            runs.append({"level": lv, "start": s, "end": end, "dt": rules.MP_DT, "sv_rel": rules.MP_SV_REL,
                         "max_order": rules.MP_MAX_ORDER, "n_components": len(comps), "fit_rel_residual": rel,
                         "components": comps})
    prod = next(r for r in runs if r["level"] == 2 and r["start"] == s0)
    # candidates: once, in the production run, against the pointwise floor (no per-run relative cut)
    win = (t >= s0) & (t <= end)
    fw, tw = floor[win], t[win]
    kn = np.isfinite(fw) & (fw > 0)
    cands, below = [], []
    for c in prod["components"]:
        q = (float(np.max(abs(c.amp) * np.exp(c.omega.imag * (tw[kn] - c.t0)) / fw[kn])) if kn.any() else None)
        (cands if (q is not None and q >= rules.MP_CANDIDATE_SNR) else below).append((c, q))
    cands.sort(key=lambda x: -abs(x[0].at(T_REF)))
    C = [c for c, _ in cands]
    hits = [[None] * len(runs) for _ in C]
    fails = [[] for _ in C]
    for k, r in enumerate(runs):
        pairs, why = _assign(C, r["components"], r["start"])
        r["n_matched_candidates"] = len(pairs)
        for i, d in pairs.items():
            hits[i][k] = d
        for i, reason in why.items():
            fails[i].append({"level": r["level"], "start": r["start"], "reason": reason})
    keep = [i for i in range(len(C)) if not fails[i]]
    S = [C[i] for i in keep]
    method = []
    if variants:
        specs = [(f"end-{de:g}", dict(hi=end - de)) for de in END_VARIANTS[1:] if end - de - s0 >= rules.MP_MIN_SPAN]
        specs += [(f"dt{v:g}", dict(dt_mp=v)) for v in DT_VARIANTS]
        specs += [(f"rank{v:g}", dict(sv_rel=v)) for v in RANK_VARIANTS]
        specs += [(f"order{v}", dict(max_order=v)) for v in ORDER_VARIANTS]
        for name, kw in specs:
            a = {"hi": end, "dt_mp": rules.MP_DT, "sv_rel": rules.MP_SV_REL, "max_order": rules.MP_MAX_ORDER, **kw}
            comps, rel = _fit(t, data[2], s0, a["hi"], a["dt_mp"], a["sv_rel"], a["max_order"])
            pairs, _ = _assign(S, comps, s0)
            method.append({"name": name, **a, "n_components": len(comps), "fit_rel_residual": rel, "pairs": pairs})
    p = entry.declared_order[ORDER_KEY[signal]]
    ratio = float(getattr(entry, "ratio", 2.0) or 2.0)
    k0 = {lv: next(k for k, r in enumerate(runs) if r["level"] == lv and r["start"] == s0) for lv in range(3)}
    stable = []
    for j, i in enumerate(keep):
        c, q = cands[i]
        lv = [hits[i][k0[x]] for x in range(3)]
        ev_re = _graded([b.omega.real for b in lv], p, abs(c.omega), ratio)
        ev_im = _graded([b.omega.imag for b in lv], p, abs(c.omega), ratio)
        a190 = [b.at(T_REF) / a_ref for b in lv]
        ev_ar = _graded([x.real for x in a190], p, abs(a190[2]), ratio)
        ev_ai = _graded([x.imag for x in a190], p, abs(a190[2]), ratio)
        fine = [hits[i][k] for k, r in enumerate(runs) if r["level"] == 2]
        found = [mv["name"] for mv in method if j in mv["pairs"]]
        lost = [mv["name"] for mv in method if j not in mv["pairs"]]
        fine += [mv["pairs"][j] for mv in method if j in mv["pairs"]]
        famp = [b.at(T_REF) / a_ref for b in fine]
        # the spread over the variants that kept the component; with a variant lost the method term is unknown (the
        # lost variant's deviation is not zero but unknown): kept only as a descriptive number
        kept = {"re": float(np.ptp([b.omega.real for b in fine])), "im": float(np.ptp([b.omega.imag for b in fine])),
                "a190": [float(np.ptp([x.real for x in famp])), float(np.ptp([x.imag for x in famp]))]}
        dev = max(abs(hits[i][k].at(r["start"]) - c.at(r["start"])) / abs(c.at(r["start"]))
                  for k, r in enumerate(runs))
        stable.append({"omega": [c.omega.real, c.omega.imag], "quality": c.omega.real / (2 * abs(c.omega.imag)),
                       "decay_time": 1 / abs(c.omega.imag),
                       "tail_like": bool(c.omega.real < rules.TAIL_RE_MAX),
                       "amplitude_at_start_over_A_ref": abs(c.at(T_REF)) / a_ref,
                       "a190_over_A_ref": [a190[2].real, a190[2].imag], "a190_phase": cmath.phase(a190[2]),
                       "a190_re": ev_ar.as_dict(), "a190_im": ev_ai.as_dict(),
                       "a190_sigma_method": [None, None] if lost else kept["a190"],
                       "re": ev_re.as_dict(), "im": ev_im.as_dict(),
                       "sigma_method_re": None if lost else kept["re"],
                       "sigma_method_im": None if lost else kept["im"],
                       "method_spread_over_kept_variants": kept if lost else None,
                       "method_variants_found": [len(found), len(method)],
                       "method_variants_lost": lost,
                       "method_basis": ("METHOD_VARIANT_LOST" if lost else
                                        "START_AND_METHOD_VARIANTS" if variants else "START_VARIANTS_ONLY"),
                       "amplitude_consistency": float(dev), "local_snr_max": q})
    rejected = [{"omega": [c.omega.real, c.omega.imag], "amplitude_at_start_over_A_ref": abs(c.at(T_REF)) / a_ref,
                 "local_snr_max": q, "reason": fails[i][0]["reason"], "first_failed_run": fails[i][0],
                 "n_failed_runs": len(fails[i])} for i, (c, q) in enumerate(cands) if fails[i]]
    rejected += [{"omega": [c.omega.real, c.omega.imag], "amplitude_at_start_over_A_ref": abs(c.at(T_REF)) / a_ref,
                  "local_snr_max": q, "reason": "BELOW_CANDIDATE_FLOOR"} for c, q in below]
    fit_res = prod["fit_rel_residual"]
    status = "OK" if fit_res <= rules.MP_FIT_RESIDUAL_MAX and stable else "NOT_MODE_DOMINATED"
    note = "" if status == "OK" else (f"exponential fit residual {fit_res:.2e} of the signal"
                                      if fit_res > rules.MP_FIT_RESIDUAL_MAX
                                      else "no component stable across starts and levels")
    poles = [c for c in S if c.omega.real >= rules.TAIL_RE_MAX]
    rem = _remainder(t, data[2], floor, poles, s0, end, width)
    mv_out = [{k: v for k, v in mv.items() if k != "pairs"} for mv in method]
    return RingingResult(status, (s0, end), signal, fstate, stable, fit_res, runs, note, wend, rejected, mv_out, rem,
                         floor)


# ------------------------------------------------------------------ uncertainties of a stable component
def component_terms(c: dict, part: str) -> tuple:
    """(u_other, basis): the non-refinement uncertainty of a stable component's Re or Im (``part`` "re"/"im"): the
    method spread, plus the control sensitivity when its controls are ASSESSED and the interpolation term when its
    interp_state is ASSESSED (re-audit I2-F4), summed by evidence.combine.  Basis COMPLETE with both terms,
    REFINEMENT_ONLY without one of them (NOT_ASSESSED / NOT_APPLICABLE / not recorded: the term is left out and the
    basis says so); (None, "LOST_IN_CONTROL") when a control lost the component, (None, UNQUANTIFIED) when the
    interpolation refit lost it or a needed term is missing (method None, an ASSESSED control or interpolation term
    None): unknown, never zero.  The
    refinement term is not part of it: a decision adds a CONVERGED estimate or decides a NON_ASYMPTOTIC ladder on its
    levels (``decide_axis``, evidence.decide)."""
    terms, basis = _terms(c, part)
    return (None, basis) if terms is None else (combine(*terms), basis)


def _terms(c: dict, part: str) -> tuple:
    """((method[, controls][, interpolation]), basis) of ``component_terms`` before summation; (None, reason) when a
    term is unknown."""
    cs, its = c.get("controls_state"), c.get("interp_state")
    if cs == "LOST_IN_CONTROL":
        return None, "LOST_IN_CONTROL"
    if its == "LOST_IN_INTERPOLATION":
        return None, UNQUANTIFIED
    terms = ((c.get(f"sigma_method_{part}"),) + ((c.get(f"sigma_controls_{part}"),) if cs == ASSESSED else ())
             + ((c.get(f"sigma_interp_{part}"),) if its == ASSESSED else ()))
    if combine(*terms) is None:
        return None, UNQUANTIFIED
    return terms, ("COMPLETE" if (cs == ASSESSED and its == ASSESSED) else "REFINEMENT_ONLY")


def component_sigma(c: dict, part: str) -> tuple:
    """(sigma, basis) of a stable component's Re or Im as one uncertainty: the refinement estimate + method, plus the
    control sensitivity when its controls are ASSESSED (``component_terms``, whose basis it carries), only when the
    part's ladder is CONVERGED (a Richardson-type estimate).  A NON_ASYMPTOTIC ladder gives (None, "LEVELS"): its
    sigma_num is a descriptive level spread, never an uncertainty, and a decision on the component is made on its three
    refinement levels (``decide_axis``), not with a sigma.  (None, "LOST_IN_CONTROL") or (None, UNQUANTIFIED) when a term
    is unknown (an UNQUANTIFIED ladder, a missing method or ASSESSED control term)."""
    terms, basis = _terms(c, part)
    if terms is None:
        return None, basis
    lad = c.get(part)
    mode = refinement_mode(lad)
    if mode == LEVELS:
        return None, LEVELS
    s = combine(decision_sigma(lad), *terms) if mode == ESTIMATE else None
    return s, (basis if s is not None else UNQUANTIFIED)


def decide_axis(c: dict, part: str, target: float, extra: Sequence = (), rule=None) -> tuple:
    """(decision, basis): evidence.decide of "the component's Re or Im (``part``) equals ``target``": q = fine value -
    target, q_l = level - target on each refinement level of the part's ladder (the target is the same constant on every
    level), u_other = ``component_terms`` + ``extra`` (e.g. a library pole's sigma_num; None is unknown, never zero).
    CONVERGED ladder: rule(q, u_other + estimate) (ESTIMATE); NON_ASYMPTOTIC: rule(q_l, u_other) on each level, the
    shared state or LEVEL_DEPENDENT (LEVELS); state None when a term is unknown.  ``rule`` defaults to
    evidence.within_rule (WITHIN if |q| <= K_SIG u, else BEYOND); ``basis`` is that of ``component_terms``."""
    u, basis = component_terms(c, part)
    u_other = None if u is None else combine(u, *extra)
    lad = c.get(part)
    lv = ladder_levels(lad)
    target = float(target)
    q = float(c["omega"][0 if part == "re" else 1]) - target
    return decide(rule or within_rule(), q, u_other, [lad], None if lv is None else [x - target for x in lv]), basis


def _missing(c: dict, mode=None) -> list:
    """Why a comparison of ``c`` (with ``mode``) decides nothing: LOST_IN_CONTROL, LOST_IN_INTERPOLATION; a refinement
    ladder that is UNQUANTIFIED, missing or CONVERGED without an estimate (``<part>.sigma_num``) or NON_ASYMPTOTIC without
    three finite levels (``<part>.levels``); a missing method term, or an ASSESSED control or interpolation term without
    a value; the mode's sigma_num.  A NON_ASYMPTOTIC ladder
    with its levels is not missing (it is decided on the levels)."""
    out = ["LOST_IN_CONTROL"] if c.get("controls_state") == "LOST_IN_CONTROL" else []
    if c.get("interp_state") == "LOST_IN_INTERPOLATION":
        out.append("LOST_IN_INTERPOLATION")
    for part in ("re", "im"):
        lad = c.get(part) or {}
        m = refinement_mode(lad)
        if m is None:
            out.append(f"{part}.levels" if lad.get("state") == NON_ASYMPTOTIC else f"{part}.sigma_num")
        elif m == ESTIMATE and decision_sigma(lad) is None:
            out.append(f"{part}.sigma_num")
        if combine(c.get(f"sigma_method_{part}")) is None:
            lost = c.get("method_variants_lost") or []
            out.append(f"sigma_method_{part}" + (f" (method variants lost: {', '.join(lost)})"
                                                 if c.get("method_basis") == "METHOD_VARIANT_LOST" and lost else ""))
        if c.get("controls_state") == ASSESSED and combine(c.get(f"sigma_controls_{part}")) is None:
            out.append(f"sigma_controls_{part}")
        if c.get("interp_state") == ASSESSED and combine(c.get(f"sigma_interp_{part}")) is None:
            out.append(f"sigma_interp_{part}")
    if mode is not None and combine(mode.sigma_num) is None:
        out.append("mode.sigma_num")
    return out


def _tail(c: dict) -> bool:
    return bool(c.get("tail_like", complex(*c["omega"]).real < rules.TAIL_RE_MAX))


def compare_with_modes(stable: Sequence[dict], modes, rejected: Optional[Sequence[dict]] = None) -> List[dict]:
    """One-to-one assignment of verified library poles to stable non-tail components (Hungarian on relative
    distance, gated by MP_STABLE_REL in Re).  Every match records branch_id, state and ``component_index`` (the
    component's index in ``stable``), whatever the state.  Each matched axis (Re, Im) is decided by ``decide_axis``
    (evidence.decide, rule |d| <= K_SIG u) against the mode, with u_other = method + controls + interpolation (each when
    ASSESSED: ``component_terms``) + the mode's sigma_num: ESTIMATE (CONVERGED ladder) adds the component's refinement estimate and tests the fine value;
    LEVELS (NON_ASYMPTOTIC ladder: a descriptive spread, never an uncertainty) tests the component's value on each
    refinement level with u_other alone.  Row states: SEEN_UNQUANTIFIED when an axis decides nothing (a needed term is
    unknown, an UNQUANTIFIED ladder, or the component is LOST_IN_CONTROL: ``missing`` names it, combined_sigma None);
    else TENSION when an axis is BEYOND; else SEEN_LEVEL_DEPENDENT when an axis is LEVEL_DEPENDENT (matched and
    quantified, but the comparison changes with resolution: not decisive); else CONSISTENT.  ``combined_sigma`` = [u_re,
    u_im] as given to the rule (ESTIMATE: refinement + method + controls + interpolation + mode sigma_num; LEVELS: the
    non-refinement terms), ``refinement_mode`` = [mode_re, mode_im], ``level_differences`` = {"re", "im"}: the per-level
    differences a LEVELS decision used (None otherwise).  ``basis`` COMPLETE when the component's control and
    interpolation terms are ASSESSED and included, REFINEMENT_ONLY otherwise, so a TENSION without them is not
    robust.  NOT_SEEN, with the nearest stable component,
    its relative distance and the reason (NO_STABLE_COMPONENT_IN_GATE, GATE_COMPONENT_ASSIGNED_TO_OTHER_MODE, or
    CANDIDATE_REJECTED with the extraction's reasons when ``rejected`` (RingingResult.rejected) is given)."""
    modes = list(modes)
    out = []
    if not modes:
        return out
    poles = [k for k, c in enumerate(stable) if not _tail(c)]
    pairs = {}
    gate_of = lambda w, m: abs(w.real - m.omega.real) <= rules.MP_STABLE_REL * m.omega.real
    if poles:
        W = np.array([complex(*stable[k]["omega"]) for k in poles])[None, :]
        Mw = np.array([m.omega for m in modes])[:, None]
        gate = np.abs(W.real - Mw.real) <= rules.MP_STABLE_REL * Mw.real
        cost = np.where(gate, np.abs(W - Mw) / np.abs(Mw), _FAR)
        ri, ci = linear_sum_assignment(cost)
        pairs = {int(i): poles[int(j)] for i, j in zip(ri, ci) if gate[i, j]}
    for i, mode in enumerate(modes):
        row = {"branch_id": mode.branch_id, "family": mode.family, "mode": [mode.omega.real, mode.omega.imag],
               "mode_sigma_num": mode.sigma_num, "component": None, "component_index": None, "difference": None,
               "combined_sigma": None, "basis": None}
        if i not in pairs:
            near = min(poles, key=lambda k: abs(complex(*stable[k]["omega"]) - mode.omega), default=None)
            in_gate = [k for k in poles if gate_of(complex(*stable[k]["omega"]), mode)]
            rej = [r for r in (rejected or []) if gate_of(complex(*r["omega"]), mode)]
            why = ("GATE_COMPONENT_ASSIGNED_TO_OTHER_MODE" if in_gate else
                   "CANDIDATE_REJECTED" if rej else "NO_STABLE_COMPONENT_IN_GATE")
            out.append({**row, "state": "NOT_SEEN", "not_seen_reason": why,
                        "nearest_component": None if near is None else stable[near]["omega"],
                        "nearest_relative_distance": None if near is None else
                        abs(complex(*stable[near]["omega"]) - mode.omega) / abs(mode.omega),
                        "rejected_in_gate": [{"omega": r["omega"], "reason": r["reason"]} for r in rej]})
            continue
        k = pairs[i]
        c = stable[k]
        d = complex(*c["omega"]) - mode.omega
        (dr, br), (di, bi) = (decide_axis(c, "re", mode.omega.real, (mode.sigma_num,)),
                              decide_axis(c, "im", mode.omega.imag, (mode.sigma_num,)))
        row.update(component=c["omega"], component_index=k, difference=[d.real, d.imag],
                   refinement_mode=[dr["refinement_mode"], di["refinement_mode"]],
                   level_differences={"re": dr["q_levels"], "im": di["q_levels"]})
        states = (dr["state"], di["state"])
        if None in states:
            out.append({**row, "state": "SEEN_UNQUANTIFIED", "missing": _missing(c, mode)})
            continue
        state = ("TENSION" if BEYOND in states else "SEEN_LEVEL_DEPENDENT" if LEVEL_DEPENDENT in states else
                 "CONSISTENT")
        out.append({**row, "combined_sigma": [dr["uncertainty"], di["uncertainty"]], "state": state,
                    "basis": "COMPLETE" if br == bi == "COMPLETE" else "REFINEMENT_ONLY"})
    return out


# ------------------------------------------------------------------ BH-likeness and search by frequency
def _widened_rule(base: float):
    """Axis rule of ``tolerance``: WITHIN when |q| <= max(base, K_SIG u), else BEYOND."""
    return lambda q, u: WITHIN if abs(q) <= max(base, rules.K_SIG * u) else BEYOND


def tolerance(c: dict, omega: complex, rel: float = rules.BH_QNM_LIKE_REL, use_sigma: bool = True) -> dict:
    """Tolerance for "component c is at omega": the registered disc |w - omega| < rel x |omega| (no sigma), widened per
    axis (Re and Im separately) to max(rel x |omega|, K_SIG x u), each axis decided by ``decide_axis`` with the rule
    |q| <= max(rel |omega|, K_SIG u): u = refinement estimate + ``component_terms`` for a CONVERGED ladder (ESTIMATE,
    fine value); for a NON_ASYMPTOTIC ladder (LEVELS) u = ``component_terms`` alone and the component's value on every
    refinement level must lie within (the descriptive spread never widens it; an outcome that changes with resolution
    is LEVEL_DEPENDENT).  An UNQUANTIFIED ladder with three finite levels and known other terms is decided on its levels
    in the same way (never more decisively than a NON_ASYMPTOTIC one).  An unknown term (a lost control, a missing method
    term, or a ladder neither CONVERGED nor with its levels) leaves the axis's tolerance unknown but at least the disc
    radius (the term is non-negative and only widens): the axis is WITHIN when its values (the fine value of a CONVERGED
    ladder, else every level) lie within the radius, otherwise undecided (state None), never BEYOND; its basis is
    UNKNOWN_TERM and its tolerance the radius (a lower bound).  ``use_sigma`` False is the registered disc alone (no
    sigma), on the fine value.  Per axis: the tolerance (``re``, ``im``), its basis (``basis_re``, ``basis_im``: RELATIVE,
    UNKNOWN_TERM, or K_SIG_SIGMA_<COMPLETE|REFINEMENT_ONLY>_<ESTIMATE|LEVELS> when the widening is effective, K_SIG u >
    rel |omega|), the axis state (``state_re``, ``state_im``: WITHIN / BEYOND / LEVEL_DEPENDENT / None),
    ``refinement_mode`` [re, im] (None where not used) and ``level_differences`` (the level - omega values decided on
    the levels)."""
    omega = complex(omega)
    base = rel * abs(omega)
    d = complex(*c["omega"]) - omega
    out = {"relative": rel, "base": base, "refinement_mode": [None, None], "level_differences": {"re": None, "im": None}}
    for k, (part, target, dd) in enumerate((("re", omega.real, d.real), ("im", omega.imag, d.imag))):
        if not use_sigma:                       # the registered disc alone (no sigma), on the fine value
            out[part], out[f"basis_{part}"] = base, "RELATIVE"
            out[f"state_{part}"] = WITHIN if abs(dd) <= base else BEYOND
            continue
        dec, b = decide_axis(c, part, target, rule=_widened_rule(base))
        lad = c.get(part)
        lv, mode_p = ladder_levels(lad), refinement_mode(lad)
        if dec["state"] is None and lv is not None and mode_p is None:
            # an UNQUANTIFIED ladder with three finite levels: decided on each level against the other terms alone,
            # as a NON_ASYMPTOTIC ladder is (evidence.decide, LEVELS); an unknown other term leaves it undecided below
            u_o, b_o = component_terms(c, part)
            if u_o is not None:
                q_l = [x - float(target) for x in lv]
                sts = [_widened_rule(base)(q, u_o) for q in q_l]
                dec, b = {"state": sts[0] if len(set(sts)) == 1 else LEVEL_DEPENDENT, "uncertainty": u_o,
                          "refinement_mode": LEVELS, "q_levels": q_l}, b_o
        if dec["state"] is None:
            # an unknown term: the tolerance is at least the radius and not known to be wider
            vals = [dd] if mode_p == ESTIMATE else (None if lv is None else [x - float(target) for x in lv])
            out[part], out[f"basis_{part}"] = base, "UNKNOWN_TERM"
            out[f"state_{part}"] = WITHIN if vals is not None and all(abs(v) <= base for v in vals) else None
            out["refinement_mode"][k] = None if vals is None else (ESTIMATE if mode_p == ESTIMATE else LEVELS)
            out["level_differences"][part] = None if (vals is None or mode_p == ESTIMATE) else vals
            continue
        u = dec["uncertainty"]
        out[part] = max(base, rules.K_SIG * u)
        out[f"basis_{part}"] = f"K_SIG_SIGMA_{b}_{dec['refinement_mode']}" if rules.K_SIG * u > base else "RELATIVE"
        out[f"state_{part}"] = dec["state"]
        out["refinement_mode"][k] = dec["refinement_mode"]
        out["level_differences"][part] = dec["q_levels"]
    return out


def likeness(c: dict, omega: complex, rel: float = rules.BH_QNM_LIKE_REL, use_sigma: bool = True) -> dict:
    """"Component c is at omega" as one decision under the refinement rule (evidence.decide): state WITHIN / BEYOND /
    LEVEL_DEPENDENT / UNQUANTIFIED.  The values decided: the fine value when the Re and Im ladders are both CONVERGED
    (ESTIMATE); otherwise the value on each refinement level (Re_l + i Im_l, the same index on both; LEVELS), an
    UNQUANTIFIED ladder included (never more decisive than a NON_ASYMPTOTIC one); without three finite levels on both
    axes nothing is decided (UNQUANTIFIED).  A value is accepted when it lies inside the registered disc
    |w - omega| < rel |omega| (no sigma), or, with the widening of ``tolerance`` effective on some axis (K_SIG u >
    rel |omega|), within max(rel |omega|, K_SIG u) on both axes (an ESTIMATE axis by its single decision, a LEVELS axis
    by that level's difference against the other terms alone).  It is rejected when it lies outside the disc and
    either no axis is widened (all tolerances known) or it lies outside a known axis tolerance.  Otherwise it is
    undecided: an axis whose tolerance an unknown term leaves open above the radius (a non-negative unknown term can
    only widen it, so it never makes a value BEYOND), or a single axis decision that is LEVEL_DEPENDENT.  WITHIN when
    every value is accepted, BEYOND when every value is rejected, LEVEL_DEPENDENT when some are accepted and some
    rejected (it changes with resolution), otherwise UNQUANTIFIED (not decisive); a tail approximant is BEYOND.
    Returns {"state", "refinement_mode", "accepted" (per value: True / False / None), "widened", "tolerance"}, with
    ``reason`` when the levels are missing."""
    omega = complex(omega)
    if _tail(c):
        return {"state": BEYOND, "refinement_mode": None, "accepted": [False], "widened": False, "tolerance": None,
                "reason": "tail approximant"}
    tol = tolerance(c, omega, rel, use_sigma)
    base = tol["base"]
    parts = ("re", "im")
    # an axis whose tolerance an unknown term leaves open (basis UNKNOWN_TERM) is never a known widening, even when its
    # values lie within the radius (state WITHIN there)
    unknown = [tol[f"basis_{p}"] == "UNKNOWN_TERM" for p in parts]
    widened = any(not unknown[k] and tol[f"basis_{p}"] != "RELATIVE" for k, p in enumerate(parts))
    lre, lim = ladder_levels(c.get("re")), ladder_levels(c.get("im"))
    if refinement_mode(c.get("re")) == ESTIMATE and refinement_mode(c.get("im")) == ESTIMATE:
        vals, by_levels = [complex(*c["omega"])], False
    elif lre is not None and lim is not None:
        vals, by_levels = [complex(a, b) for a, b in zip(lre, lim)], True
    else:
        return {"state": UNQUANTIFIED, "refinement_mode": None, "accepted": [None], "widened": widened,
                "tolerance": tol, "reason": "a refinement ladder is neither CONVERGED nor with three finite levels"}

    def axis_ok(k: int, v: complex) -> Optional[bool]:
        p, a = parts[k], abs((v.real, v.imag)[k] - (omega.real, omega.imag)[k])
        if unknown[k]:                                  # an unknown term: at least the radius, possibly wider
            return True if a <= base else None
        if by_levels and tol["refinement_mode"][k] == LEVELS:        # this axis decided on its levels
            return a <= tol[p]
        st = tol[f"state_{p}"]                          # its single decision (ESTIMATE, or the disc alone)
        return True if st == WITHIN else False if st == BEYOND else None

    def verdict(v: complex) -> Optional[bool]:
        if abs(v - omega) < base:
            return True
        if not widened and not any(unknown):
            return False                                # the registered disc alone
        ok = [axis_ok(0, v), axis_ok(1, v)]
        if False in ok:
            return False                                # outside a known axis tolerance (and outside the disc)
        return True if (widened and None not in ok) else None

    accepted = [verdict(v) for v in vals]
    state = (WITHIN if all(a is True for a in accepted) else BEYOND if all(a is False for a in accepted) else
             LEVEL_DEPENDENT if (True in accepted and False in accepted) else UNQUANTIFIED)
    return {"state": state, "refinement_mode": LEVELS if by_levels else ESTIMATE, "accepted": accepted,
            "widened": widened, "tolerance": tol}


def _within(c: dict, omega: complex, rel: float, use_sigma: bool) -> bool:
    """``likeness`` WITHIN: accepted on the fine value (all CONVERGED, as before) or on every refinement level (a
    NON_ASYMPTOTIC ladder).  BEYOND and LEVEL_DEPENDENT are not within (a level-dependent outcome is not decisive)."""
    return likeness(c, omega, rel, use_sigma)["state"] == WITHIN


def bh_likeness_state(c: dict) -> str:
    """BH-likeness of a stable component as the decision of ``likeness`` at the Schwarzschild n = 0 mode (WITHIN /
    BEYOND / LEVEL_DEPENDENT / UNQUANTIFIED; the last two are not decisive), stored by signatures as
    ``bh_qnm_like_state``."""
    return likeness(c, BH_QNM, rules.BH_QNM_LIKE_REL, True)["state"]


def is_bh_like(c: dict) -> bool:
    """A non-tail component within ``tolerance`` (BH_QNM_LIKE_REL, K_SIG x u per axis) of the Schwarzschild n = 0 mode
    on the fine value, or on every refinement level for a NON_ASYMPTOTIC ladder (``likeness`` WITHIN).  False means
    BH-likeness is not shown: BEYOND, or LEVEL_DEPENDENT / UNQUANTIFIED (not decided; ``bh_likeness_state`` tells them
    apart); ``bh_like`` records the per-axis states."""
    return bh_likeness_state(c) == WITHIN


def bh_like(stable: Sequence[dict]) -> Optional[dict]:
    """The stable non-tail component nearest the Schwarzschild fundamental mode, its distance and whether it is
    within the BH-likeness tolerance (BH-likeness only, no overtone identification); ``tolerance`` carries the per-axis
    decisions."""
    poles = [c for c in stable if not _tail(c)]
    if not poles:
        return None
    best = min(poles, key=lambda c: abs(complex(*c["omega"]) - BH_QNM))
    w = complex(*best["omega"])
    lk = likeness(best, BH_QNM)
    return {"component": best["omega"], "bh_qnm": [BH_QNM.real, BH_QNM.imag],
            "relative_distance": abs(w - BH_QNM) / abs(BH_QNM), "within_tolerance": lk["state"] == WITHIN,
            "state": lk["state"], "refinement_mode": lk["refinement_mode"], "accepted": lk["accepted"],
            "tolerance": tolerance(best, BH_QNM)}


def find(stable: Sequence[dict], omega: complex, rel: float = rules.BH_QNM_LIKE_REL,
         use_sigma: bool = True) -> Optional[dict]:
    """The stable non-tail component nearest ``omega`` among those within ``tolerance`` of it (``likeness`` WITHIN),
    else None.  None is not 'none there': a component whose likeness is undecided is also None here (``near`` keeps
    the cases apart)."""
    ok = [c for c in stable if _within(c, omega, rel, use_sigma)]
    return min(ok, key=lambda c: abs(complex(*c["omega"]) - omega), default=None)


def near(stable: Sequence[dict], omega: complex, rel: float = rules.BH_QNM_LIKE_REL, use_sigma: bool = True) -> dict:
    """The reading "a stable non-tail component at omega" in its three cases: FOUND (``component``: the nearest one
    ``likeness`` accepts, WITHIN; = ``find``), UNDECIDED (none WITHIN, but a component whose likeness is not decided,
    LEVEL_DEPENDENT or UNQUANTIFIED: ``undecided``, nearest first, with its state, per-value acceptance and amplitudes),
    NOT_FOUND (every non-tail component BEYOND, or none: a completed search that found nothing there)."""
    omega = complex(omega)
    rows = sorted(((abs(complex(*c["omega"]) - omega), c, likeness(c, omega, rel, use_sigma))
                   for c in stable if not _tail(c)), key=lambda r: r[0])
    hit = next((c for _, c, lk in rows if lk["state"] == WITHIN), None)
    und = [{"omega": c["omega"], "state": lk["state"], "accepted": lk["accepted"],
            "amplitude_at_start_over_A_ref": c.get("amplitude_at_start_over_A_ref"),
            "a190_over_A_ref": c.get("a190_over_A_ref")} for _, c, lk in rows if lk["state"] not in (WITHIN, BEYOND)]
    return {"state": "FOUND" if hit is not None else "UNDECIDED" if und else "NOT_FOUND", "component": hit,
            "undecided": und}


def track(t: np.ndarray, y: np.ndarray, window: tuple, stable: Sequence[dict], a_ref: float,
          dt_mp: float = rules.MP_DT, sv_rel: float = rules.MP_SV_REL) -> List[Optional[Component]]:
    """Re-fit one record (e.g. a control run) on the production window and settings and return, for each stable
    component, its one-to-one counterpart under the stability test of ``_assign`` (frequency and complex amplitude
    at the window start), or None (lost)."""
    s0, end = window
    comps, _ = _fit(t, y, s0, end, dt_mp, sv_rel)
    ref = [Component(complex(*c["omega"]), complex(*c["a190_over_A_ref"]) * a_ref, T_REF) for c in stable]
    pairs, _ = _assign(ref, comps, s0)
    return [pairs.get(i) for i in range(len(ref))]


# ------------------------------------------------------------------ injection calibration
def _injection(t: np.ndarray, omega: complex, phase: float) -> np.ndarray:
    """Re[e^{i phase} e^{-i omega (t - T_REF)}] switched on by 0.5 (1 + tanh((t - t_on)/w)) (RECOVERY_SWITCH_ON),
    zero before t_on - 10 w; identical on the three levels, so the numerical floor is unchanged."""
    t_on, w_on = rules.RECOVERY_SWITCH_ON
    out = np.zeros_like(t, dtype=float)
    m = t >= t_on - 10 * w_on
    out[m] = np.real(np.exp(1j * phase - 1j * omega * (t[m] - T_REF))) * 0.5 * (1 + np.tanh((t[m] - t_on) / w_on))
    return out


def recoverability(entry, a_ref: float, signal: str, omega: complex, amplitudes: Optional[Sequence[float]] = None,
                   phase: Optional[float] = None, phases: Optional[Sequence[float]] = None,
                   lower_bracket: bool = False) -> dict:
    """Analysis-method calibration in one signal and window: inject A a_ref Re[e^{i phase} e^{-i omega (t-190)}]
    (``_injection``) into ``signal`` at every phase of RECOVERY_PHASES and rerun ``extract`` with the uninjected
    signal's own floor and window end.  An injection is recovered when a stable component lies within
    RECOVERY_OMEGA_REL (relative) of omega and its complex a(190), minus that of a component already there before
    the injection, has modulus within a factor RECOVERY_AMP_FACTOR of A.  A_thr is the smallest tested A (from
    RECOVERY_AMPLITUDES, descending) recovered at every phase, with every larger tested A also recovered.
    ``threshold_bracketed``: True when the next smaller tested A failed (``A_first_failed_over_A_ref``; the threshold
    lies between the two); False when every tested A was recovered: A_thr is then an upper bound on the threshold,
    so "recovered at A >= A_thr" holds but an expected amplitude below A_thr is not shown to be unrecoverable.
    States: CALIBRATED (A_thr_over_A_ref set), NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE (A_thr None), FLOOR_UNKNOWN,
    NOT_ANALYSED (no analysable window: uninjected extraction NO_SIGNAL; or the probe is not a damped oscillatory
    pole).  This calibrates the method in this signal and window; it is not detector injection-recovery, and "not
    recovered above A_thr" is never "absent".  ``phase`` (one explicitly requested phase) is kept for backward
    compatibility; ``phases`` overrides the registered set.

    ``lower_bracket`` (used where an expected amplitude below A_thr must be judged, controls._limit): every tested
    amplitude is tried at every phase (no early stop; A_thr and A_first_failed are unchanged) and each row records
    ``n_recovered``; ``A_none_over_A_ref`` is the largest tested amplitude recovered at no phase with every smaller
    tested amplitude also recovered at no phase (None when some phase is recovered at the smallest tested amplitude).
    Between A_none and A_thr the recovery depends on the unknown phase (or is untested): an amplitude there is neither
    shown recoverable nor shown unrecoverable.  Without ``lower_bracket`` A_none is None (not tested).

    Readings at the probe (``near``, the disc RECOVERY_OMEGA_REL without sigma, on every refinement level unless the
    ladders are CONVERGED): before injection FOUND (``component_before_injection``, its a(190) subtracted), NOT_FOUND,
    or UNDECIDED (a component whose likeness is not decided: it changes with resolution, or its levels are missing):
    then the recovered amplitude cannot be attributed and the calibration stops (state
    COMPONENT_BEFORE_INJECTION_UNDECIDED: no A_thr); a phase that is not recovered while an undecided component's
    amplitude would pass is an undecided phase (not recovered for A_thr; never 'recovered at no phase' for A_none:
    ``n_undecided``)."""
    omega = complex(omega)
    amps = sorted(rules.RECOVERY_AMPLITUDES if amplitudes is None else amplitudes, reverse=True)
    phases = tuple(phases if phases is not None else (phase,) if phase is not None else rules.RECOVERY_PHASES)
    out = {"omega": [omega.real, omega.imag], "signal": signal, "A_thr_over_A_ref": None, "rows": [],
           "threshold_bracketed": None, "A_first_failed_over_A_ref": None, "A_none_over_A_ref": None,
           "lower_bracket": bool(lower_bracket),
           "phases": list(phases), "floor_state": None, "window": None, "base_status": None,
           "rule": {"omega_rel": rules.RECOVERY_OMEGA_REL, "amp_factor": rules.RECOVERY_AMP_FACTOR}}
    if not (omega.imag < 0 and omega.real >= rules.TAIL_RE_MAX):
        return {**out, "state": "NOT_ANALYSED", "reason": "the probe is not a damped oscillatory pole"}
    t = entry.t
    # the uninjected extraction sets the window and grades the floor on it (``extract``); the injections reuse the
    # floor that extraction used (undefined samples NaN; its terms are the ones floor_state grades) and its window end
    base = extract(entry, a_ref, signal=signal, variants=False)
    we = base.window_end or {}
    out.update(window=list(base.window), base_status=base.status, floor_state=base.floor_state,
               floor_terms=we.get("floor_terms"), floor_refinement_term=we.get("floor_refinement_term"))
    if base.status == "FLOOR_UNKNOWN":
        return {**out, "state": "FLOOR_UNKNOWN", "reason": base.note or "no quantified pointwise floor for this signal"}
    data = {"res": entry.res, "eco": entry.eco, "bh": entry.bh}[signal]
    if base.status not in ("OK", "NOT_MODE_DOMINATED"):
        return {**out, "state": "NOT_ANALYSED", "reason": f"uninjected extraction {base.status}: no analysable window"}
    pre_r = near(base.stable, omega, rules.RECOVERY_OMEGA_REL, use_sigma=False)
    pre = pre_r["component"]
    a_pre = 0j if pre is None else complex(*pre["a190_over_A_ref"])
    out["component_before_injection"] = None if pre is None else pre["omega"]
    out["component_before_injection_state"] = pre_r["state"]
    if pre_r["state"] == "UNDECIDED":
        out["component_before_injection_undecided"] = [[u["omega"], u["state"]] for u in pre_r["undecided"]]
        return {**out, "state": "COMPONENT_BEFORE_INJECTION_UNDECIDED",
                "reason": "a stable component at the probe before injection whose likeness is not decided (it changes "
                          "with resolution, or a term is unknown): a recovered amplitude cannot be attributed"}
    F = rules.RECOVERY_AMP_FACTOR
    shapes = {ph: _injection(t, omega, ph) for ph in phases}
    thr = None
    for A in amps:
        prow, ok_all = [], True
        for ph in phases:
            rr = extract(entry, a_ref, signal=signal, data=data + A * a_ref * shapes[ph], floor=base.floor,
                         floor_state=base.floor_state, variants=False, end=base.window[1])
            hr = near(rr.stable, omega, rules.RECOVERY_OMEGA_REL, use_sigma=False)
            hit = hr["component"]
            a_rec = None if hit is None else complex(*hit["a190_over_A_ref"]) - a_pre
            ok = a_rec is not None and 1.0 / F <= abs(a_rec) / A <= F
            # a phase not recovered while an undecided component at the probe has an amplitude that would pass:
            # neither recovered nor shown not to be
            und = not ok and any(u.get("a190_over_A_ref") is None or
                                      1.0 / F <= abs(complex(*u["a190_over_A_ref"]) - a_pre) / A <= F
                                      for u in hr["undecided"])
            prow.append({"phase": ph, "recovered": bool(ok), "undecided": bool(und), "reading": hr["state"],
                         "status": rr.status, "window_end": rr.window[1],
                         "recovered_amplitude": None if a_rec is None else abs(a_rec),
                         "phase_error": None if a_rec is None else
                         (cmath.phase(a_rec) - ph + math.pi) % (2 * math.pi) - math.pi})
            if not ok:
                ok_all = False
                if not lower_bracket:
                    break
        got = [r["recovered_amplitude"] for r in prow]
        out["rows"].append({"A_over_A_ref": A, "recovered": ok_all,
                            "recovered_amplitude": None if None in got else min(got), "phases": prow,
                            "n_recovered": sum(r["recovered"] for r in prow) if lower_bracket else None,
                            "n_undecided": sum(r["undecided"] for r in prow) if lower_bracket else None})
        if not ok_all and not lower_bracket:
            break
    # A_thr: the smallest tested A recovered at every phase with every larger tested A also recovered
    for r in out["rows"]:
        if not r["recovered"]:
            break
        thr = r["A_over_A_ref"]
    failed = next((r["A_over_A_ref"] for r in out["rows"] if not r["recovered"]), None)
    none = None
    if lower_bracket:
        # A_none: the largest tested A recovered at no phase (and undecided at none), every smaller tested A likewise
        for r in reversed(out["rows"]):
            if r["n_recovered"] != 0 or r["n_undecided"] != 0:
                break
            none = r["A_over_A_ref"]
    return {**out, "state": "CALIBRATED" if thr is not None else "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE",
            "A_thr_over_A_ref": thr, "A_first_failed_over_A_ref": failed, "A_none_over_A_ref": none,
            "threshold_bracketed": thr is not None and failed is not None}
