"""Repeated pulses: when the late residual is a sequence of separated packets, and when it is not.

Envelope: the *crest envelope*, the running maximum of |r| over one carrier period centred on each time.
It is local: the analytic-signal envelope of the whole record is not (its Hilbert kernel decays like 1/t), and
near a strong packet or a slowly varying tail it lifts the envelope far above |r| (development: WH 2.0005 at 154 M,
BS near 360 M; BS 0.22 at 440-500 M, 1e3 x |r|).  The analytic envelope enters only through the support test and
the timing of a crest maximum, and there it is *local*: |analytic signal| of a segment of +-PULSE_LOCAL_PERIODS
carrier periods around each carrier period of the record, cosine-tapered at its interior ends (``local_envelope``),
so leakage reaches no further.  The last RECORD_EDGE_M of the record, where a still-ringing signal is cut, are
excluded.

Floor: the pointwise local floor of evidence.local_floor on the search window (refinement graded per segment, actual
control differences, interpolation), plus, for a coarse or medium level, the crest of its difference from the fine
level (the local floor is the fine level's).  A floor sample that is undefined (NaN) or not positive is unknown:
no maximum there is accepted.  Every packet is a crest-envelope maximum, so the search is complete wherever every
maximum met a known floor: a crest maximum at an unknown floor where the signal is not at roundoff on every level is
a lost candidate and makes the search FLOOR_UNKNOWN (never a successful empty search); a stretch of unknown floor
without a crest maximum hides no packet and is only reported (floor_unknown_spans).

Candidates are crest-envelope maxima above PULSE_MIN_ABOVE_FLOOR x the floor whose local analytic envelope has a
maximum within half a carrier period supported by |r| (at least PULSE_SUPPORT s of it; otherwise Hilbert leakage, or a
feature that is not a carrier packet, e.g. a non-oscillatory bump: counted in n_rejected_hilbert_leakage, times in
rejected_maxima).  With E the local analytic envelope and c the crest, a packet at t needs an amplitude of about
(s E - c)/(1 - s) to pass that test: the effective threshold is the larger of this and the floor threshold.  Where it
exceeds the floor threshold the support test is the stricter one: those stretches and their largest effective
threshold (over A_ref) are reported (leakage_limited_spans).  That is a potential limitation: a packet there between
the floor threshold and the effective threshold is a crest maximum above the floor threshold that the support test
rejects, so it shows up as a rejected maximum.  ``sensitivity_state`` records the realized limitation:
LEAKAGE_LIMITED when some level has a rejected maximum (a negative finding then counts each rejected maximum as a
possible packet; classify._Packets), FLOOR_LIMITED when none was rejected (the search was limited by the floor
threshold alone).  The search state itself is the floor's basis: a found packet passed both tests and stands.

Two adjacent maxima are *separated* only if the crest valley between them is at most VALLEY of the smaller peak and
they are at least MIN_SPACING_PERIODS carrier periods apart (otherwise carrier ripple or the beat of two close modes);
non-separated maxima are merged (the larger is kept).  A separated sequence is *pulse-like* if each pulse's crest
FWHM is at most half the spacing (a two-mode beat has a duty cycle of 2/3 and fails this).  A train needs
TRAIN_MIN_PULSES pulse-like separated pulses with stable spacing.

A pulse's amplitude is its crest maximum (max|r| of the packet); the local analytic maximum is kept beside it and
their difference is the amplitude's method term.  Its time is the local analytic maximum (parabolic), with the crest
plateau centre as a second estimator.  Count, times and amplitudes are evaluated on every level; times and ratios get
their numerical uncertainty from the level spread.  Nothing here is a detection statistic.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np
from scipy.signal import find_peaks, hilbert

from . import rules
from .evidence import ASSESSED, COMPLETE, QUANTIFIED, REFINEMENT_ONLY, UNQUANTIFIED, scalar_uncertainty

SEARCH_COMPLETE, SEARCH_REFINEMENT_ONLY = "COMPLETED", "COMPLETED_REFINEMENT_ONLY"
LEAKAGE_LIMITED, FLOOR_UNKNOWN, FLOOR_LIMITED = "LEAKAGE_LIMITED", "FLOOR_UNKNOWN", "FLOOR_LIMITED"


def envelope(y: np.ndarray) -> np.ndarray:
    """Analytic-signal envelope of the whole array (non-local; for a single isolated packet only)."""
    n = y.size
    return np.abs(hilbert(y, 2 * n)[:n])


def local_envelope(y: np.ndarray, width: int, periods: float = rules.PULSE_LOCAL_PERIODS) -> np.ndarray:
    """Local analytic envelope: for each block of ``width`` samples (one carrier period), |analytic signal| of the
    segment of +-``periods`` periods around the block, cosine-ramped over half of that margin at each interior end
    (the block itself is untapered); leakage from beyond the segment is excluded."""
    y = np.asarray(y, float)
    n, width = y.size, max(int(width), 1)
    pad = int(math.ceil(periods * width))
    r = max(pad // 2, 1)
    ramp = 0.5 * (1.0 - np.cos(np.pi * (np.arange(r) + 0.5) / r))
    out = np.empty(n)
    for b0 in range(0, n, width):
        b1 = min(b0 + width, n)
        s0, s1 = max(b0 - pad, 0), min(b1 + pad, n)
        w = np.ones(s1 - s0)
        if s0 > 0:
            w[:r] = ramp
        if s1 < n:
            w[w.size - r:] = ramp[::-1]
        seg = y[s0:s1] * w
        out[b0:b1] = np.abs(hilbert(seg, 2 * seg.size)[:seg.size])[b0 - s0:b1 - s0]
    return out


@dataclass
class Pulse:
    t: float
    a: float           # crest maximum (max|r| of the packet; same units as the residual)
    index: int
    fwhm: Optional[float] = None
    t_crest: Optional[float] = None    # time of the crest-envelope maximum (second timing estimator)
    a_analytic: Optional[float] = None  # local analytic-envelope maximum (method comparison for the amplitude)


@dataclass
class PulseSet:
    level: int
    pulses: List[Pulse]
    n_candidates: int
    carrier_period: float
    t_search: tuple
    n_leakage: int = 0                 # crest maxima rejected by the support test (leakage, or not a carrier packet)
    n_floor_unknown: int = 0           # crest maxima where the floor is unknown (never accepted)
    floor_unknown_spans: list = field(default_factory=list)
    leakage_limited_spans: list = field(default_factory=list)
    threshold_ratio_max: Optional[float] = None   # max effective / floor threshold on the search window (>= 1)
    leakage_limited_thresholds: list = field(default_factory=list)   # largest effective threshold per span (abs.)
    rejected_maxima: list = field(default_factory=list)        # times of the maxima the support test rejected
    floor_unknown_maxima: list = field(default_factory=list)   # times of the maxima at an unknown floor

    @property
    def times(self):
        return [p.t for p in self.pulses]

    @property
    def spacings(self):
        ts = self.times
        return [b - a for a, b in zip(ts, ts[1:])]


def _parabola(t, e, k):
    if 0 < k < e.size - 1:
        y0, y1, y2 = e[k - 1], e[k], e[k + 1]
        den = y0 - 2 * y1 + y2
        if den < 0:
            d = 0.5 * (y0 - y2) / den
            return float(t[k] + d * (t[1] - t[0])), float(y1 - 0.25 * (y0 - y2) * d)
    return float(t[k]), float(e[k])


def _fwhm(t, e, k):
    half = e[k] / 2
    i = k
    while i > 0 and e[i] > half:
        i -= 1
    j = k
    while j < e.size - 1 and e[j] > half:
        j += 1
    if e[i] > half or e[j] > half:
        return None
    lo = t[i] + (half - e[i]) * (t[i + 1] - t[i]) / (e[i + 1] - e[i])
    hi = t[j - 1] + (half - e[j - 1]) * (t[j] - t[j - 1]) / (e[j] - e[j - 1])
    return float(hi - lo)


def _spans(t: np.ndarray, mask: np.ndarray) -> list:
    """[[t_start, t_end], ...] of the contiguous True stretches of ``mask``."""
    if not np.any(mask):
        return []
    d = np.diff(np.concatenate(([0], mask.astype(np.int8), [0])))
    return [[float(t[a]), float(t[b - 1])] for a, b in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1))]


def crest_envelope(y: np.ndarray, width: int) -> np.ndarray:
    """Running maximum of |y| over ``width`` samples centred on each sample (local, no Hilbert leakage)."""
    from scipy.ndimage import maximum_filter1d
    return maximum_filter1d(np.abs(y), size=max(int(width) | 1, 1), mode="nearest")


def known_floor(fl) -> np.ndarray:
    """Floor samples that are known: finite and positive.  A NaN, infinite, zero or negative floor is unknown (never a
    zero floor): one definition for ``detect`` (no maximum accepted there) and ``analyse`` (search state)."""
    fl = np.asarray(fl, float)
    with np.errstate(invalid="ignore"):
        return np.isfinite(fl) & (fl > 0)


def detect(t: np.ndarray, r: np.ndarray, err: np.ndarray, carrier_period: float, t_from: float,
           t_to: float, level: int = 2, floor_extra=None) -> PulseSet:
    """Separated pulses of one level against the floor crest(err) + ``floor_extra``.  ``floor_extra`` (array on t) is
    the pointwise floor (evidence.local_floor) and is required: an absent floor is unknown, never zero.  ``err`` is
    this level's difference from the level the floor belongs to (zeros for that level).  Floor samples that are not
    finite or not positive are unknown: no maximum there is accepted (``n_floor_unknown``, ``floor_unknown_spans``).

    Candidates are maxima of the crest envelope (plateau centres) above PULSE_MIN_ABOVE_FLOOR x floor.  Each is kept
    only if the local analytic envelope has a maximum within half a carrier period whose value is supported by |r|
    there (at least PULSE_SUPPORT of it); rejected maxima are counted as Hilbert leakage.  Amplitude: the crest
    maximum; time: the local analytic maximum (parabolic).  Where the support test needs more than the floor test
    (effective threshold, module doc) the stretch is recorded in ``leakage_limited_spans`` with its largest effective
    threshold in ``leakage_limited_thresholds`` (residual units)."""
    if floor_extra is None:
        raise ValueError("pulses.detect needs the pointwise floor (floor_extra): an unknown floor is never zero")
    dt = float(t[1] - t[0])
    width = int(round(carrier_period / dt))
    half = max(1, width // 2)
    crest = crest_envelope(r, width)
    with np.errstate(invalid="ignore"):
        floor_all = crest_envelope(err, width) + np.asarray(floor_extra, float)
    ana = local_envelope(r, width)
    m = (t >= t_from) & (t <= t_to)
    idx = np.flatnonzero(m)
    e, tt, rr, fl, an = crest[idx], t[idx], np.abs(r[idx]), floor_all[idx], ana[idx]
    s = rules.PULSE_SUPPORT
    known = known_floor(fl)
    with np.errstate(invalid="ignore"):
        thr = rules.PULSE_MIN_ABOVE_FLOOR * np.where(known, fl, np.nan)
        thr_eff = np.maximum((s * an - e) / (1.0 - s), thr)
        limited = known & (thr_eff > thr)
    pk, _ = find_peaks(e, plateau_size=1)
    cands, leakage, n_unknown, rejected_t, unknown_t = [], 0, 0, [], []
    for k in pk:
        k = int(k)
        if not known[k]:
            n_unknown += 1
            unknown_t.append(float(tt[k]))
            continue
        if e[k] < thr[k]:
            continue
        lo, hi = max(k - half, 1), min(k + half, an.size - 2)
        j = lo + int(np.argmax(an[lo:hi + 1]))
        if float(np.max(rr[max(j - half, 0):j + half + 1])) < s * an[j]:
            leakage += 1
            rejected_t.append(float(tt[k]))
            continue
        tj, aj = _parabola(tt, an, j)
        cands.append(Pulse(tj, float(e[k]), k, None, float(tt[k]), aj))
    n_cand = len(cands)
    merged = True
    while merged and len(cands) > 1:
        merged = False
        for i in range(len(cands) - 1):
            a, b = cands[i], cands[i + 1]
            valley = float(np.min(e[a.index:b.index + 1]))
            sep = valley <= rules.VALLEY * min(a.a, b.a) and (b.t - a.t) >= rules.MIN_SPACING_PERIODS * carrier_period
            if not sep:
                cands[i:i + 2] = [a if a.a >= b.a else b]
                merged = True
                break
    for p in cands:
        p.fwhm = _fwhm(tt, e, p.index)
    ratio = thr_eff[known] / thr[known]
    lim = _spans(tt, limited)
    lim_thr = [float(np.max(thr_eff[(tt >= a) & (tt <= b) & limited])) for a, b in lim]
    return PulseSet(level, cands, n_cand, carrier_period, (t_from, t_to), leakage, n_unknown, _spans(tt, ~known),
                    lim, float(np.max(ratio)) if ratio.size else None, lim_thr, rejected_t, unknown_t)


@dataclass
class PulseAnalysis:
    sets: List[PulseSet]
    first_pulse_after_onset: Optional[bool]
    detail: dict = field(default_factory=dict)

    @property
    def fine(self) -> PulseSet:
        return self.sets[2]

    @property
    def n_separated(self) -> int:
        return len(self.fine.pulses)

    @property
    def count_stable(self) -> Optional[bool]:
        """Equal pulse count on every level; None when no level has a pulse (nothing to compare: not 'stable')."""
        counts = [len(s.pulses) for s in self.sets]
        return None if not any(counts) else len(set(counts)) == 1

    def pulse_like(self) -> Optional[bool]:
        ps = self.fine.pulses
        if len(ps) < 2:
            return None
        sp = self.fine.spacings
        widths = [p.fwhm for p in ps]
        if any(w is None for w in widths):
            return None          # a width that could not be measured is not a failed criterion
        return all(w <= rules.PULSE_DUTY * min(sp[max(i - 1, 0)], sp[min(i, len(sp) - 1)]) for i, w in enumerate(widths))

    def scatter(self) -> Optional[float]:
        sp = self.fine.spacings
        return None if len(sp) < 2 else float((max(sp) - min(sp)) / np.mean(sp))

    def as_dict(self, a_ref: float, p_decl: float) -> dict:
        ps = self.fine.pulses
        out = {"n_separated": self.n_separated, "n_candidates": self.fine.n_candidates,
               "count_per_level": [len(s.pulses) for s in self.sets], "count_stable_across_levels": self.count_stable,
               "carrier_period": self.fine.carrier_period, "search_window": list(self.fine.t_search),
               "pulse_like": self.pulse_like(), "spacing_scatter": self.scatter(),
               "first_pulse_after_onset": self.first_pulse_after_onset, "pulses": [],
               "leakage_limited_threshold_over_A_ref": [[x / a_ref for x in s.leakage_limited_thresholds]
                                                        for s in self.sets], **self.detail}
        for i, p in enumerate(ps):
            a_an = None if p.a_analytic is None else p.a_analytic / a_ref
            row = {"t": p.t, "t_crest": p.t_crest, "amplitude_over_A_ref": p.a / a_ref, "fwhm": p.fwhm,
                   "amplitude_analytic_over_A_ref": a_an,
                   "sigma_method_amplitude_over_A_ref": None if a_an is None else abs(a_an - p.a / a_ref)}
            if self.count_stable:
                row["t_levels"] = scalar_uncertainty([s.pulses[i].t for s in self.sets], p_decl).as_dict()
                row["t_crest_levels"] = scalar_uncertainty([s.pulses[i].t_crest for s in self.sets], p_decl).as_dict()
                row["a_levels"] = scalar_uncertainty([s.pulses[i].a / a_ref for s in self.sets], p_decl).as_dict()
            out["pulses"].append(row)
        if self.count_stable and len(ps) >= 2:
            out["spacings"] = [scalar_uncertainty([s.spacings[i] for s in self.sets], p_decl).as_dict() |
                               {"value": sp, "value_crest": ps[i + 1].t_crest - ps[i].t_crest,
                                "sigma_method": abs(sp - (ps[i + 1].t_crest - ps[i].t_crest))}
                               for i, sp in enumerate(self.fine.spacings)]
            out["amplitude_ratios"] = []
            for i in range(len(ps) - 1):
                an = (None if ps[i].a_analytic is None or ps[i + 1].a_analytic is None
                      else ps[i + 1].a_analytic / ps[i].a_analytic)
                v = ps[i + 1].a / ps[i].a
                out["amplitude_ratios"].append(
                    scalar_uncertainty([s.pulses[i + 1].a / s.pulses[i].a for s in self.sets], p_decl).as_dict() |
                    {"value": v, "value_analytic": an, "sigma_method": None if an is None else abs(an - v)})
        return out


def analyse(entry, carrier_period: float, t_onset: Optional[float], t_from: float = 150.0) -> PulseAnalysis:
    """Pulses on every level against the pointwise local floor of the residual on the search window
    (evidence.local_floor, partial: refinement graded per segment, actual control differences, interpolation); a
    coarse or medium level adds the crest of its difference from the fine level.  search_state (the floor's basis):
    COMPLETED (COMPLETE floor), COMPLETED_REFINEMENT_ONLY (positive findings NOT_RUN, negative ones stand),
    FLOOR_UNKNOWN (a crest maximum on some level met an unknown floor where the signal is not at roundoff on every
    level, a lost candidate; or the window's refinement is unquantified: pulses found elsewhere are listed, nothing is
    concluded).  "Unknown" is ``known_floor``'s definition, the one ``detect`` skips maxima on: a floor sample that is
    not finite or not positive (a zero floor is a failed part of the search, never a completed search that found
    nothing there).  Stretches of unknown floor without a crest maximum hide no packet (every packet is a crest
    maximum): they are reported in floor_unknown_spans and do not change the state.  sensitivity_state: LEAKAGE_LIMITED
    when the support test rejected a crest maximum above the floor threshold on some level (rejected_maxima per level:
    each may be a packet whose local analytic envelope carries leakage, so a negative finding counts it as one),
    otherwise FLOOR_LIMITED.  The stretches where the support test would be stricter than the floor test, with their
    largest effective threshold over A_ref, are reported as a potential limitation (module doc)."""
    from .evidence import local_floor
    t = entry.t
    t_to = float(t[-1]) - rules.RECORD_EDGE_M
    width = int(round(carrier_period / (t[1] - t[0])))
    lf = local_floor(entry, "res", width, window=(t_from, t_to), partial=True)
    m = (t >= t_from) & (t <= t_to)
    silent = np.all([crest_envelope(y, width) <= rules.ROUNDOFF_REL * np.max(np.abs(y)) for y in entry.res], axis=0)
    unknown = m & ~known_floor(lf.total) & ~silent
    sets = [detect(t, entry.res[lv], entry.res[lv] - entry.res[2], carrier_period, t_from, t_to, lv, lf.total)
            for lv in range(3)]
    at = lambda x: min(int(np.searchsorted(t, x)), t.size - 1)
    lost = [[x for x in s.floor_unknown_maxima if not silent[at(x)]] for s in sets]
    st = lf.states
    if any(lost) or st.get("window_refinement") not in QUANTIFIED:
        basis = UNQUANTIFIED
    elif st.get("controls") == ASSESSED and st.get("interpolation") == ASSESSED:
        basis = COMPLETE
    else:
        basis = REFINEMENT_ONLY
    first = sets[2].pulses[0].t if sets[2].pulses else None
    after = None if (t_onset is None or first is None) else bool(first >= t_onset)
    limited = [s.leakage_limited_spans for s in sets]
    rejected = [s.rejected_maxima for s in sets]
    search = {UNQUANTIFIED: FLOOR_UNKNOWN, COMPLETE: SEARCH_COMPLETE}.get(basis, SEARCH_REFINEMENT_ONLY)
    return PulseAnalysis(sets, after, {
        "t_onset_reference": t_onset, "floor_state": basis, "floor_state_window": lf.state, "floor_terms": st,
        "search_state": search, "n_rejected_hilbert_leakage": [s.n_leakage for s in sets],
        "rejected_maxima": rejected,
        "floor_unknown_spans": _spans(t, unknown), "floor_unknown_maxima": lost,
        "n_maxima_floor_unknown": [len(x) for x in lost],
        "sensitivity_state": LEAKAGE_LIMITED if any(rejected) else FLOOR_LIMITED,
        "leakage_limited_spans": limited, "effective_threshold_over_stated_max": [s.threshold_ratio_max for s in sets],
        "envelope": f"crest (amplitude) and local analytic (+-{rules.PULSE_LOCAL_PERIODS:g} periods; support, timing)"})
