"""Repeated pulses: when the late residual is a sequence of separated packets, and when it is not.

Envelope: the *crest envelope*, the running maximum of |r| over one carrier period centred on each time.
It is local: the analytic-signal envelope is not (its Hilbert kernel decays like 1/t), and near a strong
packet it lifts the envelope by ~1e-5 of the packet where |r| itself is 1e-10, which produced spurious
"pulses" in development (WH 2.0005 at 154 M, BS near 360 M).  The analytic envelope is used only to refine
the time of a crest-envelope maximum (its own peak, where leakage is negligible).  The last RECORD_EDGE_M of
the record, where a still-ringing signal is cut, are excluded.  The numerical floor is the crest envelope
of the level difference r_medium - r_fine (conservative: the fine error is smaller by 2^p - 1) plus the
library's control differences.

Candidates are envelope maxima above PULSE_MIN_ABOVE_FLOOR x that floor.  Two adjacent maxima are
*separated* only if the envelope valley between them is at most VALLEY of the smaller peak and they are
at least MIN_SPACING_PERIODS carrier periods apart (otherwise they can be carrier ripple or the beat of
two close modes); non-separated maxima are merged (the larger is kept).  A separated sequence is
*pulse-like* if each pulse's envelope FWHM is at most half the spacing (a two-mode beat has a duty cycle
of 2/3 and fails this).  A train needs TRAIN_MIN_PULSES pulse-like separated pulses with stable spacing.

The pulse count, times and amplitudes are evaluated on every level; times and ratios get their numerical
uncertainty from the level spread.  Nothing here is a detection statistic.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np
from scipy.signal import find_peaks, hilbert

from . import rules
from .evidence import scalar_uncertainty


def envelope(y: np.ndarray) -> np.ndarray:
    n = y.size
    return np.abs(hilbert(y, 2 * n)[:n])


@dataclass
class Pulse:
    t: float
    a: float           # envelope peak (same units as the residual)
    index: int
    fwhm: Optional[float] = None


@dataclass
class PulseSet:
    level: int
    pulses: List[Pulse]
    n_candidates: int
    carrier_period: float
    t_search: tuple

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


def crest_envelope(y: np.ndarray, width: int) -> np.ndarray:
    """Running maximum of |y| over ``width`` samples centred on each sample (local, no Hilbert leakage)."""
    from scipy.ndimage import maximum_filter1d
    return maximum_filter1d(np.abs(y), size=max(int(width) | 1, 1), mode="nearest")


def detect(t: np.ndarray, r: np.ndarray, err: np.ndarray, carrier_period: float, t_from: float,
           t_to: float, level: int = 2, floor_extra=None) -> PulseSet:
    """Separated pulses of one level.  ``floor_extra`` (array on t, or None) is an additive absolute floor
    (the library's control differences, which are not visible in the level difference ``err``).

    Candidates are maxima of the crest envelope (plateau centres).  Each is kept only if the analytic
    envelope has a maximum within half a carrier period whose value is supported by |r| there (at least
    PULSE_SUPPORT of it); its time and height are refined on that analytic maximum.  Rejected maxima are
    counted as Hilbert leakage."""
    dt = float(t[1] - t[0])
    width = int(round(carrier_period / dt))
    half = max(1, width // 2)
    crest = crest_envelope(r, width)
    floor_all = crest_envelope(err, width) + (0.0 if floor_extra is None else floor_extra)
    ana = envelope(r)
    m = (t >= t_from) & (t <= t_to)
    idx = np.flatnonzero(m)
    e, tt, rr, fl, an = crest[idx], t[idx], np.abs(r[idx]), np.maximum(floor_all[idx], 1e-300), ana[idx]
    pk, _ = find_peaks(e, plateau_size=1)
    cands, leakage = [], 0
    for k in pk:
        k = int(k)
        if e[k] < rules.PULSE_MIN_ABOVE_FLOOR * fl[k]:
            continue
        lo, hi = max(k - half, 1), min(k + half, an.size - 2)
        j = lo + int(np.argmax(an[lo:hi + 1]))
        if float(np.max(rr[max(j - half, 0):j + half + 1])) < rules.PULSE_SUPPORT * an[j]:
            leakage += 1
            continue
        tj, aj = _parabola(tt, an, j)
        cands.append(Pulse(tj, aj, k))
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
    out = PulseSet(level, cands, n_cand, carrier_period, (t_from, t_to))
    out.n_leakage = leakage
    return out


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
    def count_stable(self) -> bool:
        return len({len(s.pulses) for s in self.sets}) == 1

    def pulse_like(self) -> Optional[bool]:
        ps = self.fine.pulses
        if len(ps) < 2:
            return None
        sp = self.fine.spacings
        widths = [p.fwhm for p in ps]
        if any(w is None for w in widths):
            return False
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
               "first_pulse_after_onset": self.first_pulse_after_onset, "pulses": [], **self.detail}
        for i, p in enumerate(ps):
            row = {"t": p.t, "amplitude_over_A_ref": p.a / a_ref, "fwhm": p.fwhm}
            if self.count_stable:
                row["t_levels"] = scalar_uncertainty([s.pulses[i].t for s in self.sets], p_decl).as_dict()
                row["a_levels"] = scalar_uncertainty([s.pulses[i].a / a_ref for s in self.sets], p_decl).as_dict()
            out["pulses"].append(row)
        if self.count_stable and len(ps) >= 2:
            out["spacings"] = [scalar_uncertainty([s.spacings[i] for s in self.sets], p_decl).as_dict() | {"value": sp}
                               for i, sp in enumerate(self.fine.spacings)]
            out["amplitude_ratios"] = [scalar_uncertainty([s.pulses[i + 1].a / s.pulses[i].a for s in self.sets],
                                                          p_decl).as_dict() | {"value": ps[i + 1].a / ps[i].a}
                                       for i in range(len(ps) - 1)]
        return out


def control_floor(entry) -> np.ndarray:
    """The library's non-subdominant control differences as an absolute amplitude floor on the common grid
    (2 x the RMS of the library window containing each time; 0 where the library lists none)."""
    from .evidence import controls_rms
    t = entry.t
    out = np.zeros_like(t)
    for name in ("P", "R", "L"):
        lo, hi, _ = rules.WINDOWS[name]
        out[(t >= lo) & (t < hi)] = 2.0 * controls_rms(entry, name)
    out[t >= rules.WINDOWS["L"][1]] = 2.0 * controls_rms(entry, "L")
    out[t < rules.WINDOWS["P"][0]] = 2.0 * controls_rms(entry, "P")
    return out


def analyse(entry, carrier_period: float, t_onset: Optional[float], t_from: float = 150.0) -> PulseAnalysis:
    t = entry.t
    t_to = float(t[-1]) - rules.RECORD_EDGE_M
    err = entry.res[1] - entry.res[2]
    extra = control_floor(entry)
    sets = [detect(t, entry.res[lv], err, carrier_period, t_from, t_to, lv, extra) for lv in range(3)]
    first = sets[2].pulses[0].t if sets[2].pulses else None
    after = None if (t_onset is None or first is None) else bool(first >= t_onset)
    return PulseAnalysis(sets, after, {"t_onset_reference": t_onset,
                                       "n_rejected_hilbert_leakage": [getattr(s, "n_leakage", 0) for s in sets]})
