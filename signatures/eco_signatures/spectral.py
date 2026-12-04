"""Spectra of a window of the residual: peak positions, linewidths, and what limits them.

Convention: psi~(omega) = int psi(t) e^{+i omega t} dt (docs/METHOD.md), i.e. conj(rfft) * dt; power
spectra |psi~|^2 do not depend on the sign convention, phases do (:func:`transform`).

A finite window broadens every line.  The relevant resolution is not 2 pi / T but the half-power width of
the taper's own power spectrum (0.886 x 2 pi/T for a rectangular window, about 1.44 x 2 pi/T for Hann),
measured numerically here for the exact taper and window (:func:`own_fwhm`).  A measured FWHM below
WIDTH_RESOLVED x that width is an upper bound (``WINDOW_LIMITED``), never a linewidth.  A ringing that
continues past the window end is truncated, which also broadens the line and adds sidelobes; peaks of
the sidelobe pattern are filtered by prominence and by the numerical floor, and peaks whose position moves
with the taper are flagged through sigma_method.

The numerical floor of a spectrum is the spectrum of the signed error-estimate waveforms of the signal
(refinement, actual control differences, interpolation; evidence.error_waveforms, with every state evaluated on the
analysed window), combined by the triangle inequality on amplitudes; the refinement term of a non-QH residual is
max(member sum, the residual's own term), as the window floor composes it.  Without a quantified refinement term on that
window (an undefined floor sample, or an unquantified window ladder) there is no floor and no peak is called above
it.  A peak is compared with the largest floor power within +-half the taper FWHM of it (its resolution width), and a
floor that is zero or not finite there is unknown (above_floor None), never passed.  Each level is tested against
its own floor (the fine floor plus its difference from the fine level) and each variant taper against the floor of
that taper.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import numpy as np
from scipy.signal import find_peaks
from scipy.signal.windows import hann, tukey

from . import rules


def taper(name: str, n: int) -> np.ndarray:
    if name == "rect":
        return np.ones(n)
    if name == "hann":
        return hann(n, sym=False)
    if name.startswith("tukey"):
        return tukey(n, float(name[5:]))
    raise ValueError(f"unknown taper {name}")


def transform(t: np.ndarray, y: np.ndarray, n_fft: int = rules.N_FFT) -> tuple:
    """(omega, psi~) with psi~ = int y e^{+i omega t} dt, phase referenced to t = 0 (not to the window)."""
    dt = float(t[1] - t[0])
    omega = 2 * np.pi * np.fft.rfftfreq(n_fft, dt)
    return omega, np.conj(np.fft.rfft(y, n_fft)) * dt * np.exp(1j * omega * t[0])


def window_power(t: np.ndarray, y: np.ndarray, lo: float, hi: float, taper_name: str,
                 n_fft: int = rules.N_FFT) -> tuple:
    m = (t >= lo) & (t <= hi)
    x = y[m] * taper(taper_name, int(m.sum()))
    omega, Y = transform(t[m], x, n_fft)
    return omega, np.abs(Y) ** 2


def own_fwhm(taper_name: str, n: int, dt: float, n_fft: int = rules.N_FFT) -> float:
    """Half-power full width of the taper's own power spectrum (the line width of a pure tone)."""
    w = taper(taper_name, n)
    P = np.abs(np.fft.rfft(w, n_fft)) ** 2
    omega = 2 * np.pi * np.fft.rfftfreq(n_fft, dt)
    half = P[0] / 2
    k = int(np.argmax(P < half))
    x = omega[k - 1] + (half - P[k - 1]) * (omega[k] - omega[k - 1]) / (P[k] - P[k - 1])
    return float(2 * x)


@dataclass
class Peak:
    omega: float
    power: float
    rel_power: float
    fwhm: Optional[float]
    width_state: str               # RESOLVED, WINDOW_LIMITED (upper bound) or UNDEFINED (no half-power crossing)
    blended: bool
    above_floor: Optional[bool]    # None: no quantified floor (indistinguishable levels), never assumed above
    floor_ratio: Optional[float]   # power / numerical-floor power at the peak
    leakage_candidate: bool = False  # explainable (within LEAKAGE_FACTOR) as the taper leakage of a stronger peak

    def as_dict(self) -> dict:
        return dict(self.__dict__)


def _crossing(w, P, k, half, step):
    j = k
    while 0 < j < P.size - 1 and P[j] > half:
        j += step
    if P[j] > half:
        return None
    w0, w1, p0, p1 = w[j - step], w[j], P[j - step], P[j]
    return float(w0 + (half - p0) * (w1 - w0) / (p1 - p0))


def own_profile(taper_name: str, n: int, dt: float, n_fft: int = rules.N_FFT) -> tuple:
    """(offsets, normalised power) of the taper's own spectrum: the leakage of a pure tone."""
    P = np.abs(np.fft.rfft(taper(taper_name, n), n_fft)) ** 2
    return 2 * np.pi * np.fft.rfftfreq(n_fft, dt), P / P[0]


def _floor_near(w: np.ndarray, pf: np.ndarray, k: int, width0: float) -> Optional[float]:
    """Largest floor power within +-width0/2 of bin k (the resolution width), the floor a peak there must clear;
    None when it is not finite or not positive (unknown, never a pass)."""
    h = max(int(round(0.5 * width0 / float(w[1] - w[0]))), 0)
    seg = pf[max(k - h, 0):k + h + 1]
    if seg.size == 0 or not np.all(np.isfinite(seg)):
        return None
    v = float(np.max(seg))
    return v if v > 0 else None


def peaks(omega: np.ndarray, P: np.ndarray, width0: float, P_floor: Optional[np.ndarray] = None,
          band=rules.SPECTRUM_BAND, prominence: float = rules.PEAK_PROMINENCE, profile=None) -> List[Peak]:
    """Spectral peaks in ``band`` with their widths; with ``P_floor``, each against the largest floor power within
    +-width0/2 (above_floor None when that floor is zero or not finite)."""
    sel = (omega >= band[0]) & (omega <= band[1])
    w, p = omega[sel], P[sel]
    pf = None if P_floor is None else P_floor[sel]
    top = float(np.max(p))
    idx, _ = find_peaks(p, prominence=prominence * top)
    found = []
    for k in idx:
        if k == 0 or k == p.size - 1:
            continue
        lp = np.log(p[k - 1:k + 2])
        den = lp[0] - 2 * lp[1] + lp[2]
        shift = 0.5 * (lp[0] - lp[2]) / den if den < 0 else 0.0
        wk = float(w[k] + shift * (w[1] - w[0]))
        lo, hi = _crossing(w, p, k, p[k] / 2, -1), _crossing(w, p, k, p[k] / 2, +1)
        if lo is None or hi is None:
            fwhm, state = None, "UNDEFINED"
        else:
            fwhm = hi - lo
            state = "RESOLVED" if fwhm >= rules.WIDTH_RESOLVED * width0 else "WINDOW_LIMITED"
        fk = None if pf is None else _floor_near(w, pf, k, width0)
        ratio = None if fk is None else float(p[k] / fk)
        above = None if ratio is None else ratio >= rules.PEAK_LEVEL_FLOOR ** 2
        found.append(Peak(wk, float(p[k]), float(p[k] / top), fwhm, state, False, above, ratio))
    for a in found:
        a.blended = any(b is not a and abs(a.omega - b.omega) < width0 for b in found)
    if profile is not None:
        off, prof = profile
        for a in found:
            for b in found:
                if b.power > a.power and abs(a.omega - b.omega) >= width0:
                    leak = b.power * float(np.interp(abs(a.omega - b.omega), off, prof))
                    if a.power < rules.LEAKAGE_FACTOR * leak:
                        a.leakage_candidate = True
                        break
    return found


@dataclass
class SpectrumResult:
    window: tuple
    taper: str
    width0: float                       # the taper's own FWHM for this window
    peaks: List[Peak]
    level_peaks: List[List[Peak]] = field(default_factory=list)     # per level, peaks not below that level's floor
    taper_peaks: dict = field(default_factory=dict)
    level_peaks_all: List[List[Peak]] = field(default_factory=list)  # per level, every peak (with its floor test)
    omega: Optional[np.ndarray] = None
    P: Optional[np.ndarray] = None
    P_floor: Optional[np.ndarray] = None
    floor_state: str = "UNQUANTIFIED"
    floor_terms: dict = field(default_factory=dict)


def _amplitude(t: np.ndarray, arrays, lo: float, hi: float, taper_name: str) -> Optional[np.ndarray]:
    """sum_i |FT(taper x e_i)| over the window (triangle inequality on amplitudes); None without arrays."""
    amp = None
    for e in (arrays or []):
        _, Pe = window_power(t, e, lo, hi, taper_name)
        amp = np.sqrt(Pe) if amp is None else amp + np.sqrt(Pe)
    return amp


def floor_spectrum(t: np.ndarray, err: tuple, lo: float, hi: float, taper_name: str) -> tuple:
    """Power floor from signed error waveforms (evidence.error_waveforms, re-evaluated on [lo, hi]): (sum over terms
    of their amplitude spectra)^2, each term the triangle inequality on amplitudes, sum_i |FT(taper x e_i)|.  The
    refinement term is composed as the window floor composes it: max(sum over the members of |FT(taper x e_m)|,
    |FT(taper x e_own)|) for a non-QH residual (``refinement_own``), never the member sum alone.  (None, state, states)
    when the window's refinement is unquantified or a term is not finite on the window (unknown, never zero)."""
    if hasattr(err, "over"):
        err = err.over(lo, hi)
    state, terms, states = err
    if state == "UNQUANTIFIED":
        return None, state, states
    amp = _amplitude(t, terms.get("refinement"), lo, hi, taper_name)
    own = _amplitude(t, terms.get("refinement_own"), lo, hi, taper_name)
    if own is not None:
        amp = own if amp is None else np.maximum(amp, own)          # NaN propagates: unknown stays unknown
    for name, arrays in terms.items():
        a = None if name in ("refinement", "refinement_own") else _amplitude(t, arrays, lo, hi, taper_name)
        if a is not None:
            amp = a if amp is None else amp + a
    if amp is None or not np.all(np.isfinite(amp)):
        return None, "UNQUANTIFIED", {**states, "reason": "a floor term is missing or not finite on the window"}
    return amp ** 2, state, states


def analyse_window(t: np.ndarray, levels: Sequence[np.ndarray], lo: float, hi: float,
                   taper_name: str = rules.TAPERS[0], variants: Sequence[str] = rules.TAPERS[1:],
                   err: Optional[tuple] = None) -> SpectrumResult:
    """Peaks of the fine level against the floor spectrum of the signed error waveforms ``err`` (from
    evidence.error_waveforms, evaluated on this window); without it, or with an unquantified window floor, peaks have
    no floor (above_floor None).  The same analysis runs on every level, each against its own floor
    (sqrt(fine floor) + |FT(taper x (y_k - y_fine))|)^2, whose peaks below that floor are dropped from
    ``level_peaks`` (all kept in ``level_peaks_all``), and with the variant tapers, each against the floor of the
    same taper, for the level-wise and method spreads."""
    m = (t >= lo) & (t <= hi)
    n, dt = int(m.sum()), float(t[1] - t[0])
    w0 = own_fwhm(taper_name, n, dt)
    omega, P = window_power(t, levels[2], lo, hi, taper_name)
    Pf, fstate, fstates = (None, "UNQUANTIFIED", {}) if err is None else floor_spectrum(t, err, lo, hi, taper_name)
    res = SpectrumResult((lo, hi), taper_name, w0, peaks(omega, P, w0, Pf, profile=own_profile(taper_name, n, dt)),
                         omega=omega, P=P, P_floor=Pf, floor_state=fstate, floor_terms=fstates)
    af = None if Pf is None else np.sqrt(Pf)
    for y in levels:
        _, Pl = window_power(t, y, lo, hi, taper_name)
        Pfl = None
        if af is not None:
            _, Pd = window_power(t, np.asarray(y) - np.asarray(levels[2]), lo, hi, taper_name)
            Pfl = (af + np.sqrt(Pd)) ** 2
        found = peaks(omega, Pl, w0, Pfl)
        res.level_peaks_all.append(found)
        res.level_peaks.append([p for p in found if p.above_floor is not False])
    for name in variants:
        wv = own_fwhm(name, n, dt)
        _, Pv = window_power(t, levels[2], lo, hi, name)
        Pfv = None if err is None else floor_spectrum(t, err, lo, hi, name)[0]
        res.taper_peaks[name] = (wv, peaks(omega, Pv, wv, Pfv))
    return res


def match(target: float, candidates: Sequence[Peak], tol: float) -> Optional[Peak]:
    best = None
    for c in candidates:
        if abs(c.omega - target) <= tol and (best is None or abs(c.omega - target) < abs(best.omega - target)):
            best = c
    return best
