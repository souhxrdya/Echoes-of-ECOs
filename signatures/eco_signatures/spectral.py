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

The numerical floor of a spectrum is the spectrum of the level difference r_medium - r_fine in the same
window and taper (a conservative stand-in for the fine-level error, which is smaller by 2^p - 1).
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
    above_floor: bool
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


def peaks(omega: np.ndarray, P: np.ndarray, width0: float, P_floor: Optional[np.ndarray] = None,
          band=rules.SPECTRUM_BAND, prominence: float = rules.PEAK_PROMINENCE, profile=None) -> List[Peak]:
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
        ratio = None if pf is None else float(p[k] / max(pf[k], 1e-300))
        above = True if ratio is None else ratio >= rules.PEAK_LEVEL_FLOOR ** 2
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
    level_peaks: List[List[Peak]] = field(default_factory=list)
    taper_peaks: dict = field(default_factory=dict)
    omega: Optional[np.ndarray] = None
    P: Optional[np.ndarray] = None
    P_floor: Optional[np.ndarray] = None


def analyse_window(t: np.ndarray, levels: Sequence[np.ndarray], lo: float, hi: float,
                   taper_name: str = rules.TAPERS[0], variants: Sequence[str] = rules.TAPERS[1:]) -> SpectrumResult:
    """Peaks of the fine level with the floor from r_medium - r_fine; the same analysis on every level and
    with the variant tapers, for the level-wise (numerical) and method spreads of each peak."""
    m = (t >= lo) & (t <= hi)
    n, dt = int(m.sum()), float(t[1] - t[0])
    w0 = own_fwhm(taper_name, n, dt)
    omega, P = window_power(t, levels[2], lo, hi, taper_name)
    _, Pf = window_power(t, levels[1] - levels[2], lo, hi, taper_name)
    res = SpectrumResult((lo, hi), taper_name, w0, peaks(omega, P, w0, Pf, profile=own_profile(taper_name, n, dt)),
                         omega=omega, P=P, P_floor=Pf)
    for y in levels:
        _, Pl = window_power(t, y, lo, hi, taper_name)
        res.level_peaks.append(peaks(omega, Pl, w0))
    for name in variants:
        _, Pv = window_power(t, levels[2], lo, hi, name)
        res.taper_peaks[name] = (own_fwhm(name, n, dt), peaks(omega, Pv, own_fwhm(name, n, dt)))
    return res


def match(target: float, candidates: Sequence[Peak], tol: float) -> Optional[Peak]:
    best = None
    for c in candidates:
        if abs(c.omega - target) <= tol and (best is None or abs(c.omega - target) < abs(best.omega - target)):
            best = c
    return best
