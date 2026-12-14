"""Comparison mathematics (METHOD.md, secs. 3-4).

A window's samples are gated (rectangular or Tukey with ramps inside the window) and placed in a zero frame.  The
frame's zeros define the gated segment; no sample outside the window or the record is used.  Time shifts move the
gated segment as a block (exact at integer lags, the frame's trigonometric interpolant between them) and the phase
rotation R_phi multiplies the positive-frequency bins by exp(-i phi).  Both are isometries of the frame, the rotated
or shifted segment is never truncated back to the window, and the overlap is

    <a, R_phi S_tau b> = s * ( c0 + Re[exp(i phi) Z(tau)] ),   Z(tau) = sum_k X_k e^{i w_k tau}

with X_k = 2 A_k conj(B_k) (white, every bin 0 < k <= (nf-1)/2 of the odd frame) or A_k conj(B_k) w_k (noise-weighted,
bins in the band; no zero-frequency term).  Frames are odd, so there is no Nyquist bin and every shift and rotation is
an exact isometry.  The maximum over phi is c0 + |Z| (closed form); tau is maximized on the
integer-lag grid and refined by a bounded scalar optimizer on Z itself.  Mismatches at an optimum are evaluated in
the distance form ||a^ - T b^||^2 / 2, which does not lose the small mismatches to cancellation.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal.windows import tukey

from . import conventions as C


# ------------------------------------------------------------------------------------------------ frames and gates
@dataclass(frozen=True)
class Frame:
    i0: int          # first record index of the window
    n: int           # number of window samples
    nf: int          # frame length (odd: no Nyquist bin)
    off: int         # frame index of the window's first sample
    dt: float
    bounds: tuple    # (lo, hi, closed_right)

    @property
    def omega(self) -> np.ndarray:
        return 2.0 * np.pi * np.fft.rfftfreq(self.nf, self.dt)


def window_indices(t: np.ndarray, bounds: tuple) -> np.ndarray:
    """Record indices of a window, with the stage-3 convention (evidence.window_mask)."""
    lo, hi, closed = bounds
    m = (t >= lo) & ((t <= hi) if closed else (t < hi))
    idx = np.flatnonzero(m)
    if idx.size == 0 or np.any(np.diff(idx) != 1):
        raise ValueError(f"window {bounds} is empty or not contiguous on the record")
    return idx


def make_frame(t: np.ndarray, bounds: tuple, pad: int = C.PAD_FACTOR, shift_room: float = C.SHIFT_FRAME,
               extra: int = 0) -> Frame:
    idx = window_indices(t, bounds)
    dt = float(t[1] - t[0])
    margin = int(math.ceil(shift_room / dt)) + 2
    need = pad * idx.size + 2 * margin + extra
    return Frame(int(idx[0]), int(idx.size), odd_fast_len(need), margin, dt, tuple(bounds))


def odd_fast_len(need: int) -> int:
    """Smallest odd 3^a 5^b 7^c >= need.  An odd frame has no Nyquist bin, so every nonzero bin has a conjugate
    partner and sub-sample shifts and phase rotations are exact isometries of the frame."""
    best = None
    p3 = 1
    while p3 < 4 * need:
        p5 = p3
        while p5 < 4 * need:
            p7 = p5
            while p7 < 4 * need:
                if p7 >= need and (best is None or p7 < best):
                    best = p7
                p7 *= 7
            p5 *= 5
        p3 *= 3
    return int(best)


def gate(n: int, ramp: float, dt: float) -> np.ndarray:
    """Rectangular (ramp 0) or Tukey gate with ramps of the given duration inside the window."""
    if ramp <= 0:
        return np.ones(n)
    alpha = min(1.0, 2.0 * ramp / ((n - 1) * dt))
    return tukey(n, alpha)


def place(frame: Frame, seg: np.ndarray) -> np.ndarray:
    buf = np.zeros(frame.nf)
    buf[frame.off:frame.off + seg.size] = seg
    return buf


def segment(frame: Frame, x: np.ndarray, ramp: float) -> np.ndarray:
    """The gated window samples of a record x (record grid)."""
    s = np.asarray(x[frame.i0:frame.i0 + frame.n], dtype=float)
    return s * gate(frame.n, ramp, frame.dt)


def spectrum(frame: Frame, seg: np.ndarray) -> np.ndarray:
    return np.fft.rfft(place(frame, seg))


# ------------------------------------------------------------------------------------------------ inner products
@dataclass
class Space:
    """An inner-product space on a frame: white (every bin, with the zero-frequency term) or noise-weighted
    (bins of the band with weights)."""
    frame: Frame
    bins: np.ndarray            # rfft bins carrying a rotatable term
    w: np.ndarray               # weight per bin (white: 2; noise: band weight)
    white: bool
    scale: float

    @property
    def omega(self) -> np.ndarray:
        return self.frame.omega[self.bins]

    def inner(self, A: np.ndarray, B: np.ndarray) -> float:
        s = np.sum((A[self.bins] * np.conj(B[self.bins])).real * self.w)
        if self.white:
            s += (A[0] * B[0]).real
        return float(self.scale * s)

    def norm(self, A: np.ndarray) -> float:
        return math.sqrt(max(self.inner(A, A), 0.0))

    def cross(self, A: np.ndarray, B: np.ndarray) -> "Cross":
        X = A[self.bins] * np.conj(B[self.bins]) * self.w
        c0 = float((A[0] * B[0]).real) if self.white else 0.0
        return Cross(X, self.bins, self.omega, c0, self.scale, self.frame)

    def transform(self, B: np.ndarray, tau: float, phi: float, amp: float = 1.0) -> np.ndarray:
        """Spectrum of amp * R_phi S_tau b (every positive-frequency bin shifted and rotated; the zero-frequency bin,
        shift-invariant, is left unrotated)."""
        om = self.frame.omega
        out = B * np.exp(-1j * (om * tau + phi))
        out[0] = B[0]
        return amp * out


def white_space(frame: Frame) -> Space:
    if frame.nf % 2 == 0:
        raise ValueError("frames are odd (no Nyquist bin)")
    nb = frame.nf // 2 + 1
    return Space(frame, np.arange(1, nb), np.full(nb - 1, 2.0), True, frame.dt / frame.nf)


def noise_space(frame: Frame, bins: np.ndarray, w: np.ndarray) -> Space:
    # Delta f is proportional to 1 / nf; the remaining constants are common to every frame and cancel.
    return Space(frame, np.asarray(bins), np.asarray(w, dtype=float), False, 2.0 / frame.nf)


@dataclass
class Cross:
    X: np.ndarray
    bins: np.ndarray
    omega: np.ndarray
    c0: float
    scale: float
    frame: Frame

    def Z(self, tau: float) -> complex:
        return complex(np.sum(self.X * np.exp(1j * self.omega * tau)))

    def overlap(self, tau: float, phi: Optional[float]) -> float:
        """Overlap at (tau, phi); phi None maximizes over phi in closed form."""
        z = self.Z(tau)
        rot = abs(z) if phi is None else (np.exp(1j * phi) * z).real
        return self.scale * (self.c0 + rot)

    def grid(self, lmax: int) -> tuple:
        """(lags, Z at integer lags -lmax..lmax), via one inverse FFT of the frame."""
        nf = self.frame.nf
        Y = np.zeros(nf, dtype=complex)
        Y[self.bins] = self.X
        z = np.fft.ifft(Y) * nf
        lags = np.arange(-lmax, lmax + 1)
        return lags, z[lags % nf]


def _newton_polish(cr: Cross, tau: float, best: float, lo: float, hi: float, phase: bool, steps: int = 4) -> tuple:
    """Newton iterations on F'(tau) = 0, F = |Z|^2 (phase maximized) or Re Z (time only).  Near the maximum the
    overlap is flat to rounding, so a step is judged by the stationarity residual |F'|: it is kept when it stays in
    [lo, hi], reduces |F'| and does not lower the overlap by more than rounding."""
    om, X = cr.omega, cr.X

    def deriv(x):
        e = X * np.exp(1j * om * x)
        z, z1, z2 = complex(np.sum(e)), complex(np.sum(1j * om * e)), complex(np.sum(-(om ** 2) * e))
        if phase:
            return 2.0 * (np.conj(z) * z1).real, 2.0 * ((np.conj(z1) * z1).real + (np.conj(z) * z2).real)
        return z1.real, z2.real

    g, h = deriv(tau)
    for _ in range(steps):
        if not (h < 0 and math.isfinite(g)) or g == 0.0:
            break
        new = tau - g / h
        if not (lo <= new <= hi):
            break
        g_new, h_new = deriv(new)
        v = cr.overlap(new, None if phase else 0.0)
        if abs(g_new) >= abs(g) or v < best - 1e-12 * abs(best):
            break
        tau, best, g, h = new, max(v, best), g_new, h_new
    return float(tau), float(cr.overlap(tau, None if phase else 0.0))


def optimize(cr: Cross, shift_max: float, phase: bool, method: str = "brent") -> dict:
    """Maximize the overlap over |tau| <= shift_max (and phi when ``phase``).  Returns tau, phi, overlap and a
    boundary flag.  ``method``: "brent" (bounded refinement on the trigonometric polynomial, production) or
    "parabolic" (vertex of the parabola through the best lag and its neighbours, a variant)."""
    dt = cr.frame.dt
    lmax = int(math.floor(shift_max / dt + 1e-12))
    lags, z = cr.grid(lmax)
    vals = cr.scale * (cr.c0 + (np.abs(z) if phase else z.real))
    j = int(np.argmax(vals))
    f = (lambda tau: -cr.overlap(tau, None if phase else 0.0))
    if method == "brent":
        lo = max(-shift_max, (lags[j] - 1) * dt)
        hi = min(shift_max, (lags[j] + 1) * dt)
        res = minimize_scalar(f, bounds=(lo, hi), method="bounded", options={"xatol": C.XATOL})
        tau = float(res.x)
        best = -float(res.fun)
        if vals[j] > best:            # the refinement never returns a worse point than the grid
            tau, best = float(lags[j] * dt), float(vals[j])
        # bounded Brent does not evaluate the interval ends: check them explicitly
        for edge in (lo, hi):
            v = -f(edge)
            if v > best:
                tau, best = float(edge), float(v)
        # Newton polish on the stationarity condition (analytic derivatives of the trigonometric polynomial): the
        # overlap is flat at its maximum, so the bracket alone locates tau only to ~sqrt(roundoff)
        tau, best = _newton_polish(cr, tau, best, lo, hi, phase)
    elif method == "parabolic":
        if 0 < j < lags.size - 1:
            y0, y1, y2 = vals[j - 1], vals[j], vals[j + 1]
            den = y0 - 2 * y1 + y2
            d = 0.5 * (y0 - y2) / den if den < 0 else 0.0
            tau = float((lags[j] + max(-0.5, min(0.5, d))) * dt)
        else:
            tau = float(lags[j] * dt)
        tau = max(-shift_max, min(shift_max, tau))
        best = -f(tau)
    else:
        raise ValueError(method)
    zt = cr.Z(tau)
    phi = float(-np.angle(zt)) if phase else 0.0
    boundary = abs(abs(tau) - shift_max) <= C.BOUNDARY_TOL * dt
    return {"tau": tau, "phi": phi, "overlap": best, "boundary": bool(boundary)}


# ------------------------------------------------------------------------------------------------ statistics
def normalized_distance_sq(sp: Space, A: np.ndarray, B: np.ndarray, D: Optional[np.ndarray] = None) -> float:
    """||a/|a| - b/|b|||^2 at zero shift and phase (= 2 M_SC).  With D = spectrum of (a - b) known exactly, the
    difference of the unit vectors is formed without cancellation:
    a^ - b^ = d/|a| + b (|b| - |a|) / (|a||b|),  |b| - |a| = -(2<b,d> + |d|^2) / (|a| + |b|)."""
    na, nb = sp.norm(A), sp.norm(B)
    if na == 0 or nb == 0:
        return float("nan")
    if D is None:
        U = A / na - B / nb
    else:
        dn = -(2.0 * sp.inner(B, D) + sp.inner(D, D)) / (na + nb)
        U = D / na + B * (dn / (na * nb))
    return sp.inner(U, U)


def support_loss(sp: Space, B: np.ndarray, tau: float, phi: float) -> float:
    """Fraction of ||b_W||^2 that R_phi S_tau moves outside the window (white frame)."""
    y = np.fft.irfft(sp.transform(B, tau, phi), sp.frame.nf)
    tot = float(np.sum(y * y))
    if tot <= 0:
        return float("nan")
    inside = float(np.sum(y[sp.frame.off:sp.frame.off + sp.frame.n] ** 2))
    return max(0.0, 1.0 - inside / tot)


def mismatch_opt(sp: Space, A: np.ndarray, B: np.ndarray, shift_max: float, phase: bool,
                 method: str = "brent", with_support: bool = False) -> dict:
    """1 - max overlap / norms, evaluated in the distance form at the optimum, with the optimum's nuisances."""
    na, nb = sp.norm(A), sp.norm(B)
    if not (na > 0 and nb > 0):
        return {"M": float("nan"), "tau": float("nan"), "phi": float("nan"), "A": float("nan"),
                "boundary": False, "state": "UNDEFINED"}
    opt = optimize(sp.cross(A, B), shift_max, phase, method)
    TB = sp.transform(B, opt["tau"], opt["phi"])
    U = A / na - TB / nb
    M = 0.5 * sp.inner(U, U)
    out = {"M": float(M), "tau": opt["tau"], "phi": opt["phi"], "A": float(opt["overlap"] / nb ** 2),
           "boundary": opt["boundary"], "norm_ratio": float(na / nb)}
    if with_support and sp.white:
        out["support_loss"] = support_loss(sp, B, opt["tau"], opt["phi"])
    return out


def fixed_alignment(sp: Space, A: np.ndarray, B: np.ndarray, tau: float, phi: float, amp: float,
                    ref_norm: float) -> dict:
    """Mismatch and amplitude-sensitive distance with a fixed (tau, phi, amp) (prompt-anchored statistics)."""
    na, nb = sp.norm(A), sp.norm(B)
    TB = sp.transform(B, tau, phi)
    if na > 0 and nb > 0:
        U = A / na - TB / nb
        M = 0.5 * sp.inner(U, U)
    else:
        M = float("nan")
    Dv = A - amp * TB
    return {"M": float(M), "D": float(math.sqrt(max(sp.inner(Dv, Dv), 0.0)) / ref_norm)}


# ------------------------------------------------------------------------------------------------ unknown mass
class SupportError(ValueError):
    """A rescaled record would need samples that were never computed (METHOD.md sec. 5)."""


def record_support(x: np.ndarray) -> int:
    """Index of the last sample of x's leading run of finite samples from its first sample (its computed support)."""
    x = np.asarray(x, dtype=float)
    bad = np.flatnonzero(~np.isfinite(x))
    k = x.size - 1 if bad.size == 0 else int(bad[0]) - 1
    if k < 5:
        raise SupportError("the record has no computed support from its first sample")
    return k


def rescaled_times(tw, mu: float, pivot: float = 0.0) -> np.ndarray:
    """The times of the record x at which x(pivot + (t - pivot)/mu) is read, for the times tw of the other clock."""
    return pivot + (np.asarray(tw, dtype=float) - pivot) / mu


class Rescaled:
    """A record read on another clock: x(pivot + (t - pivot)/mu), mu = M_x / M_ref (METHOD.md sec. 5).

    A not-a-knot spline (``order`` 3 or 5) runs through every ``stride``-th sample of the record's computed support.
    Values are given only where every needed time lies in [t_0, t_last - edge]; anything else raises SupportError (no
    extrapolation, no zero fill).  At mu = 1 with stride 1 the record's own samples are returned."""

    def __init__(self, x: np.ndarray, t: np.ndarray, order: int = 3, stride: int = 1,
                 edge: float = C.MASS_FIT["record_edge"]):
        from scipy.interpolate import CubicSpline, make_interp_spline
        x = np.asarray(x, dtype=float)
        t = np.asarray(t, dtype=float)
        k = record_support(x)
        ts, ys = t[:k + 1:stride], x[:k + 1:stride]
        if order == 3:
            self.f = CubicSpline(ts, ys)
        elif order == 5:
            self.f = make_interp_spline(ts, ys, k=5)
        else:
            raise ValueError(f"spline order {order}: 3 or 5")
        self.x, self.stride, self.order = x, stride, order
        self.lo, self.hi = float(t[0]), float(t[k]) - edge

    def require(self, tw, mus, pivot: float = 0.0) -> None:
        """Refuse the window tw and the mu values (the range's ends) when a needed time leaves the usable support.
        The needed time is monotonic in t and in mu, so the corners of the range decide."""
        tw = np.asarray(tw, dtype=float)
        for mu in mus:
            s = rescaled_times(tw[[0, -1]], mu, pivot)
            if s.min() < self.lo or s.max() > self.hi:
                raise SupportError(f"mu = {mu:g} about t = {pivot:g} M needs the record on [{s.min():.4f}, "
                                   f"{s.max():.4f}] M; its usable support is [{self.lo:.4f}, {self.hi:.4f}] M")

    def __call__(self, tw, mu: float, pivot: float = 0.0, idx: Optional[np.ndarray] = None) -> np.ndarray:
        if mu == 1.0 and self.stride == 1 and idx is not None:
            return np.array(self.x[idx])                 # the record's own samples at mu = 1
        s = rescaled_times(tw, mu, pivot)
        if s.min() < self.lo or s.max() > self.hi:
            raise SupportError(f"mu = {mu:g} needs the record on [{s.min():.4f}, {s.max():.4f}] M; usable support "
                               f"[{self.lo:.4f}, {self.hi:.4f}] M")
        return np.asarray(self.f(s), dtype=float)


class NativeSum:
    """A signal read from its runs' native fine samples (METHOD.md sec. 5, 'Comparison grid'): the sum over terms
    (t, psi, c) of c S(s), S the not-a-knot cubic spline through one run's native samples (the samples stage 3's
    common grid was resampled from, by the same spline).  The runs are kept apart (QH: BH stage + stored correction).
    Values only where every needed time lies in [max t_0, min t_last - edge]; anything else raises SupportError."""

    def __init__(self, terms, edge: float = C.MASS_FIT["record_edge"]):
        from scipy.interpolate import CubicSpline
        self.parts = []
        lo, hi = -math.inf, math.inf
        for t, y, c in terms:
            t = np.asarray(t, dtype=float)
            y = np.asarray(y, dtype=float)
            if t.shape != y.shape or t.size < 6 or not np.all(np.diff(t) > 0):
                raise SupportError("a native record has no increasing time grid")
            k = record_support(y)
            sp = CubicSpline(t[:k + 1], y[:k + 1])
            self.parts.append((float(c), sp, sp.derivative()))
            lo, hi = max(lo, float(t[0])), min(hi, float(t[k]) - edge)
        if not self.parts or not hi > lo:
            raise SupportError("no usable native support")
        self.lo, self.hi = lo, hi

    def _check(self, s: np.ndarray) -> None:
        if s.size and (s.min() < self.lo or s.max() > self.hi):
            raise SupportError(f"the native records are needed on [{s.min():.4f}, {s.max():.4f}] M; usable support "
                               f"[{self.lo:.4f}, {self.hi:.4f}] M")

    def f(self, s) -> np.ndarray:
        s = np.asarray(s, dtype=float)
        self._check(s)
        out = np.zeros(s.shape)
        for c, sp, _ in self.parts:
            out = out + c * sp(s)
        return out

    def df(self, s) -> np.ndarray:
        s = np.asarray(s, dtype=float)
        self._check(s)
        out = np.zeros(s.shape)
        for c, _, d in self.parts:
            out = out + c * d(s)
        return out


def rescaled_window_peak(x: np.ndarray, t: np.ndarray, bounds: tuple, mu: float, pivot: float = 0.0,
                         edge: float = C.MASS_FIT["record_edge"]) -> float:
    """max |x| over the record samples inside the window ``bounds`` of the other clock, mapped to x's own clock by
    t -> pivot + (t - pivot)/mu (the stage-3 window peak at mu = 1).  SupportError when the mapped window leaves the
    usable support."""
    lo, hi, closed = bounds
    k = record_support(x)
    s_lo, s_hi = rescaled_times([lo, hi], mu, pivot)
    if s_lo < t[0] or s_hi > t[k] - edge:
        raise SupportError(f"window {bounds} at mu = {mu:g} needs [{s_lo:.4f}, {s_hi:.4f}] M; usable support "
                           f"[{t[0]:.4f}, {t[k] - edge:.4f}] M")
    tt = t[:k + 1]
    m = (tt >= s_lo) & ((tt <= s_hi) if closed else (tt < s_hi))
    return float(np.max(np.abs(np.asarray(x, dtype=float)[:k + 1][m])))
