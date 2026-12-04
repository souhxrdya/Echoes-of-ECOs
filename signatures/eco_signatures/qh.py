"""The QH cavity: the Oshita-Wang-Afshordi reflectivity with the Schwarzschild barrier.

QH reflectivity is not exported by the library (its planes were not reconciled with the analysis), so it
is rebuilt here from its definition (docs/METHOD.md, arXiv:1905.00464v3 Eqs. 2.13-2.16), at the global
plane x = 0 in the interface convention, and cross-checked against the frozen notebook declaration
(``quantum_horizon.reflection``).  The barrier coefficient for waves arriving from the horizon side is
computed with the library's validated barrier integrator (``reflection.barrier``, asymptotic outgoing
start) at the potential-free plane x = -40 (V ~ 1e-9 there) and moved to x = 0 by exp(-2 i w 40), exact in a
potential-free region.  Then L = R_b(0) R_QH(0) is the loop function and the stored correction is, by
construction, a geometric series C = C_1 / (1 - L): every further packet is the previous one times L.

What this module can test is therefore internal consistency between the time-domain production
records and the real-axis prescription (spacing of separated packets, amplitude ratio, and the hierarchy
identity R(E) = R(1e8) exp(8 i w ln(E / 1e8)), i.e. an exact frequency-independent extra delay of
8 ln(E/1e8) M), not an independent physics benchmark.
"""
from __future__ import annotations

import math
import sys
from typing import Optional

import numpy as np
from scipy.special import loggamma

from . import paths

KAPPA = 0.25          # surface gravity 1/(4M), M = 1
PLANE_NEAR_HORIZON = -40.0
DELTA = 5e-6          # local derivative step (the library's choice for group delays)


def owa_reflectivity(omega, EplM: float, gamma: float = 1.0) -> np.ndarray:
    """R(omega) = exp(-pi|w|/kappa) exp(-2 i Im log A) at the global plane x = 0 (interface convention),
    log A = (i q/k) ln[gamma q/(4 k E e^{-1/2})] + lnG(-2iq/k) - lnG(-iq/k) - lnG(1 - iq/k), q = |w|."""
    w = np.atleast_1d(np.asarray(omega, float))
    q = np.abs(w)
    out = np.ones(w.shape, complex)
    pos = q > 1e-14
    qq = q[pos]
    logA = (1j * qq / KAPPA * np.log(gamma * qq / (4 * KAPPA * EplM * math.exp(-0.5)))
            + loggamma(-2j * qq / KAPPA) - loggamma(-1j * qq / KAPPA) - loggamma(1 - 1j * qq / KAPPA))
    Rp = np.exp(-math.pi * qq / KAPPA) * np.exp(-2j * np.imag(logA))
    out[pos] = np.where(w[pos] >= 0, Rp, np.conj(Rp))
    return out


def _library():
    lib = str(paths.LIBRARY_ROOT)
    if lib not in sys.path:
        sys.path.insert(0, lib)
    from eco_library import quantum_horizon, reflection   # noqa: E402 (read-only use)
    return quantum_horizon, reflection


def library_reflectivity(omega, EplM: float) -> np.ndarray:
    qh_mod, _ = _library()
    return qh_mod.reflection(np.asarray(omega, float), EplM=EplM, gamma=1.0)


def barrier_plane0(omega, step: Optional[float] = None) -> np.ndarray:
    """R_b at x = 0 for waves incident from the horizon side (barrier convention)."""
    _, refl = _library()
    kw = {} if step is None else {"step": step}
    Rb, _, _ = refl.barrier(np.asarray(omega, float), PLANE_NEAR_HORIZON, **kw)
    return Rb * np.exp(-2j * np.asarray(omega, float) * (0.0 - PLANE_NEAR_HORIZON))


_RB_CACHE: dict = {}


def _barrier_on(allw: np.ndarray) -> np.ndarray:
    """barrier_plane0 on an exact frequency array, cached by the array's bytes (R_b does not depend on E_Pl M)."""
    import hashlib
    key = hashlib.sha1(np.ascontiguousarray(allw).tobytes()).hexdigest()
    if key not in _RB_CACHE:
        _RB_CACHE[key] = barrier_plane0(allw)
    return _RB_CACHE[key]


def loop(omega, EplM: float, Rb0: Optional[np.ndarray] = None) -> dict:
    """L, |L| and tau_loop = d arg L/d omega (local derivative) on a positive frequency grid."""
    w = np.asarray(omega, float)
    if Rb0 is None:
        allw = np.concatenate([w, w + DELTA, w - DELTA])
        Rb_all = _barrier_on(allw)
        n = w.size
        Rb0, Rbp, Rbm = Rb_all[:n], Rb_all[n:2 * n], Rb_all[2 * n:]
    else:
        Rbp = Rbm = None
    R0, Rp, Rm = (owa_reflectivity(x, EplM) for x in (w, w + DELTA, w - DELTA))
    L = Rb0 * R0
    out = {"omega": w, "L": L, "absL": np.abs(L), "Rb0": Rb0, "R_qh0": R0,
           "tau_qh": np.imag((Rp - Rm) / (2 * DELTA * R0))}
    if Rbp is not None:
        out["tau_b"] = np.imag((Rbp - Rbm) / (2 * DELTA * Rb0))
        out["tau_loop"] = out["tau_b"] + out["tau_qh"]
    return out


def predict_next_packet(t: np.ndarray, c: np.ndarray, t1: float, t_cut: float, EplM: float,
                        n_fft: int = 1 << 15, w_max: float = 1.5) -> dict:
    """Second packet predicted from the first: C_2(w) = C_1(w) L(w), with C_1 the stored correction on
    [0, t_cut] (smoothly tapered over the last 10 M).  Returns the predicted waveform on t."""
    dt = float(t[1] - t[0])
    win = np.where(t <= t_cut, 1.0, 0.0)
    ramp = (t > t_cut - 10.0) & (t <= t_cut)
    win[ramp] = 0.5 * (1 + np.cos(np.pi * (t[ramp] - (t_cut - 10.0)) / 10.0))
    c1 = c * win
    # rfft uses exp(-i w t); the physical spectrum is its conjugate, so the loop factor multiplies the
    # conjugate: C2_phys = C1_phys L  <=>  rfft(c2) = rfft(c1) conj(L).
    F = np.fft.rfft(c1, n_fft)
    w = 2 * np.pi * np.fft.rfftfreq(n_fft, dt)
    sel = (w > 1e-3) & (w <= w_max)
    Lw = np.zeros(w.shape, complex)
    lp = loop(w[sel], EplM)
    Lw[sel] = lp["L"]
    c2 = np.fft.irfft(F * np.conj(Lw), n_fft)[: t.size]
    return {"t": t, "c1": c1, "c2_pred": c2, "omega": w[sel], "L": lp["L"], "tau_loop": lp["tau_loop"],
            "C1_power": np.abs(F[sel]) ** 2}
