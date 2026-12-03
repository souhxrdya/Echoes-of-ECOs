"""Cavity picture from the exported reflection coefficients (GS, WH).

Both coefficients are referenced to the same seam plane (the interface), with the library's convention:
interface A e^{-i w (x-x_p)} + R_i A e^{+i w (x-x_p)}, barrier C e^{+i w (x-x_p)} + R_b C e^{-i w (x-x_p)}.
For coefficients at one common plane the loop function is L = R_b R_i, and the round-trip (loop) delay is
tau_loop = d arg L / d omega = tau_b + tau_i, quoted only where both delays are RESOLVED (library rule).

A pole omega_n = omega_R + i omega_I of the cavity satisfies L(omega_n) = 1.  For a long-lived pole,
expanding about the real axis gives the two first-order conditions used here:

* resonance:  arg L(omega_R) = 2 pi k (mod 2 pi), corrected by -omega_I d ln|L|/d omega;
* damping:    omega_I ~ ln|L(omega_R)| / tau_loop(omega_R)   (the amplitude lost per round trip).

These are approximations (first order in omega_I, single cavity); they are used as consistency checks
between the real-axis coefficients and the complex poles (library modes, or stable time-domain
components), never to define a mode.  For WH the interface coefficient already contains the throat
and the opposite exterior (R_eff = r + t^2 R_far/(1 - r R_far)), so L describes the full two-sided
structure seen from one exterior.  The coefficients and the modes come from the same frozen equations by
different computations; agreement is internal consistency, not an independent physics benchmark.
"""
from __future__ import annotations

import math
from typing import List, Optional

import numpy as np


def loop(refl) -> dict:
    """Loop function on the reflectivity grid with its phase, delay and validity mask."""
    w = refl.omega
    Ri, Rb = refl.interface.R, refl.barrier.R
    L = Rb * Ri
    ok = refl.interface.resolved & refl.barrier.resolved
    tau = refl.interface.tau + refl.barrier.tau
    return {"omega": w, "L": L, "absL": np.abs(L), "tau_loop": tau, "ok": ok,
            "absRi": np.abs(Ri), "absRb": np.abs(Rb), "tau_i": refl.interface.tau, "tau_b": refl.barrier.tau}


def _segments(mask: np.ndarray) -> List[tuple]:
    out, start = [], None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        if (not v or i == mask.size - 1) and start is not None:
            end = i if v else i - 1
            if end - start >= 4:
                out.append((start, end))
            start = None
    return out


def at(lp: dict, omega_r: float) -> Optional[dict]:
    """|L|, tau_loop and the predicted damping at a real frequency (None outside the resolved region)."""
    w = lp["omega"]
    if not (w[0] <= omega_r <= w[-1]):
        return None
    k = int(np.searchsorted(w, omega_r))
    nb = slice(max(k - 2, 0), min(k + 2, w.size))
    if not np.all(lp["ok"][nb]):
        return None
    absL = float(np.interp(omega_r, w, lp["absL"]))
    tau = float(np.interp(omega_r, w, lp["tau_loop"]))
    phase = float(np.angle(np.interp(omega_r, w, lp["L"].real) + 1j * np.interp(omega_r, w, lp["L"].imag)))
    lnL = np.log(lp["absL"])
    dlnL = float(np.interp(omega_r, w, np.gradient(lnL, w)))
    im_pred = math.log(absL) / tau if tau > 0 else None
    return {"omega": omega_r, "absL": absL, "tau_loop": tau, "arg_L": phase, "dlnL_domega": dlnL,
            "im_pred": im_pred,
            "phase_residual": None if im_pred is None else float(np.angle(np.exp(1j * (phase + dlnL * im_pred))))}


def resonances(lp: dict, min_absL: float = 0.05) -> List[dict]:
    """Real frequencies where arg L crosses 2 pi k (within resolved segments) and the first-order damping
    ln|L|/tau_loop there; |L| below ``min_absL`` gives no usable resonance."""
    out = []
    w = lp["omega"]
    for a, b in _segments(lp["ok"]):
        ph = np.unwrap(np.angle(lp["L"][a:b + 1]))
        n = ph / (2 * np.pi)
        for j in range(n.size - 1):
            lo, hi = sorted((n[j], n[j + 1]))
            k = math.floor(hi)
            if lo < k <= hi and k != hi or (lo < k and k == hi):
                f = (k - n[j]) / (n[j + 1] - n[j])
                wr = float(w[a + j] + f * (w[a + j + 1] - w[a + j]))
                info = at(lp, wr)
                if info is None or info["absL"] < min_absL:
                    continue
                out.append({"omega_R": wr, "absL": info["absL"], "tau_loop": info["tau_loop"],
                            "im_pred": info["im_pred"],
                            "kind": "phase-increasing" if n[j + 1] > n[j] else "phase-decreasing"})
    return out


def compare(lp: dict, omega: complex) -> Optional[dict]:
    """Cavity consistency of a complex frequency: predicted damping at its real part and the resonance phase."""
    info = at(lp, omega.real)
    if info is None or info["im_pred"] is None:
        return None
    return {**info, "im_actual": omega.imag,
            "im_ratio_pred_over_actual": info["im_pred"] / omega.imag if omega.imag else None,
            "quality": omega.real / (2 * abs(omega.imag))}
