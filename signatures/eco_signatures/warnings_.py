"""Warnings: suspicious patterns that need a follow-up test before a residual is read either way.

States: NOT_RAISED, RAISED (trigger met, follow-up inconclusive), CLEARED (benign reading holds),
CONFIRMED (adverse reading holds), NOT_APPLICABLE.  A warning never discards a measurement.

* BH_DEFICIT (window W): kappa_W = ||psi_ECO||_W / ||psi_BH||_W < 1, i.e. less late signal than the BH.
  Follow-up: the fraction of the residual explained by a multiple of the BH signal itself at zero lag
  (f_0), and the fraction of the *remainder* r - c_0 psi_BH explained by the best single delayed copy of
  the BH prompt segment (f_E, delays >= 20 M).  CONFIRMED (the residual is mostly removal of the BH
  response) if f_0 >= DEFICIT_F0; CLEARED (a delayed copy, not the BH itself, explains it) if f_0 <
  DEFICIT_F0 and the delayed copy explains at least DEFICIT_FE of the whole residual; RAISED otherwise.
  The zero-lag fraction decides because a delayed copy of a damped sinusoid is a rescaled copy: for a
  residual made of BH ringing, any delay "explains" it as well as zero lag (found in development on BS:
  f_0 = 0.992, f_E = 0.98 on the full residual), so the delayed fit cannot clear a deficit that the
  zero-lag fit already explains.
* PRE_ONSET: residual above its numerical floor in [100, t_c(8)), before any reflection at the interface
  can arrive.  Follow-up: CLEARED if the content converges away with resolution (numerical), CONFIRMED if
  it is resolution-independent (not attributable to the interface).  NOT_APPLICABLE without an interface.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.signal import correlate

from . import rules
from .evidence import ladder, window_evidence, window_mask
from .measures import causal_onset


def bh_deficit(entry, name: str = "L", level: int = 2) -> dict:
    t = entry.t
    m = window_mask(t, name)
    a, b = entry.eco[level][m], entry.bh[level][m]
    r = entry.res[level][m]
    kappa = float(np.linalg.norm(a) / np.linalg.norm(b))
    out = {"name": "BH_DEFICIT", "window": name, "kappa": kappa}
    if kappa >= 1.0:
        return {**out, "state": "NOT_RAISED"}
    rr, bb = float(r @ r), float(b @ b)
    c0 = float(r @ b) / bb
    f0 = c0 * c0 * bb / rr
    rem = r - c0 * b
    # best delayed copy of the BH prompt segment [100, 190) with delay >= 20 M, fitted to the remainder
    g = np.where(window_mask(t, "PR"), entry.bh[level], 0.0)
    full_r = np.zeros_like(t)
    full_r[m] = rem
    num = correlate(full_r, g, mode="full", method="fft")[t.size - 1:]
    den = correlate(m.astype(float), g * g, mode="full", method="fft")[t.size - 1:]
    lags = np.arange(t.size) * (t[1] - t[0])
    ok = (lags >= 20.0) & (den > 1e-12 * float(g @ g))
    fE, sE, remf = 0.0, None, float(rem @ rem) / rr
    if ok.any() and remf > 0:
        frac = np.where(ok, num ** 2 / np.where(ok, den, 1.0) / float(rem @ rem), -np.inf)
        k = int(np.argmax(frac))
        fE, sE = float(frac[k]), float(lags[k])
    if f0 >= rules.DEFICIT_F0:
        state, why = "CONFIRMED", "the residual is mostly the removal of (a multiple of) the BH signal at zero lag"
    elif fE * remf >= rules.DEFICIT_FE:
        state, why = "CLEARED", "a delayed copy of the BH prompt explains the residual"
    else:
        state, why = "RAISED", "follow-up inconclusive"
    return {**out, "state": state, "reason": why, "f_0": f0, "c_0": c0, "remainder_fraction": remf,
            "f_E_of_remainder": fE, "best_delay": sE}


def pre_onset(entry) -> dict:
    tc = causal_onset(entry, 8)
    if tc is None:
        return {"name": "PRE_ONSET", "state": "NOT_APPLICABLE", "reason": "no sharp interface"}
    lo, hi = 100.0, tc
    if hi <= lo + 5.0:
        return {"name": "PRE_ONSET", "state": "NOT_APPLICABLE", "reason": f"t_c(8) = {tc:.1f} leaves no window"}
    ev = window_evidence(entry, "P", (lo, hi))
    m = (entry.t >= lo) & (entry.t < hi)
    rms = [float(np.sqrt(np.mean(y[m] ** 2))) for y in entry.res]
    out = {"name": "PRE_ONSET", "window": [lo, hi], "t_c8": tc, "rms_levels": rms, "floor_rms": ev.e_rms,
           "snr_num": ev.snr_num}
    if not ev.quantified:
        return {**out, "state": "RAISED", "reason": "floor unknown in the pre-onset window"}
    if not ev.resolved:
        return {**out, "state": "NOT_RAISED", "reason": "pre-onset residual below 10x its numerical floor"}
    lad = ladder([np.array([x]) for x in rms], entry.declared_order["residual"],
                 norm=lambda x: float(abs(x[0])))
    if rms[0] > rms[1] > rms[2] and lad.p_obs is not None and lad.p_obs > 1.0:
        return {**out, "state": "CLEARED", "reason": f"decreases with resolution (p_obs = {lad.p_obs:.2f}): numerical"}
    return {**out, "state": "CONFIRMED", "reason": "resolved and not decreasing with resolution"}
