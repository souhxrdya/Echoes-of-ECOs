"""Late amplitude and energy measures, residual onset and the practical causal onset.

All amplitudes are ratios to A_ref = max|psi_BH| on [100, 190) of the same level (the BH prompt peak of
experiment E0, 0.622025).  Energies use the radiation-limit flux proxy E_W[y] = C_l int_W y^2 dt with
C_l = (l+2)!/((l-2)! 16 pi) at the finite observer r* = 95 M (not the energy radiated to infinity).  Every
measure is evaluated on the three levels and graded in its own units (evidence.scalar_uncertainty).  These
are properties of the stored response to E0, not detector observables: the library measured that the
residual changes by 28-48% per unit of source width, so amplitudes and energies are experiment-specific.
"""
from __future__ import annotations

import math
from typing import Callable, Optional

import numpy as np

from . import rules
from .compat import trapezoid
from .evidence import scalar_uncertainty, window_mask


def C_ell(ell: int = 2) -> float:
    return math.factorial(ell + 2) / math.factorial(ell - 2) / (16.0 * math.pi)


def a_ref(t: np.ndarray, bh: np.ndarray) -> float:
    return float(np.max(np.abs(bh[(t >= 100.0) & (t < 190.0)])))


def energy(t: np.ndarray, y: np.ndarray, name: str) -> float:
    m = window_mask(t, name)
    return C_ell() * float(trapezoid(y[m] ** 2, t[m]))


def causal_onset(entry, n: float = rules.ONSET_N_DEFAULT) -> Optional[float]:
    """t_c(n) = x_s + x_o - 2 x_int - n sigma: earliest arrival at the observer of a deviation caused at the
    interface by the part of the Gaussian above exp(-n^2/2) of its peak (unit speed in r*).  A practical,
    threshold-dependent bound, not an echo arrival time.  None without a sharp interface (BS)."""
    if entry.x_interface is None:
        return None
    e = entry.experiment
    return float(e["source_global_rstar"] + e["observer_global_rstar"] - 2 * entry.x_interface - n * e["sigma"])


def first_exceedance(t: np.ndarray, y: np.ndarray, level: float, t_min: float = 0.0) -> Optional[float]:
    """First time (linear interpolation) at which |y| reaches ``level``, searching from ``t_min``."""
    a = np.abs(y)
    idx = np.flatnonzero((a >= level) & (t >= t_min))
    if idx.size == 0:
        return None
    k = int(idx[0])
    if k == 0 or t[k - 1] < t_min:
        return float(t[k])
    a0, a1 = a[k - 1], a[k]
    return float(t[k - 1] + (level - a0) / (a1 - a0) * (t[k] - t[k - 1]))


def per_level(entry, fn: Callable[[int], Optional[float]], p_decl: Optional[float] = None) -> dict:
    """Evaluate fn(level index) on the three levels and grade it; returns a measurement dict."""
    vals = [fn(i) for i in range(3)]
    ev = scalar_uncertainty(vals, p_decl if p_decl is not None else entry.declared_order["residual"])
    return {"value": vals[2], **ev.as_dict()}


def amplitude_energy(entry) -> dict:
    """Amplitude and energy measures of the residual observable and of the total ECO signal."""
    t = entry.t
    refs = [a_ref(t, entry.bh[i]) for i in range(3)]
    e_bh_pr = [energy(t, entry.bh[i], "PR") for i in range(3)]
    out = {"A_ref": per_level(entry, lambda i: refs[i], 4)}
    for w in ("PR", "L", "L1", "L2", "F"):
        m = window_mask(t, w)
        out[f"A_res_{w}"] = per_level(entry, lambda i, m=m: float(np.max(np.abs(entry.res[i][m]))) / refs[i])
        out[f"t_peak_res_{w}"] = per_level(entry, lambda i, m=m: float(t[m][np.argmax(np.abs(entry.res[i][m]))]))
        out[f"E_res_frac_{w}"] = per_level(entry, lambda i, w=w: energy(t, entry.res[i], w) / e_bh_pr[i])
        out[f"A_tot_{w}"] = per_level(entry, lambda i, m=m: float(np.max(np.abs(entry.eco[i][m]))) / refs[i])
        out[f"kappa_{w}"] = per_level(entry, lambda i, m=m: float(np.linalg.norm(entry.eco[i][m]) /
                                                                np.linalg.norm(entry.bh[i][m])))
    out["late_fraction_eco"] = per_level(entry, lambda i: energy(t, entry.eco[i], "L") / energy(t, entry.eco[i], "F"))
    out["late_fraction_bh"] = per_level(entry, lambda i: energy(t, entry.bh[i], "L") / energy(t, entry.bh[i], "F"), 4)
    out["energy_note"] = ("flux proxy C_l int psi^2 dt at r* = 95 M; fractions of the BH prompt energy on [100, 190); "
                          "kappa_W = ||psi_ECO||_W / ||psi_BH||_W (< 1: less signal than the BH in W)")
    return out


def onset(entry, levels=(1e-6, 1e-3)) -> dict:
    """Measured residual onset (first |r| >= level x A_ref after t = 20 M) against the causal onset t_c(n).

    The search starts at 20 M to skip the start-up transient of the initial data at the observer."""
    t = entry.t
    refs = [a_ref(t, entry.bh[i]) for i in range(3)]
    out = {"t_c": {str(n): causal_onset(entry, n) for n in rules.ONSET_N_REPORTED},
           "x_interface": entry.x_interface, "measured": {}}
    for lev in levels:
        out["measured"][f"{lev:g}"] = per_level(
            entry, lambda i, lev=lev: first_exceedance(t, entry.res[i], lev * refs[i], 20.0))
    return out
