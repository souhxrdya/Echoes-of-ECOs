"""Late amplitude and energy measures, residual onset and the practical causal onset.

All amplitudes are ratios to A_ref = max|psi_BH| on [100, 190) of the same level (the BH prompt peak of
experiment E0, 0.622025).  Energies use the radiation-limit flux proxy E_W[y] = C_l int_W y^2 dt with
C_l = (l+2)!/((l-2)! 16 pi) at the finite observer r* = 95 M (not the energy radiated to infinity).  Every
measure is evaluated on the three levels and graded in its own units (evidence.scalar_uncertainty).  These
are properties of the stored response to E0, not detector observables: the library measured that the
residual changes by 28-48% per unit of source width, so amplitudes and energies are experiment-specific.

Uncertainty of a measure (``per_level`` with ``g``, a function of the (eco, bh, res) arrays of one level): the
refinement term from its three level values (sigma_num, state, sigma_kind: a NON_ASYMPTOTIC sigma is a descriptive
spread); the control term, the sum over the actual control-difference records acting on its inputs of
|g(base + difference) - g(base)| at the control's level (sigma_controls: ASSESSED, NOT_ASSESSED when no loaded control
acts on an input, with the part from the controls that do act kept as ``sigma_controls_partial``, a lower value;
LOST_IN_CONTROL when the measure is undefined under a control); the interpolation term, the same
with the signed interpolation estimate on the fine level (sigma_interp).  ``basis`` is COMPLETE when all three are
assessed, REFINEMENT_ONLY when one is missing (listed in ``missing``; ``sigma_total`` then sums only the assessed
terms and is a lower value), UNQUANTIFIED without a refinement estimate.  Window measures also carry the state of
their window's floor (``window_floor``).  An onset must clear the floor at its crossing (``onset``).

``sigma_total`` is a record: ``sigma_total_kind`` ESTIMATE when the refinement ladder is CONVERGED (a Richardson-type
estimate plus the assessed terms), DESCRIPTIVE when it is NON_ASYMPTOTIC (sigma_total then contains the descriptive
level spread and is no uncertainty), None when unquantified.  A decision on a measure uses evidence.decide with the
measure's ladder (its state, sigma_num and levels) and ``sigma_other`` = sigma_controls + sigma_interp (None unless
both are ASSESSED: an unknown term is never zero): ESTIMATE adds the CONVERGED sigma_num to it, LEVELS decides each
refinement level with sigma_other alone (a descriptive spread never enters a decision as an uncertainty).  This module
makes no decision on a scalar ladder: the onset floor test compares the threshold with the pointwise waveform floor
plus each level's own crest difference from the fine level, on every level (waveform floors, not a scalar sigma).
"""
from __future__ import annotations

import math
from typing import Callable, Optional

import numpy as np

from . import rules
from .compat import trapezoid
from .evidence import (ASSESSED, COMPLETE, CONVERGED, NON_ASYMPTOTIC, NOT_ASSESSED, REFINEMENT_ONLY, UNQUANTIFIED,
                       combine, scalar_uncertainty, window_mask)

ONSET_T_MIN = 20.0       # the onset search starts after the start-up transient of the initial data at the observer
LOST_IN_CONTROL = "LOST_IN_CONTROL"
_ACTS_ON = {"res": ("eco", "bh", "correction"), "eco": ("eco",), "bh": ("bh",)}   # control members acting on an input
SIGMA_TOTAL_KIND = {CONVERGED: "ESTIMATE", NON_ASYMPTOTIC: "DESCRIPTIVE"}         # what sigma_total is (module doc)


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


def _finite(x) -> bool:
    return x is not None and math.isfinite(x)


def _perturbed(entry, w, lv: int) -> tuple:
    """(eco, bh, res) of level ``lv`` with one control difference applied to the member it acts on; the residual moves
    by the control's ``residual_diff`` (+ ECO, - BH; the QH correction controls act on the stored correction only; a QH
    BH-stage control, sign 0, leaves the correction and moves the record stage + correction with the stage)."""
    eco, bh, res = entry.eco[lv], entry.bh[lv], entry.res[lv]
    if w.member == "eco":
        return eco + w.diff, bh, res + w.residual_diff
    if w.member == "bh":
        stored = entry.residual_source == "STORED_CORRECTION"
        return (eco + w.diff if stored else eco), bh + w.diff, res + w.residual_diff
    return eco, bh, res + w.residual_diff


def _span_mask(t, span) -> np.ndarray:
    return np.ones(t.shape, bool) if span is None else (t >= span[0]) & (t <= span[1])


def sensitivity(entry, g: Callable, uses=("res",), span: Optional[tuple] = None) -> dict:
    """Control and interpolation sensitivity of a measure g(eco, bh, res) (see the module doc).  ``uses`` names the
    inputs g reads (each needs a loaded control acting on it); ``span`` the time range it reads (a perturbation that
    is not finite there loses the measure).  Returns sigma_controls/controls_state and sigma_interp/interp_state."""
    from . import numerics
    t = entry.t
    sm = _span_mask(t, span)
    out = {}
    cs = numerics.get_controls(entry)
    lack = []
    for u in uses:
        arrs, why = cs.acting_on(u)
        if not arrs:
            lack.append(why)
    acting = [w for w in cs.waves + cs.member_waves if any(w.member in _ACTS_ON[u] for u in uses)]
    if cs.state != ASSESSED:
        out.update(sigma_controls=None, controls_state=NOT_ASSESSED, controls_reason=cs.reason)
    else:
        total, lost, base = 0.0, [], {}
        for w in acting:
            lv = w.level
            if lv not in base:
                base[lv] = g(entry.eco[lv], entry.bh[lv], entry.res[lv])
            pert = _perturbed(entry, w, lv)
            v = g(*pert) if all(np.all(np.isfinite(x[sm])) for x in pert) else None
            if not (_finite(base[lv]) and _finite(v)):
                lost.append(w.name)
                continue
            total += abs(v - base[lv])
        if lost:
            out.update(sigma_controls=None, controls_state=LOST_IN_CONTROL, controls_lost=lost,
                       controls_reason="measure undefined (or record not covering it) under these controls")
        elif lack:
            # an input without a loaded control: the term is not assessed; the part from the controls that do act is
            # kept beside it as a lower value (e.g. QH: the correction's controls, the BH normalisation's skipped)
            out.update(sigma_controls=None, controls_state=NOT_ASSESSED, controls_reason="; ".join(lack),
                       sigma_controls_partial=float(total) if acting else None, n_controls_partial=len(acting))
        else:
            out.update(sigma_controls=float(total), controls_state=ASSESSED, n_controls=len(acting))
    ie = numerics.get_interp_signed(entry)
    pert = [entry.eco[2] + (0.0 if ie.get("eco") is None else ie["eco"]),
            entry.bh[2] + (0.0 if ie.get("bh") is None else ie["bh"]),
            entry.res[2] + (0.0 if ie.get("res") is None else ie["res"])]
    names = ("eco", "bh", "res")
    miss = [u for u in uses if ie.get(u) is None or not np.all(np.isfinite(pert[names.index(u)][sm]))]
    b0, v = g(entry.eco[2], entry.bh[2], entry.res[2]), (None if miss else g(*pert))
    if miss or not (_finite(b0) and _finite(v)):
        out.update(sigma_interp=None, interp_state=NOT_ASSESSED,
                   interp_reason=f"no interpolation estimate covering {miss}" if miss else "measure undefined")
    else:
        out.update(sigma_interp=float(abs(v - b0)), interp_state=ASSESSED)
    return out


def per_level(entry, fn: Optional[Callable[[int], Optional[float]]] = None, p_decl: Optional[float] = None,
              g: Optional[Callable] = None, uses=("res",), span: Optional[tuple] = None) -> dict:
    """Evaluate a measure on the three levels and grade it; returns a measurement dict.  ``fn(level index)`` gives
    the refinement term only (controls and interpolation NOT_ASSESSED, listed as missing); ``g(eco, bh, res)`` also
    gives the control and interpolation sensitivities (``sensitivity``).  ``sigma_other`` (controls + interpolation
    when both are ASSESSED, else None) is the other term of a decision on the measure (evidence.decide with this dict
    as the ladder); ``sigma_total`` is a record whose ``sigma_total_kind`` says whether it holds a Richardson-type
    estimate (ESTIMATE) or a descriptive level spread (DESCRIPTIVE) (module doc)."""
    if g is not None:
        vals = [g(entry.eco[i], entry.bh[i], entry.res[i]) for i in range(3)]
    else:
        vals = [fn(i) for i in range(3)]
    ev = scalar_uncertainty(vals, p_decl if p_decl is not None else entry.declared_order["residual"])
    out = {"value": vals[2], **ev.as_dict()}
    if g is not None:
        out.update(sensitivity(entry, g, uses, span))
    else:
        out.update(sigma_controls=None, controls_state=NOT_ASSESSED, sigma_interp=None, interp_state=NOT_ASSESSED)
    missing = [k for k, s in (("controls", out["controls_state"]), ("interpolation", out["interp_state"]))
               if s != ASSESSED]
    out["missing"] = missing
    out["sigma_other"] = None if missing else combine(out["sigma_controls"], out["sigma_interp"])
    out["sigma_total_kind"] = SIGMA_TOTAL_KIND.get(ev.state)
    if ev.sigma is None:
        out.update(basis=UNQUANTIFIED, sigma_total=None)
    else:
        out["basis"] = REFINEMENT_ONLY if missing else COMPLETE
        out["sigma_total"] = combine(ev.sigma, *[out[k] for k in ("sigma_controls", "sigma_interp")
                                                 if out[k] is not None])
    return out


def amplitude_energy(entry) -> dict:
    """Amplitude and energy measures of the residual observable and of the total ECO signal, each with its
    refinement, control and interpolation terms (``per_level``) and, for a window measure, its window's floor."""
    from .evidence import window_evidence
    t = entry.t
    # ``span``: the time range each measure reads (sensitivity loses a term only for a perturbation undefined there,
    # never for a sample outside every window, e.g. the last sample of a retarded control grid; re-audit I5-2)
    W = rules.WINDOWS
    hull = lambda *ws: (min(W[x][0] for x in ws), max(W[x][1] for x in ws))
    out = {"A_ref": per_level(entry, None, 4, g=lambda e, b, r: a_ref(t, b), uses=("bh",), span=hull("PR"))}
    for w in ("PR", "L", "L1", "L2", "F"):
        m = window_mask(t, w)
        ev = window_evidence(entry, w)
        wf = {"window": w, "state": ev.state, "resolved": ev.resolved, "resolved_gated": ev.resolved_gated}
        sw, swr = hull(w), hull(w, "PR")
        rows = {
            f"A_res_{w}": per_level(entry, None, None, g=lambda e, b, r, m=m: float(np.max(np.abs(r[m]))) / a_ref(t, b),
                                    uses=("res", "bh"), span=swr),
            f"t_peak_res_{w}": per_level(entry, None, None, g=lambda e, b, r, m=m: float(t[m][np.argmax(np.abs(r[m]))]),
                                         uses=("res",), span=sw),
            f"E_res_frac_{w}": per_level(entry, None, None, g=lambda e, b, r, w=w: energy(t, r, w) / energy(t, b, "PR"),
                                         uses=("res", "bh"), span=swr),
            f"A_tot_{w}": per_level(entry, None, None, g=lambda e, b, r, m=m: float(np.max(np.abs(e[m]))) / a_ref(t, b),
                                    uses=("eco", "bh"), span=swr),
            f"kappa_{w}": per_level(entry, None, None, g=lambda e, b, r, m=m: float(np.linalg.norm(e[m]) /
                                                                                    np.linalg.norm(b[m])),
                                    uses=("eco", "bh"), span=sw)}
        for k, v in rows.items():
            v["window_floor"] = wf
        out.update(rows)
    out["late_fraction_eco"] = per_level(entry, None, None, g=lambda e, b, r: energy(t, e, "L") / energy(t, e, "F"),
                                         uses=("eco",), span=hull("F"))
    out["late_fraction_bh"] = per_level(entry, None, 4, g=lambda e, b, r: energy(t, b, "L") / energy(t, b, "F"),
                                        uses=("bh",), span=hull("F"))
    out["energy_note"] = ("flux proxy C_l int psi^2 dt at r* = 95 M; fractions of the BH prompt energy on [100, 190); "
                          "kappa_W = ||psi_ECO||_W / ||psi_BH||_W (< 1: less signal than the BH in W)")
    return out


def _onset_floor_test(entry, err, times, lev: float, width: int) -> dict:
    """The threshold lev x A_ref against K_FLOOR x the floor at the crossing, on every level: the residual's local
    floor (crest over FLOOR_CREST_M, state on +-FLOOR_CREST_M/2 around the crossing) plus the level's crest difference
    from the fine level.  ABOVE_FLOOR on every level, else BELOW_FLOOR, FLOOR_UNKNOWN or NOT_FOUND."""
    from .evidence import floor_of
    from .pulses import crest_envelope
    t = entry.t
    if any(x is None for x in times):
        return {"floor_test": "NOT_FOUND", "floor_state": None, "threshold_over_floor_levels": None}
    ratios, states, test = [], [], "ABOVE_FLOOR"
    h = 0.5 * rules.FLOOR_CREST_M
    for i, tc in enumerate(times):
        lf = floor_of(err.over(tc - h, tc + h), width)
        k = min(int(np.searchsorted(t, tc)), t.size - 1)
        fl = None if lf.total is None else float(lf.total[k] + crest_envelope(entry.res[i] - entry.res[2], width)[k])
        states.append(lf.state)
        if fl is None or not (math.isfinite(fl) and fl > 0):
            ratios.append(None)
            test = "FLOOR_UNKNOWN"
            continue
        thr = lev * a_ref(t, entry.bh[i])
        ratios.append(thr / fl)
        if test == "ABOVE_FLOOR" and thr < rules.K_FLOOR * fl:
            test = "BELOW_FLOOR"
    st = UNQUANTIFIED if UNQUANTIFIED in states else REFINEMENT_ONLY if REFINEMENT_ONLY in states else COMPLETE
    return {"floor_test": test, "floor_state": st, "threshold_over_floor_levels": ratios}


def onset(entry, levels=(1e-6, 1e-3)) -> dict:
    """Measured residual onset (first |r| >= level x A_ref after t = 20 M) against the causal onset t_c(n).

    The search starts at 20 M to skip the start-up transient of the initial data at the observer.  The threshold must
    clear K_FLOOR x the numerical floor at the crossing on every level (``_onset_floor_test``); otherwise the crossing
    is a crossing of the floor, not an onset: ``value`` is None (kept out of claims) and the measured fine-level time is
    ``value_measured`` (floor_test BELOW_FLOOR, FLOOR_UNKNOWN or NOT_FOUND)."""
    from .evidence import error_waveforms
    t = entry.t
    t_end = float(t[-1])
    width = max(int(round(rules.FLOOR_CREST_M / float(t[1] - t[0]))), 1)
    err = error_waveforms(entry, "res", (ONSET_T_MIN, t_end))
    out = {"t_c": {str(n): causal_onset(entry, n) for n in rules.ONSET_N_REPORTED},
           "x_interface": entry.x_interface, "measured": {}}
    for lev in levels:
        row = per_level(entry, None, None, uses=("res", "bh"), span=(ONSET_T_MIN, t_end),
                        g=lambda e, b, r, lev=lev: first_exceedance(t, r, lev * a_ref(t, b), ONSET_T_MIN))
        row.update(_onset_floor_test(entry, err, row["levels"], lev, width))
        row["value_measured"] = row["value"]
        if row["floor_test"] != "ABOVE_FLOOR":
            row["value"] = None
        out["measured"][f"{lev:g}"] = row
    return out
