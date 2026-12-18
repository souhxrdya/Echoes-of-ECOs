"""Cavity picture from the exported reflection coefficients (GS, WH).

Both coefficients are referenced to the same seam plane (the interface), with the library's convention:
interface A e^{-i w (x-x_p)} + R_i A e^{+i w (x-x_p)}, barrier C e^{+i w (x-x_p)} + R_b C e^{-i w (x-x_p)}.
For coefficients at one common plane the loop function is L = R_b R_i, and the round-trip (loop) delay is
tau_loop = d arg L / d omega = tau_b + tau_i, quoted only where both delays are RESOLVED (library rule).

Exact condition.  A pole omega_n of the cavity satisfies L(omega_n) = 1, with L continued analytically to complex
frequency (``loop_complex``: the library's optimally truncated outgoing series as the start and its frozen seam RK4,
both with complex z; the library's own ``barrier`` casts to real frequencies).  ``exact_roots`` finds the Newton
root of 1 - L next to a frequency.  The continuation of each frequency starts at its own X_out = min(band radius,
CAVITY_EXACT_SCALE/|Im w|), so that start errors grow inward by at most e^{2 scale}; its numerical uncertainty (the
spread) is the largest complex distance of a variant's root from the base root (variants: start radius x1.5, half
integration step) plus the iteration uncertainty, taken for Re and Im alike (a start error has an arbitrary
direction, so one component of a difference can be accidentally small).  Each variant's Newton iteration has
converged when a step falls below tol, or when, after rules.CAVITY_NEWTON_ITERATIONS steps, each of its last
rules.CAVITY_STALL_WINDOW steps lies below rules.CAVITY_NEWTON_STALL (``newton_stall``, signature-rules/6); otherwise
the frequency is NOT_CONVERGED and its loop condition untested.  A frequency is a loop root (LOOP_ROOT) when
the Newton root lies within K_SIG x (its own uncertainty + that spread) of it, in Re and Im separately.  |1 - L| at
the frequency is recorded per variant, with the continuation uncertainty of L there (the largest |L_v - L_base|):
a value at or below that uncertainty is start error of the continuation, not a loop residual.

First-order estimates.  For a long-lived pole, expanding log L about the real axis gives

* damping:    omega_I ~ ln|L(omega_R)| / tau_loop(omega_R)   (the amplitude lost per round trip);
* resonance:  arg L(omega_R) + omega_I d ln|L|/d omega = 2 pi k, with omega_I the pole's own Im(omega).

``direct_checks`` evaluates them at the exact Re(omega) with the library's functions (no grid interpolation), gives
the derivative spread over three finite-difference steps, and estimates of the neglected higher-order terms of
each tested formula: for the damping, the second-order root y2 of ln|L| - y tau - (y^2/2) Re(d^2 log L/d omega^2) = 0
nearest the first-order value (|y2 - ln|L|/tau| / |Im w|); for the phase, tau |Re(O1 - O2)|, with O1 and O2 the first-
and second-order predictions of the pole from real-axis data (|Im(O1 - O2)| / |Im w| is kept as a display quantity:
it belongs to the complex Newton step, not to the tested damping formula).  The grid values
(``at``, ``compare``: interpolated on the exported grid) are kept for display, with their difference from the direct
values as the interpolation term.

The coefficients and the modes come from the same frozen equations by different computations; agreement is internal
consistency, not an independent physics benchmark.  For WH the interface coefficient already contains the throat and
the opposite exterior (R_eff = r + t^2 R_far/(1 - r R_far)), so L describes the full two-sided structure seen from
one exterior.
"""
from __future__ import annotations

import math
from typing import List, Optional, Sequence

import numpy as np

from . import rules


def loop(refl) -> dict:
    """Loop function on the reflectivity grid with its phase, delay and validity mask."""
    w = refl.omega
    Ri, Rb = refl.interface.R, refl.barrier.R
    L = Rb * Ri
    ok = refl.interface.resolved & refl.barrier.resolved
    tau = refl.interface.tau + refl.barrier.tau
    return {"omega": w, "L": L, "absL": np.abs(L), "tau_loop": tau, "ok": ok,
            "absRi": np.abs(Ri), "absRb": np.abs(Rb), "tau_i": refl.interface.tau, "tau_b": refl.barrier.tau}


def _wrap(x: float) -> float:
    return float(np.angle(np.exp(1j * x)))


def resolved_at(lp: dict, omega_r: float) -> bool:
    """True when omega_r lies inside the exported grid and its neighbouring grid coefficients are RESOLVED."""
    w = lp["omega"]
    if not (w[0] <= omega_r <= w[-1]):
        return False
    k = int(np.searchsorted(w, omega_r))
    return bool(np.all(lp["ok"][max(k - 2, 0):min(k + 2, w.size)]))


def at(lp: dict, omega_r: float) -> Optional[dict]:
    """Grid values (interpolated on the exported grid; display only): |L|, tau_loop, arg L, d ln|L|/d omega and the
    first-order damping ln|L|/tau_loop at a real frequency (None outside the resolved region)."""
    if not resolved_at(lp, omega_r):
        return None
    w = lp["omega"]
    absL = float(np.interp(omega_r, w, lp["absL"]))
    tau = float(np.interp(omega_r, w, lp["tau_loop"]))
    phase = float(np.angle(np.interp(omega_r, w, lp["L"].real) + 1j * np.interp(omega_r, w, lp["L"].imag)))
    dlnL = float(np.interp(omega_r, w, np.gradient(np.log(lp["absL"]), w)))
    return {"omega": omega_r, "absL": absL, "tau_loop": tau, "arg_L": phase, "dlnL_domega": dlnL,
            "im_pred": math.log(absL) / tau if tau > 0 else None}


def compare(lp: dict, omega: complex) -> Optional[dict]:
    """Grid version of the first-order checks of a complex frequency (display; the direct values come from
    ``direct_checks``): predicted damping at Re(omega) and the resonance phase corrected with the pole's Im(omega)."""
    info = at(lp, omega.real)
    if info is None or info["im_pred"] is None or omega.imag == 0:
        return None
    return {**info, "im_actual": omega.imag, "im_ratio": info["im_pred"] / omega.imag,
            "phase_residual": _wrap(info["arg_L"] + info["dlnL_domega"] * omega.imag),
            "quality": omega.real / (2 * abs(omega.imag))}


# ------------------------------------------------------------------ direct evaluation with the library's functions
def _library():
    from eco_library import reflection   # read-only use of the library's reflection functions
    return reflection


def loop_direct(entry, z, band_z=None) -> np.ndarray:
    """L = R_barrier R_interface at real frequencies z, computed directly with the library's functions at the
    export's seam plane (no grid interpolation): barrier from the asymptotic-series Jost start (``band_z`` assigns the
    start radius, so a derivative stencil uses the start of its central frequency); interface closed form (GS) or
    throat with the opposite exterior, R_far = R_barrier (WH, symmetric)."""
    refl = _library()
    z = np.atleast_1d(np.asarray(z, float))
    Rb, _, _ = refl.barrier(z, entry.reflectivity.plane, band_z=band_z)
    Ri = refl.interface(entry.model, entry.params, z, Rb if entry.model == "WH" else None)
    return Rb * Ri


def loop_complex(entry, z, x_out: float, step: Optional[float] = None):
    """L = R_b R_i continued to complex frequencies z: the library's outgoing-series start at seam + x_out and its
    seam integrator, both with complex z; interface GS closed form, WH throat with the opposite exterior.
    Returns (L, series error estimate, series-not-converged mask)."""
    refl = _library()
    rt = refl._rt()
    zz = np.atleast_1d(np.asarray(z, complex))
    seam = entry.reflectivity.plane
    if seam + x_out > refl.FROZEN_RSTAR_LIMIT:
        raise ValueError("continuation start beyond the validity of the frozen r(r*) inverse")
    r_out = float(rt["r_from_schwarzschild_rstar"](seam + x_out, 1.0))
    S, dS, err, _, unconv = refl.outgoing_series(zz, r_out, 1.0, 2)
    ph = np.exp(1j * zz * x_out)
    u, du = ph * S, ph * (1j * zz * S + (1 - 2 / r_out) * dS)
    u0, du0 = rt["_seam_advance"](zz, u, du, x_out, 0., seam, 2, 1.0, refl.STEP if step is None else step)
    A, B = .5 * (u0 + du0 / (1j * zz)), .5 * (u0 - du0 / (1j * zz))
    Rb = B / A
    if entry.model == "WH":
        rd, td, _ = refl.throat_coefficients(zz, float(entry.params["r0_over_M"]))
        Ri = rd + td ** 2 * Rb / (1 - rd * Rb)
    else:
        Ri = rt["gs_shell_reflectivity"](zz, float(entry.params["compactness"]))
    return Rb * Ri, err, unconv


def newton_stall(steps: Sequence[float], tol: float) -> dict:
    """Convergence of one Newton iteration from its step sizes |dz|, in order (signature-rules/6; rules.py): CONVERGED
    at the first step below tol, with that step as the iteration uncertainty; otherwise, after
    rules.CAVITY_NEWTON_ITERATIONS steps, CONVERGED only when each of the last rules.CAVITY_STALL_WINDOW steps is below
    rules.CAVITY_NEWTON_STALL, with the largest of them as the iteration uncertainty.  Fewer steps (the iteration left
    the decaying half plane) or a non-finite step: NOT_CONVERGED.  The stall level (the window's median) and its
    largest step are recorded whenever the window exists, also for a NOT_CONVERGED iteration."""
    s = np.asarray(steps, float)
    below = np.flatnonzero(s < tol)
    if below.size:
        return {"state": "CONVERGED", "rule": "TOL", "iteration_uncertainty": float(s[below[0]]),
                "stall_level": None, "largest_window_step": None}
    if s.size < rules.CAVITY_NEWTON_ITERATIONS or not np.all(np.isfinite(s)):
        return {"state": "NOT_CONVERGED", "rule": "INCOMPLETE", "iteration_uncertainty": None,
                "stall_level": None, "largest_window_step": None}
    w = s[-rules.CAVITY_STALL_WINDOW:]
    ok = bool(np.all(w < rules.CAVITY_NEWTON_STALL))
    return {"state": "CONVERGED" if ok else "NOT_CONVERGED", "rule": "STALL",
            "iteration_uncertainty": float(w.max()) if ok else None,
            "stall_level": float(np.median(w)), "largest_window_step": float(w.max())}


def exact_roots(entry, omegas: Sequence[complex], h: float = 1e-6, tol: float = 1e-12) -> List[dict]:
    """Newton roots of 1 - L next to each decaying frequency, by analytic continuation.  Each frequency starts at its
    own X_out = min(band radius, CAVITY_EXACT_SCALE/|Im w|) (band: the library's start band of Re(w)); frequencies
    with the same band and X_out are computed together.  Variants 1.5 X_out and half step; each variant's convergence
    is decided by newton_stall on its steps.  Per frequency: root (base variant), offset root - omega, spread (the
    largest |z_variant - z_base| plus the iteration uncertainty, the same for Re and Im), |1 - L| at omega itself
    (base, and per variant), the continuation uncertainty of L(omega) (the largest |L_variant(omega) - L_base(omega)|),
    series error, iterations, and per variant the Newton steps and newton_stall's decision."""
    refl = _library()
    seam = entry.reflectivity.plane
    ws = [complex(w) for w in omegas]
    out: List[Optional[dict]] = [None] * len(ws)
    groups = {}
    for i, w in enumerate(ws):
        if not (w.real > 0 and w.imag < 0):
            out[i] = {"state": "NOT_RUN", "reason": "not a decaying oscillatory frequency"}
            continue
        band = next(b for b in refl.BANDS if b[0] <= w.real < b[1])
        groups.setdefault((band, min(band[2], rules.CAVITY_EXACT_SCALE / -w.imag)), []).append(i)
    for (_, x), idx in groups.items():
        z0 = np.array([ws[i] for i in idx])
        variants = {"base": (x, refl.STEP), "start_x1.5": (min(1.5 * x, refl.FROZEN_RSTAR_LIMIT - seam), refl.STEP),
                    "step_half": (x, refl.STEP / 2)}
        res = {}
        for name, (xv, st) in variants.items():
            z, n = z0.copy(), z0.size
            done, bad = np.zeros(n, bool), np.zeros(n, bool)
            its = np.zeros(n, int)
            hist: List[List[float]] = [[] for _ in range(n)]
            first = None
            for _ in range(rules.CAVITY_NEWTON_ITERATIONS):
                L, err, unc = loop_complex(entry, np.concatenate([z, z + h, z - h]), xv, st)
                if first is None:                      # at the frequencies themselves (z = z0)
                    first = (np.abs(1 - L[:n]), np.max(err.reshape(3, n), axis=0), np.any(unc.reshape(3, n), axis=0),
                             L[:n].copy())
                d = (L[:n] - 1) / ((L[n:2 * n] - L[2 * n:]) / (2 * h))
                act = ~(done | bad)
                ad = np.abs(d)
                z = np.where(act, z - d, z)
                its += act
                for k in np.flatnonzero(act):
                    hist[k].append(float(ad[k]))
                bad |= act & (~np.isfinite(z) | (z.real <= 0) | (z.imag >= 0))
                done |= act & ~bad & (ad < tol)        # a stalled iteration runs on; newton_stall decides afterwards
                if np.all(done | bad):
                    break
            dec = [newton_stall(hist[k], tol) if not bad[k] else
                   {"state": "NOT_CONVERGED", "rule": "LEFT_DECAYING_HALF_PLANE", "iteration_uncertainty": None,
                    "stall_level": None, "largest_window_step": None} for k in range(n)]
            res[name] = {"z": z, "done": np.array([d_["state"] == "CONVERGED" for d_ in dec]),
                         "last": np.array([d_["iteration_uncertainty"] if d_["iteration_uncertainty"] is not None
                                           else np.nan for d_ in dec]),
                         "decision": dec, "steps": hist, "first": first, "its": its, "x": xv, "step": st}
        b = res["base"]
        for k, i in enumerate(idx):
            if b["first"][2][k]:
                out[i] = {"state": "NOT_RUN", "reason": "outgoing series not converged at the continuation start"}
                continue
            root = complex(b["z"][k])
            conv = all(bool(r["done"][k]) for r in res.values())
            row = {"state": "COMPUTED" if conv else "NOT_CONVERGED",
                   "abs_1_minus_L_at_omega": float(b["first"][0][k]),
                   "abs_1_minus_L_at_omega_by_variant": {nm: float(r["first"][0][k]) for nm, r in res.items()},
                   "L_at_omega_continuation_uncertainty": max(float(abs(r["first"][3][k] - b["first"][3][k]))
                                                              for r in res.values()),
                   "series_error": float(b["first"][1][k]),
                   "x_out": {nm: float(r["x"]) for nm, r in res.items()},
                   "iterations": {nm: int(r["its"][k]) for nm, r in res.items()},
                   "newton_by_variant": {nm: {**r["decision"][k], "steps": r["steps"][k]} for nm, r in res.items()}}
            if conv:
                it_unc = max(float(r["last"][k]) for r in res.values())
                d = max(abs(complex(r["z"][k]) - root) for r in res.values()) + it_unc
                row.update(root=[root.real, root.imag], offset=[root.real - ws[i].real, root.imag - ws[i].imag],
                           iteration_uncertainty=it_unc, spread=[d, d])
            out[i] = row
    return out


def root_state(ex: Optional[dict], sigma_re: Optional[float], sigma_im: Optional[float]) -> str:
    """LOOP_ROOT when the Newton root lies within K_SIG x (sigma + continuation spread) of the frequency in Re and Im
    separately, NOT_A_LOOP_ROOT outside; UNQUANTIFIED when the frequency's own sigma is unknown; NOT_RUN or
    NOT_CONVERGED passed through (an unknown is never a pass)."""
    if ex is None:
        return "NOT_RUN"
    if ex["state"] != "COMPUTED":
        return ex["state"]
    if sigma_re is None or sigma_im is None:
        return "UNQUANTIFIED"
    ok = (abs(ex["offset"][0]) <= rules.K_SIG * (sigma_re + ex["spread"][0]) and
          abs(ex["offset"][1]) <= rules.K_SIG * (sigma_im + ex["spread"][1]))
    return "LOOP_ROOT" if ok else "NOT_A_LOOP_ROOT"


def direct_checks(entry, omegas: Sequence[complex], steps=(1e-4, 3e-5, 1e-5)) -> List[dict]:
    """First-order cavity checks of complex frequencies at their exact real parts, in one library call: first-order
    (complex Newton step of log L) and second-order (quadratic Taylor model) predictions of the pole from real-axis
    data, the damping ratio (ln|L|/tau)/Im w and the phase residual wrap(arg L + d ln|L|/dw Im w), with the spread
    over the finite-difference steps as the derivative uncertainty and |O1 - O2| as the estimate of the neglected
    terms (phase-equivalent tau |Re(O1 - O2)|).  log L is analytic, so its real-axis derivatives are its complex
    derivatives."""
    ws = [complex(w) for w in omegas]
    if not ws:
        return []
    offs = np.array([-2, -1, 0, 1, 2], float)
    z = np.concatenate([w.real + h * offs for w in ws for h in steps])
    bz = np.concatenate([np.full(5, w.real) for w in ws for _ in steps])
    L = loop_direct(entry, z, band_z=bz).reshape(len(ws), len(steps), 5)
    out = []
    for i, w in enumerate(ws):
        rows = []
        for j, h in enumerate(steps):
            Lw = L[i, j]
            lg = np.log(Lw / Lw[2])                    # local logs relative to the centre (no branch jumps)
            g1 = (-lg[4] + 8 * lg[3] - 8 * lg[1] + lg[0]) / (12 * h)
            g2 = (-lg[4] + 16 * lg[3] - 30 * lg[2] + 16 * lg[1] - lg[0]) / (12 * h * h)
            L0 = Lw[2]
            f0 = np.log(L0)                            # principal branch: nearest 2 pi k
            d1 = -f0 / g1
            disc = np.sqrt(g1 * g1 - 2 * g2 * f0)
            d2 = min([(-g1 + disc) / g2, (-g1 - disc) / g2] if abs(g2) > 0 else [d1], key=lambda d: abs(d - d1))
            tau = float(g1.imag)
            lnL, y1 = float(np.log(abs(L0))), float(np.log(abs(L0)) / tau)
            # second order of the tested damping formula: ln|L| - y tau - (y^2/2) Re g2 = 0, root nearest y1
            a2, dq = 0.5 * float(g2.real), tau * tau + 2 * float(g2.real) * lnL
            y2 = (y1 if a2 == 0 else None if dq < 0 else
                  min(((-tau + math.sqrt(dq)) / (2 * a2), (-tau - math.sqrt(dq)) / (2 * a2)), key=lambda y: abs(y - y1)))
            rows.append({"h": h, "absL": float(abs(L0)), "arg_L": float(np.angle(L0)), "tau_loop": tau,
                         "dlnL": float(g1.real), "im_pred": y1, "im_pred_second_order": y2,
                         "phase_residual": _wrap(float(np.angle(L0)) + float(g1.real) * w.imag),
                         "o1": complex(w.real + d1.real, d1.imag), "o2": complex(w.real + d2.real, d2.imag)})
        r0 = rows[-1]
        o1, o2 = r0["o1"], r0["o2"]
        out.append({
            "omega": [w.real, w.imag], "quality": w.real / (2 * abs(w.imag)), "absL": r0["absL"],
            "tau_loop": r0["tau_loop"], "dlnL_domega": r0["dlnL"], "arg_L": r0["arg_L"],
            "im_ratio": r0["im_pred"] / w.imag, "phase_residual": r0["phase_residual"],
            "derivative_spread": {"im_ratio": float(np.ptp([r["im_pred"] for r in rows])) / abs(w.imag),
                                  "phase_residual": float(np.ptp([r["phase_residual"] for r in rows]))},
            "first_order_error": [o1.real - w.real, o1.imag - w.imag],
            "second_order_error": [o2.real - w.real, o2.imag - w.imag],
            "approximation_error_estimate": {
                "im_ratio": (None if r0["im_pred_second_order"] is None else
                             abs(r0["im_pred_second_order"] - r0["im_pred"]) / abs(w.imag)),
                "phase": abs(r0["tau_loop"] * (o1 - o2).real),
                "im_ratio_rule": "second-order root of the tested damping formula (ln|L|/tau); display only: "
                                 "complex_newton_im_ratio",
                "complex_newton_im_ratio": abs((o1 - o2).imag) / abs(w.imag)},
            "steps": [{k: v for k, v in r.items() if k not in ("o1", "o2")} for r in rows]})
    return out


def interpolation_shift(grid: Optional[dict], direct: Optional[dict]) -> Optional[dict]:
    """Grid minus direct value of the first-order quantities: the interpolation term of the grid display."""
    if grid is None or direct is None:
        return None
    return {"im_ratio": grid["im_ratio"] - direct["im_ratio"],
            "phase": _wrap(grid["phase_residual"] - direct["phase_residual"])}


def first_order_label(d: Optional[dict], quality: float) -> str:
    """Display label of the first-order checks (never used to decide whether a component is a pole)."""
    if d is None:
        return "NOT_APPLICABLE"
    if quality < rules.CAVITY_Q_MIN:
        return f"BELOW_Q_GATE (Q < {rules.CAVITY_Q_MIN:g}; not tested)"
    ok = (abs(d["im_ratio"] - 1) <= rules.CAVITY_RATIO_TOL and abs(d["phase_residual"]) <= rules.CAVITY_PHASE_TOL)
    return "CONSISTENT" if ok else "INCONSISTENT"


def loop_at(entry, ws, h: float = 1e-4) -> List[dict]:
    """|L| and tau_loop = d arg L / d omega at real frequencies: direct (library functions at the exact frequency,
    5-point derivative of log L, one library call) beside the exported-grid values, their difference as the
    interpolation term, and whether the exported coefficients are RESOLVED there."""
    ws = [float(w) for w in np.atleast_1d(ws)]
    offs = h * np.array([-2, -1, 0, 1, 2], float)
    L = loop_direct(entry, np.concatenate([w + offs for w in ws]),
                    band_z=np.concatenate([np.full(5, w) for w in ws])).reshape(len(ws), 5)
    lp = loop(entry.reflectivity)
    out = []
    for w, Lw in zip(ws, L):
        lg = np.log(Lw / Lw[2])
        g1 = (-lg[4] + 8 * lg[3] - 8 * lg[1] + lg[0]) / (12 * h)
        grid = at(lp, w)
        row = {"omega": w, "absL": float(abs(Lw[2])), "tau_loop": float(g1.imag), "resolved": resolved_at(lp, w),
               "absL_grid": None if grid is None else grid["absL"],
               "tau_loop_grid": None if grid is None else grid["tau_loop"]}
        row["interpolation"] = (None if grid is None else {"absL": abs(row["absL"] - grid["absL"]),
                                                           "tau_loop": abs(row["tau_loop"] - grid["tau_loop"])})
        out.append(row)
    return out
