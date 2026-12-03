"""Late-time ringing: damped exponentials extracted from the late residual by the matrix-pencil method.

This is the waveform route to frequencies and damping rates, independent of the library's mode solver
(which works in the complex frequency plane).  The late residual is modelled as a sum of damped
exponentials, y(t) = sum_k a_k e^{-i omega_k t} with Im(omega_k) < 0 (project convention), fitted by the
matrix pencil (Hua & Sarkar 1990) on a decimated grid.  The fit window starts at one of the pre-declared
start times and ends where the residual envelope falls to MP_FLOOR_FACTOR x its numerical floor.

A component is reported only if it is *stable*: found (within MP_STABLE_REL in Re and MP_IM_STABLE_* in
Im) in every start variant and on every resolution level.  Its numerical uncertainty is the level spread
at the production start (evidence.scalar_uncertainty), its method uncertainty the spread over the start
variants; neither includes the other.  The fit says nothing about power-law tails or branch cuts, which
are not exponentials; its relative residual is reported so that a poor exponential description is
visible.  Extracted components are compared with verified library modes by distance, never by index, and
with the Schwarzschild l = 2 fundamental mode only as "BH-like or not" (no overtone identification).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import numpy as np
from scipy.signal import hilbert

from . import rules
from .evidence import scalar_uncertainty

BH_QNM = complex(0.3736716844, -0.0889623157)   # Schwarzschild l = 2, n = 0 (Leaver); RESULTS.md section 2


@dataclass
class Component:
    omega: complex
    amp: complex          # complex amplitude of e^{-i omega (t - t0)} (real-signal pair folded: x2)
    t0: float

    @property
    def amplitude(self) -> float:
        return abs(self.amp)


def matrix_pencil(y: np.ndarray, dt: float, t0: float, max_order: int = rules.MP_MAX_ORDER,
                  sv_rel: float = 1e-9) -> tuple:
    """Damped exponentials of a real uniformly sampled signal.  Returns (components, rel. fit residual)."""
    y = np.asarray(y, float)
    N = y.size
    L = N // 3
    if L < 4:
        raise ValueError("window too short for the matrix pencil")
    Y = np.lib.stride_tricks.sliding_window_view(y, L + 1)          # (N - L) x (L + 1) Hankel
    _, s, Vh = np.linalg.svd(Y, full_matrices=False)
    M = int(min(2 * max_order, np.sum(s > sv_rel * s[0])))
    M = max(M, 1)
    V = Vh.conj().T[:, :M]
    A = np.linalg.pinv(V[:-1, :]) @ V[1:, :]
    z = np.linalg.eigvals(A)
    z = z[np.abs(z) > 1e-12]
    Z = np.vander(z, N, increasing=True).T                          # N x M
    h, *_ = np.linalg.lstsq(Z, y.astype(complex), rcond=None)
    fit = (Z @ h).real
    rel = float(np.sqrt(np.mean((fit - y) ** 2)) / max(np.sqrt(np.mean(y ** 2)), 1e-300))
    comps = []
    for zi, hi in zip(z, h):
        w = 1j * np.log(zi) / dt                                      # e^{-i w t} = z^k, t = k dt
        if w.real > 1e-6:
            comps.append(Component(complex(w), complex(2 * hi), t0))   # fold the conjugate partner
        elif abs(w.real) <= 1e-6:
            comps.append(Component(complex(w), complex(hi), t0))
    return comps, rel


def fit_end(t: np.ndarray, r: np.ndarray, floor_rms: float, start: float, hard_end: float) -> float:
    """Last time before ``hard_end`` at which the envelope of r exceeds MP_FLOOR_FACTOR x floor."""
    m = t >= 100.0
    env = np.abs(hilbert(r[m]))
    tt = t[m]
    ok = (env >= rules.MP_FLOOR_FACTOR * floor_rms) & (tt >= start) & (tt <= hard_end)
    return float(tt[ok][-1]) if ok.any() else start


def _close(a: complex, b: complex) -> bool:
    re_ok = abs(a.real - b.real) <= rules.MP_STABLE_REL * abs(b.real)
    im_ok = abs(a.imag - b.imag) <= max(rules.MP_IM_STABLE_REL * abs(b.imag), rules.MP_IM_STABLE_ABS)
    return re_ok and im_ok


@dataclass
class RingingResult:
    status: str                          # OK, NOT_MODE_DOMINATED, NO_SIGNAL
    window: tuple
    stable: List[dict] = field(default_factory=list)
    fit_residual: Optional[float] = None
    runs: List[dict] = field(default_factory=list)
    note: str = ""

    def as_dict(self) -> dict:
        return {"status": self.status, "window": list(self.window), "stable_components": self.stable,
                "fit_relative_residual": self.fit_residual, "note": self.note,
                "runs": [{k: v for k, v in r.items() if k != "components"} for r in self.runs]}


def extract(entry, floor_rms: float, a_ref: float, starts: Sequence[float] = rules.MP_STARTS,
            hard_end: float = 500.0, signal: str = "res") -> RingingResult:
    """Stable damped exponentials of the late residual (``signal='res'``), or of the total ECO or BH signal
    (``'eco'``, ``'bh'``), of an entry on all levels and every start variant whose window holds at least
    MP_MIN_SPAN of signal above MP_FLOOR_FACTOR x floor (at least MP_MIN_STARTS such starts)."""
    t = entry.t
    data = {"res": entry.res, "eco": entry.eco, "bh": entry.bh}[signal]
    step = int(round(rules.MP_DT / (t[1] - t[0])))
    end = fit_end(t, data[2], floor_rms, starts[0], hard_end)
    starts = [s for s in starts if end - s >= rules.MP_MIN_SPAN]
    if len(starts) < rules.MP_MIN_STARTS:
        return RingingResult("NO_SIGNAL", (rules.MP_STARTS[0], end),
                             note=f"signal above {rules.MP_FLOOR_FACTOR:g}x floor only until {end:.1f} M")
    runs = []
    for lv in range(3):
        for s in starts:
            m = (t >= s) & (t <= end)
            tt, yy = t[m][::step], data[lv][m][::step]
            comps, rel = matrix_pencil(yy, tt[1] - tt[0], tt[0])
            big = max((c.amplitude * math.exp(c.omega.imag * (tt[0] - s)) for c in comps), default=0.0)
            comps = [c for c in comps if c.amplitude >= rules.MP_MIN_AMPLITUDE * big and c.omega.imag < 0]
            runs.append({"level": lv, "start": s, "end": end, "n_components": len(comps), "fit_rel_residual": rel,
                         "components": comps})
    prod = next(r for r in runs if r["level"] == 2 and r["start"] == starts[0])
    stable = []
    for c in sorted(prod["components"], key=lambda c: -c.amplitude):
        matches = []
        for r in runs:
            best = min(r["components"], key=lambda d: abs(d.omega - c.omega), default=None)
            if best is None or not _close(best.omega, c.omega):
                matches = None
                break
            matches.append((r["level"], r["start"], best))
        if matches is None:
            continue
        lv_re = [next(b.omega.real for l, s, b in matches if l == k and s == starts[0]) for k in range(3)]
        lv_im = [next(b.omega.imag for l, s, b in matches if l == k and s == starts[0]) for k in range(3)]
        ev_re = scalar_uncertainty(lv_re, entry.declared_order["residual"])
        ev_im = scalar_uncertainty(lv_im, entry.declared_order["residual"])
        fine = [b.omega for l, s, b in matches if l == 2]
        meth_re = float(np.ptp([w.real for w in fine]))
        meth_im = float(np.ptp([w.imag for w in fine]))
        amp190 = c.amplitude * math.exp(c.omega.imag * (starts[0] - c.t0)) / a_ref
        stable.append({"omega": [c.omega.real, c.omega.imag], "quality": c.omega.real / (2 * abs(c.omega.imag)),
                       "decay_time": 1 / abs(c.omega.imag), "amplitude_at_start_over_A_ref": amp190,
                       "re": ev_re.as_dict(), "im": ev_im.as_dict(),
                       "sigma_method_re": meth_re, "sigma_method_im": meth_im})
    fit_res = prod["fit_rel_residual"]
    status = "OK" if fit_res <= 1e-2 and stable else "NOT_MODE_DOMINATED"
    note = "" if status == "OK" else (f"exponential fit residual {fit_res:.2e} of the signal" if fit_res > 1e-2
                                      else "no component stable across starts and levels")
    return RingingResult(status, (starts[0], end), stable, fit_res, runs, note)


def compare_with_modes(stable: Sequence[dict], modes) -> List[dict]:
    """For every verified library mode: the nearest stable component and whether they are consistent
    (difference within K_SIG x (numerical + method + mode) uncertainty in both Re and Im)."""
    out = []
    for mode in modes:
        if not stable:
            out.append({"branch_id": mode.branch_id, "mode": [mode.omega.real, mode.omega.imag], "component": None,
                        "state": "NOT_SEEN"})
            continue
        best = min(stable, key=lambda c: abs(complex(*c["omega"]) - mode.omega))
        w = complex(*best["omega"])
        s_re = (best["re"]["sigma_num"] or 0.0) + best["sigma_method_re"] + mode.sigma_num
        s_im = (best["im"]["sigma_num"] or 0.0) + best["sigma_method_im"] + mode.sigma_num
        quantified = best["re"]["sigma_num"] is not None and best["im"]["sigma_num"] is not None
        d = w - mode.omega
        near = abs(d.real) <= rules.MP_STABLE_REL * mode.omega.real
        if not near:
            state = "NOT_SEEN"
        elif not quantified:
            state = "SEEN_UNQUANTIFIED"
        elif abs(d.real) <= rules.K_SIG * s_re and abs(d.imag) <= rules.K_SIG * s_im:
            state = "CONSISTENT"
        else:
            state = "TENSION"
        out.append({"branch_id": mode.branch_id, "family": mode.family, "mode": [mode.omega.real, mode.omega.imag],
                    "mode_sigma_num": mode.sigma_num, "component": best["omega"] if near else None,
                    "difference": [d.real, d.imag] if near else None,
                    "combined_sigma": [s_re, s_im] if near else None, "state": state})
    return out


def bh_like(stable: Sequence[dict]) -> Optional[dict]:
    """The stable component nearest the Schwarzschild fundamental mode and its distance (BH-likeness only)."""
    if not stable:
        return None
    best = min(stable, key=lambda c: abs(complex(*c["omega"]) - BH_QNM))
    w = complex(*best["omega"])
    return {"component": best["omega"], "bh_qnm": [BH_QNM.real, BH_QNM.imag],
            "relative_distance": abs(w - BH_QNM) / abs(BH_QNM)}
