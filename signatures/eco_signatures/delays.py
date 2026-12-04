"""Delays measured from the waveforms, and the QH-specific delay tests.

* ``tau_corr``: the delay of the residual (correction) relative to the BH response,
  tau_corr(w) = d arg[C~(w)/psi~_BH(w)]/dw with psi~ = int psi e^{+i w t} dt.  For one delayed copy
  r(t) = a psi_BH(t - T) it equals T; for several overlapping contributions it is a weighted mean and is
  the delay of no single pulse.  It is evaluated at the power-weighted centre frequency of C and quoted
  only where |psi~_BH| > 1e-3 of its maximum and the record contains the response (the residual at the
  record end is below 1e-3 of its maximum); otherwise RECORD_TRUNCATES_RESPONSE.  Given the three levels it is
  evaluated on each (at its own centre frequency) and graded (``tau_corr_levels``: sigma in M, state, p_obs); given
  one level its refinement term is UNQUANTIFIED, never zero.

* ``qh_hierarchy_shift``: the OWA identity R(E2) = R(E1) exp(8 i w ln(E2/E1)) makes the first QH packet of
  E2 an exact copy of that of E1 delayed by 8 ln(E2/E1) M (independent of frequency); later packets are
  delayed by multiples.  The test shifts the E1 correction by that delay (Fourier phase) and compares it
  with the E2 correction around the E2 first packet.  The delay is also measured freely by cross-correlation on
  every level and graded; a maximum on the edge of the +-5 M lag search is no measurement (None, MAX_ON_SEARCH_EDGE).
  Besides refinement, the delay and the shape mismatch carry (``delay_terms``, ``mismatch_terms``):
  controls  - each record's actual control-difference waveforms (numerics.get_controls) applied to that record alone
              at the control's level, |change| summed over the controls and the two records (no correlation between
              the two separate runs is credited); a control under which the quantity is undefined, or whose
              waveform is not finite where it is read, loses the term (LOST_IN_CONTROL, None);
  interpolation - the same with each record's signed resampling-error estimate (fine level);
  method    - delay: the largest of (i) the change over the declared dense scan of enlarged windows
              (rules.QH_SHIFT_WINDOW_SCAN: half-widths +-60 to +-100 M in 0.25 M steps), (ii) a log-parabolic peak
              refinement, (iii) two other estimators on the production window (a normalized cross-correlation, and a
              least-squares fit of the exact phase-factor shift with a free amplitude) and (iv) the estimator's own
              error on an exact copy (E1 shifted by the predicted delay through the same estimator and window); a
              window narrower than the production one cuts further into the packet and is not a variant (the change
              for a +-40 M window is reported, descriptive); mismatch: a cubic-spline shift instead of the exact
              phase factor (the statistic is defined on the packet window, so the mismatch over enlarged windows is
              reported as a descriptive number, not as a term).
  A missing term is None (the quantity is then at best REFINEMENT_ONLY), never zero.

* ``qh_loop_consistency``: the stored correction is C = C_1/(1 - L), i.e. c = c_1 + L*c in time.  After
  the first packet, c should therefore equal (L*c)(t), the record convolved with the loop kernel.  This
  needs no windowing of the first packet.  It is internal consistency between the time-domain production
  and the real-axis prescription, not an independent benchmark.

No decision is made in this module: tau_corr and the hierarchy delay and mismatch are records.  Their refinement
ladders (``tau_corr_levels``, ``delay_measured_xcorr_levels``; the mismatch's own ``levels``) keep a NON_ASYMPTOTIC
sigma_num as what it is, a descriptive level spread, and the other terms are kept apart (``delay_terms`` /
``mismatch_terms``, sum_non_refinement).  A consumer that decides on them uses evidence.decide with the ladder and those
other terms: a CONVERGED estimate joins the uncertainty, a descriptive spread never does (the quantity is then decided
on each refinement level, its level values being the ladder's levels), and an unquantified ladder decides nothing.
"""
from __future__ import annotations

import math
from typing import Optional

import numpy as np

from . import qh as qhmod
from . import rules
from . import spectral
from .evidence import UNQUANTIFIED, scalar_uncertainty
from .pulses import crest_envelope

HIERARCHY_LAG_SEARCH = 5.0                   # +- M around the predicted delay (the cross-correlation lag search)

N_FFT_QH = 1 << 15


def _tau_corr_one(t: np.ndarray, r: np.ndarray, bh: np.ndarray) -> dict:
    om, C = spectral.transform(t, r)
    _, B = spectral.transform(t, bh)
    band = (om > 0.03) & (om < 1.2) & (np.abs(B) >= 1e-3 * np.max(np.abs(B)))
    P = np.abs(C[band]) ** 2
    wc = float(np.sum(om[band] * P) / np.sum(P))
    H = C[band] / B[band]
    ph = np.unwrap(np.angle(H))
    tau = np.gradient(ph, om[band])
    end_frac = float(np.max(np.abs(r[-200:])) / np.max(np.abs(r)))
    state = "OK" if end_frac < 1e-3 else "RECORD_TRUNCATES_RESPONSE"
    return {"omega_c": wc, "tau_corr_at_omega_c": float(np.interp(wc, om[band], tau)),
            "tau_corr_weighted": float(np.sum(tau * P) / np.sum(P)), "end_fraction": end_frac, "state": state}


def tau_corr(t: np.ndarray, r, bh, p_decl: Optional[float] = None) -> dict:
    """tau_corr of the fine level (keys as before) with its refinement term: ``r`` and ``bh`` of shape (3, n)
    (coarse, medium, fine) and the declared order ``p_decl`` give ``tau_corr_levels`` (each level at its own centre
    frequency, graded in M) and ``sigma_num``; one level (shape (n,)) or no order leaves them UNQUANTIFIED."""
    r, bh = np.asarray(r, float), np.asarray(bh, float)
    if r.ndim == 1:
        out = _tau_corr_one(t, r, bh)
        lv = {"state": UNQUANTIFIED, "sigma_num": None, "levels": [None, None, out["tau_corr_at_omega_c"]],
              "p_obs": None, "reason": "one level given: no refinement term (pass the three levels and p_decl)"}
        return {**out, "tau_corr_levels": lv, "sigma_num": None}
    rows = [_tau_corr_one(t, r[i], bh[i]) for i in range(r.shape[0])]
    out = dict(rows[-1])
    vals = [x["tau_corr_at_omega_c"] for x in rows]
    if p_decl is None or len(rows) != 3:
        lv = {"state": UNQUANTIFIED, "sigma_num": None, "levels": vals, "p_obs": None,
              "reason": "three levels and the declared order are needed for the refinement term"}
    else:
        lv = scalar_uncertainty(vals, p_decl).as_dict()
        out["omega_c_levels"] = scalar_uncertainty([x["omega_c"] for x in rows], p_decl).as_dict()
    out.update(tau_corr_levels=lv, sigma_num=lv["sigma_num"], state_levels=[x["state"] for x in rows])
    return out


def fourier_shift(t: np.ndarray, y: np.ndarray, delay: float, n_fft: int = N_FFT_QH) -> np.ndarray:
    """y(t - delay) by an exact phase factor (zero padding avoids wrap-around for |delay| << n_fft dt)."""
    dt = float(t[1] - t[0])
    F = np.fft.rfft(y, n_fft)
    w = 2 * np.pi * np.fft.rfftfreq(n_fft, dt)
    return np.fft.irfft(F * np.exp(-1j * w * delay), n_fft)[: t.size]


def _xcorr_delay(t: np.ndarray, a: np.ndarray, b: np.ndarray, m: np.ndarray, delay: float,
                 refine: str = "parabolic", normalized: bool = False) -> Optional[float]:
    """Delay of b against a by cross-correlation over the mask m, lags delay +- HIERARCHY_LAG_SEARCH M, the sampled
    maximum refined by a parabola ("parabolic") or a log-parabola ("log", where the three values are positive);
    ``normalized``: each lag's correlation divided by the norm of the shifted a over m (a method variant).  A maximum
    on the edge of the lag search, or a non-finite correlation, is no measurement (None)."""
    dt = float(t[1] - t[0])
    lags = np.arange(int((delay - HIERARCHY_LAG_SEARCH) / dt), int((delay + HIERARCHY_LAG_SEARCH) / dt) + 1)
    if normalized:
        cc = np.array([float(np.dot(b[m], np.roll(a, k)[m]) / np.linalg.norm(np.roll(a, k)[m])) for k in lags])
    else:
        cc = np.array([float(np.dot(b[m], np.roll(a, k)[m])) for k in lags])
    if not np.all(np.isfinite(cc)):
        return None
    k = int(np.argmax(cc))
    if not 0 < k < len(cc) - 1:
        return None
    y0, y1, y2 = cc[k - 1], cc[k], cc[k + 1]
    if refine == "log" and min(y0, y1, y2) > 0:
        y0, y1, y2 = np.log([y0, y1, y2])
    den = y0 - 2 * y1 + y2
    d = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    return float((lags[k] + d) * dt)


def _lsq_delay(t: np.ndarray, a: np.ndarray, b: np.ndarray, m: np.ndarray, start: Optional[float]) -> Optional[float]:
    """Delay of b against a by a least-squares fit of the exact phase-factor shift with a free amplitude over the mask m
    (minimizes |b - A a(t - tau)|^2 over tau within +-0.5 M of ``start``; a method variant).  None without a start or
    with a minimum within 1e-3 M of that bracket's edge (the bounded minimizer stops near, not on, a bound)."""
    from scipy.optimize import minimize_scalar
    if start is None or not math.isfinite(start):
        return None
    bm = b[m]

    def cost(tau):
        s = fourier_shift(t, a, tau)[m]
        ss = float(np.dot(s, s))
        return float(np.dot(bm, bm)) - (float(np.dot(bm, s)) ** 2 / ss if ss > 0 else 0.0)
    r = minimize_scalar(cost, bounds=(start - 0.5, start + 0.5), method="bounded", options={"xatol": 1e-10})
    if not r.success or abs(r.x - start) > 0.5 - 1e-3:
        return None
    return float(r.x)


def _spline_shift(t: np.ndarray, y: np.ndarray, delay: float) -> np.ndarray:
    """y(t - delay) by cubic-spline interpolation (method variant of the exact phase factor); NaN before t[0]."""
    from scipy.interpolate import CubicSpline
    return CubicSpline(t, y, extrapolate=False)(t - delay)


def _mismatch(t: np.ndarray, a: np.ndarray, b: np.ndarray, m: np.ndarray, delay: float,
              shift: str = "fourier") -> Optional[float]:
    """Relative RMS of b - a(t - delay) over m (a shifted by the exact phase factor, or by a cubic spline)."""
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b[m]))):
        return None
    sh = fourier_shift(t, a, delay) if shift == "fourier" else _spline_shift(t, a, delay)
    diff = b[m] - sh[m]
    den = float(np.sqrt(np.mean(b[m] ** 2)))
    v = float(np.sqrt(np.mean(diff ** 2))) / den if den > 0 else math.nan
    return v if math.isfinite(v) else None


def _read_span(t: np.ndarray, m: np.ndarray, delay: float) -> tuple:
    """Masks of the samples the cross-correlation and the shift read: of a (the E1 record, rolled over the lag
    search) and of b (the E2 record, the window)."""
    lo, hi = float(t[m][0]), float(t[m][-1])
    ra = (t >= lo - delay - HIERARCHY_LAG_SEARCH - 1.0) & (t <= hi - delay + HIERARCHY_LAG_SEARCH + 1.0)
    return ra, m


def _hierarchy_terms(e1, e2, t, m, delay, xc, mis) -> tuple:
    """Controls, interpolation and method terms of the free delay (fine level) and of the shape mismatch (module
    doc).  ``xc`` and ``mis`` are the per-level base values.  Returns (delay_terms, mismatch_terms)."""
    from . import numerics
    from .evidence import ASSESSED, NOT_ASSESSED
    _, rb = _read_span(t, m, delay)
    recs = ((e1, "E1"), (e2, "E2"))

    def pert(which, lv, dy):
        a = e1.res[lv] + dy if which == "E1" else e1.res[lv]
        b = e2.res[lv] + dy if which == "E2" else e2.res[lv]
        return a, b

    def finite_where_read(which, dy):
        # E1 is shifted by a phase factor over the whole record (and rolled over the lag search); E2 is read in m
        return bool(np.all(np.isfinite(dy))) if which == "E1" else bool(np.all(np.isfinite(dy[rb])))

    # controls: each record's control waveforms applied to that record alone, at the control's level
    cs = {w: numerics.get_controls(e) for e, w in recs}
    dct, mct = {"per_control": {}}, {"per_control": {}}
    bad = [f"{w}: {c.reason}" for w, c in cs.items() if c.state != ASSESSED]
    if bad:
        for d in (dct, mct):
            d.update(controls=None, controls_state=NOT_ASSESSED, controls_reason="; ".join(bad))
    else:
        sd, sm, lost = 0.0, 0.0, []
        for (e, w) in recs:
            for cw in cs[w].waves:
                lv, dy = cw.level, cw.residual_diff
                if not finite_where_read(w, dy) or xc[lv] is None or mis[lv] is None:
                    lost.append(f"{w}:{cw.name}")
                    continue
                a, b = pert(w, lv, dy)
                dv, mv = _xcorr_delay(t, a, b, m, delay), _mismatch(t, a, b, m, delay)
                if dv is None or mv is None:
                    lost.append(f"{w}:{cw.name}")
                    continue
                dct["per_control"][f"{w}:{cw.name}"] = abs(dv - xc[lv])
                mct["per_control"][f"{w}:{cw.name}"] = abs(mv - mis[lv])
                sd += abs(dv - xc[lv])
                sm += abs(mv - mis[lv])
        n = sum(len(c.waves) for c in cs.values())
        if lost:
            for d in (dct, mct):
                d.update(controls=None, controls_state="LOST_IN_CONTROL", controls_lost=lost,
                         controls_reason="undefined, or the control waveform not finite where it is read")
        elif n == 0:
            for d in (dct, mct):
                d.update(controls=None, controls_state=NOT_ASSESSED, controls_reason="no control acts on the records")
        else:
            dct.update(controls=float(sd), controls_state=ASSESSED, n_controls=n)
            mct.update(controls=float(sm), controls_state=ASSESSED, n_controls=n)
    # interpolation: each record's signed resampling-error estimate, fine level
    si, mi, miss = 0.0, 0.0, []
    for (e, w) in recs:
        dy = numerics.get_interp_signed(e).get("res")
        if dy is None or not finite_where_read(w, dy) or xc[2] is None or mis[2] is None:
            miss.append(w)
            continue
        a, b = pert(w, 2, dy)
        dv, mv = _xcorr_delay(t, a, b, m, delay), _mismatch(t, a, b, m, delay)
        if dv is None or mv is None:
            miss.append(w)
            continue
        si += abs(dv - xc[2])
        mi += abs(mv - mis[2])
    for d, v in ((dct, si), (mct, mi)):
        if miss:
            d.update(interpolation=None, interp_state=NOT_ASSESSED,
                     interp_reason=f"no finite interpolation estimate where it is read ({', '.join(miss)})")
        else:
            d.update(interpolation=float(v), interp_state=ASSESSED)
    # method (fine level): the declared dense window scan, a log-parabolic peak, two other estimators on the
    # production window and the estimator's own error on an exact copy (module doc); the largest |change| is the term
    c1, c2 = e1.res[2], e2.res[2]
    tc = 0.5 * (float(t[m][0]) + float(t[m][-1]))
    h0, h1, hs = rules.QH_SHIFT_WINDOW_SCAN
    scan = {}
    for hw in h0 + hs * np.arange(int(round((h1 - h0) / hs)) + 1):
        v = _xcorr_delay(t, c1, c2, (t >= tc - hw) & (t <= tc + hw), delay)
        scan[float(hw)] = None if (v is None or xc[2] is None) else abs(v - xc[2])
    s_ok = [v for v in scan.values() if v is not None]
    hw_max = max(scan, key=lambda h: -1.0 if scan[h] is None else scan[h])
    copy = _xcorr_delay(t, c1, fourier_shift(t, c1, delay), m, delay)
    var = {"log-parabolic peak": _xcorr_delay(t, c1, c2, m, delay, refine="log"),
           "normalized cross-correlation": _xcorr_delay(t, c1, c2, m, delay, normalized=True),
           "least-squares phase-factor fit": _lsq_delay(t, c1, c2, m, xc[2])}
    ch = {k: (None if (v is None or xc[2] is None) else abs(v - xc[2])) for k, v in var.items()}
    ch[f"window scan +-{h0:g}..{h1:g} M (step {hs:g} M), largest change"] = (
        None if len(s_ok) != len(scan) else float(max(s_ok)))
    ch["exact-copy error (E1 shifted by the predicted delay)"] = None if copy is None else abs(copy - delay)
    dct["method_variants"] = ch
    dct["method_window_scan"] = {"half_widths_M": [h0, h1, hs], "n_windows": len(scan),
                                 "largest_change_M": None if not s_ok else float(max(s_ok)),
                                 "at_half_width_M": hw_max, "n_undefined": len(scan) - len(s_ok)}
    dct["method"] = None if any(v is None for v in ch.values()) else float(max(ch.values()))
    tw = (t >= tc - rules.QH_SHIFT_TRUNCATED_WINDOW) & (t <= tc + rules.QH_SHIFT_TRUNCATED_WINDOW)
    tv = _xcorr_delay(t, c1, c2, tw, delay)
    dct["truncated_window_change_descriptive"] = {
        "half_width_M": rules.QH_SHIFT_TRUNCATED_WINDOW,
        "change_M": None if (tv is None or xc[2] is None) else abs(tv - xc[2]),
        "note": "a window that cuts into the packet biases the un-normalized cross-correlation; not a variant"}
    ms = _mismatch(t, c1, c2, m, delay, shift="spline")
    mct["method_variants"] = {"cubic-spline shift": None if (ms is None or mis[2] is None) else abs(ms - mis[2])}
    mct["method"] = mct["method_variants"]["cubic-spline shift"]
    mct["window_variants_descriptive"] = {f"+-{hw:g} M": _mismatch(t, c1, c2, (t >= tc - hw) & (t <= tc + hw), delay)
                                          for hw in rules.QH_SHIFT_WINDOW_VARIANTS}
    for d in (dct, mct):
        terms = [d.get("controls"), d.get("interpolation"), d.get("method")]
        d["sum_non_refinement"] = None if any(x is None for x in terms) else float(sum(terms))
        d["missing"] = [k for k, x in zip(("controls", "interpolation", "method"), terms) if x is None]
    return dct, mct


def qh_hierarchy_shift(e1, e2, t_first_2: float, half_width: float = 60.0) -> dict:
    """Compare c_E2(t) with c_E1(t - 8 ln(E2/E1)) around the first E2 packet, on all three levels; the free delay by
    cross-correlation on every level; the controls, interpolation and method terms of both (module doc)."""
    delay = 8.0 * math.log(e2.params["EplM"] / e1.params["EplM"])
    t = e1.t
    out = {"delay_predicted": delay, "window": [t_first_2 - half_width, t_first_2 + half_width], "levels": []}
    m = (t >= t_first_2 - half_width) & (t <= t_first_2 + half_width)
    for lv in range(3):
        shifted = fourier_shift(t, e1.res[lv], delay)
        diff = e2.res[lv][m] - shifted[m]
        out["levels"].append(float(np.sqrt(np.mean(diff ** 2)) / np.sqrt(np.mean(e2.res[lv][m] ** 2))))
    # best-fit delay by cross-correlation on every level (parabolic refinement), as a free measurement; a maximum on
    # the edge of the lag search is not a measured delay (None, MAX_ON_SEARCH_EDGE), never the edge lag itself
    xc = [_xcorr_delay(t, e1.res[lv], e2.res[lv], m, delay) for lv in range(3)]
    out["delay_measured_xcorr"] = xc[2]
    out["delay_xcorr_state"] = "OK" if xc[2] is not None else "MAX_ON_SEARCH_EDGE"
    ev = scalar_uncertainty(xc, e2.declared_order["residual"]).as_dict()
    out["delay_measured_xcorr_levels"] = ev
    out["delay_measured_xcorr_sigma_num"] = ev["sigma_num"]
    out["relative_mismatch_fine"] = out["levels"][2]
    mis = [v if math.isfinite(v) else None for v in out["levels"]]
    out["delay_terms"], out["mismatch_terms"] = _hierarchy_terms(e1, e2, t, m, delay, xc, mis)
    return out


def qh_loop_consistency(entry, t_first: float, spacing_guess: float, edge: float = 15.0) -> dict:
    """Compare the record after its first packet with the record convolved with the loop kernel L."""
    t, c = entry.t, entry.res[2]
    dt = float(t[1] - t[0])
    w = 2 * np.pi * np.fft.rfftfreq(N_FFT_QH, dt)
    sel = (w > 1e-3) & (w <= 1.5)
    lp = qhmod.loop(w[sel], entry.params["EplM"])
    Lw = np.zeros(w.shape, complex)
    Lw[sel] = lp["L"]
    F = np.fft.rfft(c, N_FFT_QH)
    Lc = np.fft.irfft(F * np.conj(Lw), N_FFT_QH)[: t.size]       # physical C*L <=> rfft(c) conj(L)
    hi = float(t[-1]) - edge
    t2 = t_first + spacing_guess
    m = (t >= t2 - 25.0) & (t <= min(t2 + 25.0, hi))          # around the measured second packet
    width = int(round(2 * np.pi / 0.31 / dt))
    em, ep, ed = crest_envelope(c, width), crest_envelope(Lc, width), crest_envelope(c - Lc, width)
    km, kp = int(np.argmax(np.where(m, em, 0))), int(np.argmax(np.where(m, ep, 0)))
    m1 = (t >= t_first - 0.5 * spacing_guess) & (t < t_first + 0.5 * spacing_guess)
    first_peak = float(np.max(em[m1]))
    P = np.abs(F[sel]) ** 2
    wgt = P * lp["absL"] ** 2
    tau_w = float(np.sum(lp["tau_loop"] * wgt) / np.sum(wgt))
    tau_sd = float(np.sqrt(np.sum((lp["tau_loop"] - tau_w) ** 2 * wgt) / np.sum(wgt)))
    return {"window": [float(t2 - 25.0), float(min(t2 + 25.0, hi))],
            "loop_tau_dispersion": tau_sd,
            "second_packet_suppression": float(np.max(ed[m]) / np.max(em[m])),
            "second_peak_time_measured": float(t[km]), "second_peak_time_predicted": float(t[kp]),
            "ratio_measured": float(em[km] / first_peak), "ratio_predicted": float(ep[kp] / first_peak),
            "loop_weighted_omega": float(np.sum(w[sel] * P * lp["absL"] ** 2) / np.sum(P * lp["absL"] ** 2)),
            "loop_weighted_tau": float(np.sum(lp["tau_loop"] * P * lp["absL"] ** 2) / np.sum(P * lp["absL"] ** 2)),
            "absL_at_0.375": float(qhmod.loop(np.array([0.375]), entry.params["EplM"])["absL"][0]),   # direct
            "note": "internal consistency of the production correction with C = C_1/(1 - L); not an independent benchmark"}
