"""Delays measured from the waveforms, and the QH-specific delay tests.

* ``tau_corr``: the delay of the residual (correction) relative to the BH response,
  tau_corr(w) = d arg[C~(w)/psi~_BH(w)]/dw with psi~ = int psi e^{+i w t} dt.  For one delayed copy
  r(t) = a psi_BH(t - T) it equals T; for several overlapping contributions it is a weighted mean and is
  the delay of no single pulse.  It is evaluated at the power-weighted centre frequency of C and quoted
  only where |psi~_BH| > 1e-3 of its maximum and the record contains the response (the residual at the
  record end is below 1e-3 of its maximum); otherwise RECORD_TRUNCATES_RESPONSE.

* ``qh_hierarchy_shift``: the OWA identity R(E2) = R(E1) exp(8 i w ln(E2/E1)) makes the first QH packet of
  E2 an exact copy of that of E1 delayed by 8 ln(E2/E1) M (independent of frequency); later packets are
  delayed by multiples.  The test shifts the E1 correction by that delay (Fourier phase) and compares it
  with the E2 correction around the E2 first packet.

* ``qh_loop_consistency``: the stored correction is C = C_1/(1 - L), i.e. c = c_1 + L*c in time.  After
  the first packet, c should therefore equal (L*c)(t), the record convolved with the loop kernel.  This
  needs no windowing of the first packet.  It is internal consistency between the time-domain production
  and the real-axis prescription, not an independent benchmark.
"""
from __future__ import annotations

import math
from typing import Optional

import numpy as np

from . import qh as qhmod
from . import spectral
from .pulses import crest_envelope

N_FFT_QH = 1 << 15


def tau_corr(t: np.ndarray, r: np.ndarray, bh: np.ndarray) -> dict:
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


def fourier_shift(t: np.ndarray, y: np.ndarray, delay: float, n_fft: int = N_FFT_QH) -> np.ndarray:
    """y(t - delay) by an exact phase factor (zero padding avoids wrap-around for |delay| << n_fft dt)."""
    dt = float(t[1] - t[0])
    F = np.fft.rfft(y, n_fft)
    w = 2 * np.pi * np.fft.rfftfreq(n_fft, dt)
    return np.fft.irfft(F * np.exp(-1j * w * delay), n_fft)[: t.size]


def qh_hierarchy_shift(e1, e2, t_first_2: float, half_width: float = 60.0) -> dict:
    """Compare c_E2(t) with c_E1(t - 8 ln(E2/E1)) around the first E2 packet, on all three levels."""
    delay = 8.0 * math.log(e2.params["EplM"] / e1.params["EplM"])
    t = e1.t
    out = {"delay_predicted": delay, "window": [t_first_2 - half_width, t_first_2 + half_width], "levels": []}
    m = (t >= t_first_2 - half_width) & (t <= t_first_2 + half_width)
    for lv in range(3):
        shifted = fourier_shift(t, e1.res[lv], delay)
        diff = e2.res[lv][m] - shifted[m]
        out["levels"].append(float(np.sqrt(np.mean(diff ** 2)) / np.sqrt(np.mean(e2.res[lv][m] ** 2))))
    # best-fit delay by cross-correlation of the fine level (parabolic refinement), as a free measurement
    a, b = e1.res[2], e2.res[2]
    lags = np.arange(int((delay - 5) / 0.07), int((delay + 5) / 0.07) + 1)
    cc = [float(np.dot(b[m], np.roll(a, k)[m])) for k in lags]
    k = int(np.argmax(cc))
    if 0 < k < len(cc) - 1:
        d = 0.5 * (cc[k - 1] - cc[k + 1]) / (cc[k - 1] - 2 * cc[k] + cc[k + 1])
    else:
        d = 0.0
    out["delay_measured_xcorr"] = float((lags[k] + d) * (t[1] - t[0]))
    out["relative_mismatch_fine"] = out["levels"][2]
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
    return {"window": [float(t2 - 25.0), float(min(t2 + 25.0, hi))],
            "second_packet_suppression": float(np.max(ed[m]) / np.max(em[m])),
            "second_peak_time_measured": float(t[km]), "second_peak_time_predicted": float(t[kp]),
            "ratio_measured": float(em[km] / first_peak), "ratio_predicted": float(ep[kp] / first_peak),
            "loop_weighted_omega": float(np.sum(w[sel] * P * lp["absL"] ** 2) / np.sum(P * lp["absL"] ** 2)),
            "loop_weighted_tau": float(np.sum(lp["tau_loop"] * P * lp["absL"] ** 2) / np.sum(P * lp["absL"] ** 2)),
            "absL_at_0.375": float(np.interp(0.375, w[sel], lp["absL"])),
            "note": "internal consistency of the production correction with C = C_1/(1 - L); not an independent benchmark"}
