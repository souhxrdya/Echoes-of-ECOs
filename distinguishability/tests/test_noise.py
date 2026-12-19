"""The stored noise curve, the band, the strain-shape weighting and synthetic controls of the conversion."""
import math

import numpy as np
import pytest

from eco_distinguish import conventions as C
from eco_distinguish import core, noise
from eco_distinguish import evaluate as ev
from conftest import packet


@pytest.fixture(scope="module")
def curve():
    return noise.load_curve()


def test_curve_is_the_recorded_file(curve):
    assert curve.sha256 == curve.provenance["sha256"]
    assert curve.f.size == 3000 and curve.f[0] == 5.0 and curve.f[-1] == 5000.0
    assert curve.provenance["quantity"].startswith("ASD") or "ASD" in curve.summary()["quantity"]
    # values read from the document's file (amplitude spectral density, 1/sqrt(Hz))
    i = int(np.argmin(np.abs(curve.f - 100.0)))
    assert curve.asd[i] == pytest.approx(4.08e-24, rel=0.02)
    assert np.min(curve.asd) == pytest.approx(3.3484e-24, rel=1e-4)


def test_psd_is_asd_squared_and_never_extrapolated(curve):
    np.testing.assert_allclose(curve.psd(curve.f[::50]), curve.asd[::50] ** 2, rtol=1e-12)
    np.testing.assert_allclose(curve.psd(curve.f[::50], "linpsd"), curve.asd[::50] ** 2, rtol=1e-12)
    with pytest.raises(noise.NoiseCurveError):
        curve.psd(np.array([4.0]))
    with pytest.raises(noise.NoiseCurveError):
        curve.psd(np.array([6000.0]))


def test_band_edges_and_mass_mapping():
    assert C.band(30.0)[0] == pytest.approx(73.9, abs=0.1)
    assert C.band(60.0)[0] == pytest.approx(36.9, abs=0.1)
    assert C.band(100.0)[0] == pytest.approx(22.2, abs=0.1)
    assert C.band(200.0)[0] == pytest.approx(11.1, abs=0.1)
    assert C.band(200.0, f_det=20.0)[0] == 20.0
    assert C.band(30.0, x_min=None)[0] == C.F_DET
    assert C.f_of_momega(0.37367, 60.0) == pytest.approx(201.2, abs=0.2)
    assert C.OMEGA_RAD == pytest.approx(0.0686, abs=1e-4)
    assert C.R_OBS == pytest.approx(87.4895, abs=1e-3)


def test_weights_are_strain_shape_over_psd(curve):
    fr = core.make_frame(np.arange(C.N_SAMPLES) * C.DT, C.WINDOWS["F"])
    for m in C.MASSES:
        b1, w1 = noise.weights(curve, fr.omega, m, "TI")
        b2, w2 = noise.weights(curve, fr.omega, m, "IT")
        assert np.array_equal(b1, b2)
        f = fr.omega[b1] / (2 * np.pi * C.T_MSUN * m)
        np.testing.assert_allclose(w1 / w2, noise.F_REF ** 2 / f ** 2, rtol=1e-12)
        lo, hi = C.band(m)
        assert f[0] >= lo and f[-1] <= hi


def test_finite_radius_factor_and_the_flat_space_solution():
    """u(x) = exp(ix) (1 + 3i/x - 3/x^2) solves u'' + (1 - 6/x^2) u = 0 (the l = 2 outgoing solution); its modulus
    squared relative to the asymptotic amplitude is 1 + 3/x^2 + 9/x^4."""
    x = np.linspace(2.0, 30.0, 2001)
    u = lambda x: np.exp(1j * x) * (1 + 3j / x - 3 / x ** 2)
    h = 1e-4
    upp = (u(x + h) - 2 * u(x) + u(x - h)) / h ** 2
    assert np.max(np.abs(upp + (1 - 6 / x ** 2) * u(x))) < 1e-5
    np.testing.assert_allclose(noise.finite_radius_factor_sq(x), np.abs(u(x)) ** 2, rtol=1e-12)
    assert math.sqrt(noise.finite_radius_factor_sq(6.0)) - 1 < 0.045


def _strain_pair(t):
    """Two smooth strain-like packets psi and their exact Q = (1/2) d psi / dt."""
    out = []
    for t0, wdt, om, ph in ((300.0, 12.0, 0.40, 0.0), (302.0, 14.0, 0.37, 0.6)):
        s = (t - t0) / wdt
        env = np.exp(-0.5 * s ** 2)
        psi = env * np.cos(om * (t - t0) + ph)
        dpsi = env * (-(s / wdt) * np.cos(om * (t - t0) + ph) - om * np.sin(om * (t - t0) + ph))
        out.append((psi, 0.5 * dpsi))
    return out


@pytest.mark.parametrize("mass", C.MASSES)
def test_TI_conversion_against_the_known_strain(curve, mass):
    """Synthetic control: Q = (1/2) psi'.  The TI weighting of Q (taper, transform, 1/f^2) gives the same mismatch as
    the strain psi itself weighted by 1/S_n, and IT (integrate from the record start) agrees too."""
    t = np.arange(C.N_SAMPLES) * C.DT
    (p1, q1), (p2, q2) = _strain_pair(t)
    fr = core.make_frame(t, C.WINDOWS["L"])
    bins, w_ti = noise.weights(curve, fr.omega, mass, "TI")
    _, w_it = noise.weights(curve, fr.omega, mass, "IT")
    s_ti, s_h = core.noise_space(fr, bins, w_ti), core.noise_space(fr, bins, w_it)
    sp = lambda x: core.spectrum(fr, core.segment(fr, x, C.NOISE_RAMP))
    m_ti = core.mismatch_opt(s_ti, sp(q1), sp(q2), 5.0, True)
    m_h = core.mismatch_opt(s_h, sp(p1), sp(p2), 5.0, True)
    assert m_ti["M"] == pytest.approx(m_h["M"], rel=1e-6)
    assert m_ti["tau"] == pytest.approx(m_h["tau"], abs=1e-6)
    # the norm ratio is the constant (pi T_M F_REF)^2
    r = s_ti.inner(sp(q1), sp(q1)) / s_h.inner(sp(p1), sp(p1))
    assert r == pytest.approx((math.pi * C.T_MSUN * mass * noise.F_REF) ** 2, rel=1e-6)
    # IT through the evaluate path
    st = ev.replace(ev.PRODUCTION, conversion="IT")
    A = ev._noise_spectrum(fr, q1, st, t)
    B = ev._noise_spectrum(fr, q2, st, t)
    m_it = core.mismatch_opt(s_h, A, B, 5.0, True)
    assert m_it["M"] == pytest.approx(m_h["M"], rel=1e-4)


def test_integrated_strain():
    t = np.arange(2000) * 0.07
    q = np.cos(0.3 * t)
    h = noise.integrated_strain(q, 0.07)
    np.testing.assert_allclose(h, 2 * np.sin(0.3 * t) / 0.3, atol=1e-3)
