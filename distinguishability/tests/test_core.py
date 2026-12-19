"""Comparison mathematics on synthetic records with known answers, and against an independent direct implementation."""
import math

import numpy as np
import pytest

from eco_distinguish import conventions as C
from eco_distinguish import core
from conftest import packet

L = (190.0, 500.0, True)
P = (100.0, 150.0, False)


def spaces(t, bounds, pad=C.PAD_FACTOR):
    fr = core.make_frame(t, bounds, pad=pad)
    return fr, core.white_space(fr)


def spec(fr, x, ramp=0.0):
    return core.spectrum(fr, core.segment(fr, x, ramp))


# ------------------------------------------------------------------------------------------------ frames
def test_frames_are_odd_and_have_room_for_every_shift(grid):
    for name, b in C.WINDOWS.items():
        fr = core.make_frame(grid, b)
        assert fr.nf % 2 == 1
        assert fr.off * fr.dt >= C.SHIFT_FRAME                       # room before the segment
        assert (fr.nf - fr.off - fr.n) * fr.dt >= C.SHIFT_FRAME      # and after it
        assert fr.nf >= C.PAD_FACTOR * fr.n
        n = fr.nf
        for p in (3, 5, 7):
            while n % p == 0:
                n //= p
        assert n == 1


def test_window_outside_the_record_is_an_error_not_zeros(grid):
    with pytest.raises(ValueError):
        core.window_indices(grid, (600.0, 700.0, True))


def test_window_convention_matches_stage3(grid):
    from eco_signatures import evidence
    for name in ("P", "R", "PR", "L", "F"):
        idx = core.window_indices(grid, C.WINDOWS[name])
        m = evidence.window_mask(grid, name)
        assert np.array_equal(idx, np.flatnonzero(m))


# ------------------------------------------------------------------------------------------------ normalization
def test_white_inner_product_is_the_time_domain_sum(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 300, 15, 0.4) + 0.01
    b = packet(grid, 320, 25, 0.3, 0.7) - 0.02
    sa, sb = core.segment(fr, a, 0.0), core.segment(fr, b, 0.0)
    direct = float(np.sum(sa * sb) * fr.dt)
    assert sp.inner(spec(fr, a), spec(fr, b)) == pytest.approx(direct, rel=1e-13)


def test_noise_inner_product_against_a_direct_dft(grid):
    """<a, b>_n = (2/nf) sum_band Re(A conj(B)) w with A an explicit DFT of the frame (no FFT)."""
    fr = core.make_frame(grid, P, pad=4)
    rng = np.random.default_rng(1)
    bins = np.arange(40, 400)
    w = rng.uniform(0.5, 2.0, bins.size)
    sp = core.noise_space(fr, bins, w)
    a = packet(grid, 125, 5, 0.5)
    b = packet(grid, 128, 6, 0.45, 0.3)
    n = np.arange(fr.nf)
    E = np.exp(-2j * np.pi * np.outer(bins, n[fr.off:fr.off + fr.n]) / fr.nf)
    Ad, Bd = E @ core.segment(fr, a, 0.0), E @ core.segment(fr, b, 0.0)
    direct = 2.0 / fr.nf * float(np.sum((Ad * np.conj(Bd)).real * w))
    assert sp.inner(spec(fr, a), spec(fr, b)) == pytest.approx(direct, rel=1e-10)


def test_shift_and_phase_are_exact_isometries(grid):
    fr, sp = spaces(grid, L)
    B = spec(fr, packet(grid, 300, 20, 0.35) + 0.05)
    nb = sp.norm(B)
    for tau, phi in ((0.0, 1.0), (0.0351, 0.0), (-3.217, 2.5), (49.9, -1.0)):
        assert sp.norm(sp.transform(B, tau, phi)) == pytest.approx(nb, rel=1e-13)


def test_phase_rotation_of_a_cosine(grid):
    """R_phi cos(w t) = cos(w t - phi) for a component on a frame frequency."""
    fr, sp = spaces(grid, P)
    k = 300
    w = 2 * np.pi * k / (fr.nf * fr.dt)
    tt = np.arange(fr.nf) * fr.dt
    x = np.cos(w * tt)
    X = np.fft.rfft(x)
    y = np.fft.irfft(sp.transform(X, 0.0, 0.9), fr.nf)
    assert np.max(np.abs(y - np.cos(w * tt - 0.9))) < 1e-10


# ------------------------------------------------------------------------------------------------ known answers
def test_identical_records(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 330, 20, 0.4)
    A = spec(fr, a)
    r = core.mismatch_opt(sp, A, A, 5.0, True, with_support=True)
    assert r["M"] < 1e-14 and abs(r["tau"]) < 1e-6 and abs(r["phi"]) < 1e-6 and r["A"] == pytest.approx(1.0)
    assert core.normalized_distance_sq(sp, A, A, A - A) == 0.0


def test_amplitude_difference_is_hidden_by_the_normalized_overlap_and_seen_by_D(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 330, 20, 0.4)
    A, B = spec(fr, a), spec(fr, 3.0 * a)
    r = core.mismatch_opt(sp, A, B, 5.0, True)
    assert r["M"] < 1e-14                     # shape identical
    assert r["A"] == pytest.approx(1.0 / 3.0, rel=1e-10)     # the fitted amplitude records what was removed
    d = math.sqrt(sp.inner(A - B, A - B))
    assert d == pytest.approx(2.0 * sp.norm(A), rel=1e-12)  # the amplitude-sensitive distance does not hide it


def test_sign_flip(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 330, 20, 0.4)
    A, B = spec(fr, a), spec(fr, -a)
    assert 0.5 * core.normalized_distance_sq(sp, A, B) == pytest.approx(2.0, rel=1e-12)
    r = core.mismatch_opt(sp, A, B, 5.0, True)
    assert r["M"] < 1e-12 and abs(abs(r["phi"]) - math.pi) < 1e-6


def test_phase_shifted_record_is_recovered(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 330, 20, 0.4)
    A = spec(fr, a)
    B = sp.transform(A, 0.0, 1.1)                 # b = R_1.1 a exactly
    r = core.mismatch_opt(sp, A, B, 5.0, True)
    assert r["M"] < 1e-13 and r["phi"] == pytest.approx(-1.1, abs=1e-7) and abs(r["tau"]) < 1e-6
    # analytic phase offset of a narrow-band packet: recovered up to the envelope's own quadrature error
    b = packet(grid, 330, 20, 0.4, -0.8)          # b ~ R_0.8 a
    r = core.mismatch_opt(sp, A, spec(fr, b), 5.0, True)
    assert r["M"] < 1e-6 and r["phi"] == pytest.approx(-0.8, abs=1e-3)


@pytest.mark.parametrize("tau0", [0.0123, 1.234, -3.71, 4.9])
def test_fractionally_delayed_record(grid, tau0):
    fr, sp = spaces(grid, L)
    a = packet(grid, 330, 18, 0.45)
    b = packet(grid, 330 + tau0, 18, 0.45)        # b(t) = a(t - tau0)
    r = core.mismatch_opt(sp, spec(fr, a), spec(fr, b), 5.0, True)
    assert r["tau"] == pytest.approx(-tau0, abs=1e-6)
    assert abs(r["phi"]) < 1e-6 and r["M"] < 1e-12
    r = core.mismatch_opt(sp, spec(fr, a), spec(fr, b), 5.0, False)
    assert r["tau"] == pytest.approx(-tau0, abs=1e-6)


def test_delay_beyond_the_range_is_flagged_boundary(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 330, 10, 0.45)
    b = packet(grid, 345, 10, 0.45)
    r = core.mismatch_opt(sp, spec(fr, a), spec(fr, b), 5.0, True)
    assert r["boundary"] and r["M"] > 0.1
    r = core.mismatch_opt(sp, spec(fr, a), spec(fr, b), 20.0, True)
    assert not r["boundary"] and r["tau"] == pytest.approx(-15.0, abs=1e-5)


def test_multi_packet_delay_is_kept_by_the_prompt_anchor(grid):
    """Two packets 60 M apart; in b the second arrives 3 M later.  No single shift aligns both (F); anchored on the
    first packet the second window keeps the 3 M delay as a measurement."""
    a = packet(grid, 125, 4, 0.5) + 0.5 * packet(grid, 300, 8, 0.4)
    b = packet(grid, 125, 4, 0.5) + 0.5 * packet(grid, 303, 8, 0.4)
    frp, spp = spaces(grid, P)
    frl, spl = spaces(grid, L)
    rp = core.mismatch_opt(spp, spec(frp, a), spec(frp, b), 5.0, True)
    rl = core.mismatch_opt(spl, spec(frl, a), spec(frl, b), 5.0, True)
    assert abs(rp["tau"]) < 1e-6
    assert rl["tau"] - rp["tau"] == pytest.approx(-3.0, abs=1e-5)
    fa = core.fixed_alignment(spl, spec(frl, a), spec(frl, b), rp["tau"], rp["phi"], rp["A"], 1.0)
    assert fa["M"] > 0.1                          # anchored: the late delay is not removed


def test_zero_norm_is_undefined_not_zero(grid):
    fr, sp = spaces(grid, L)
    A = spec(fr, packet(grid, 330, 20, 0.4))
    Z = np.zeros_like(A)
    assert math.isnan(core.normalized_distance_sq(sp, A, Z))
    r = core.mismatch_opt(sp, A, Z, 5.0, True)
    assert math.isnan(r["M"]) and r["state"] == "UNDEFINED"


def test_shift_never_wraps_and_moved_signal_still_counts(grid):
    """A packet at the window edge is moved out by the shift: the frame has room, nothing wraps, and the part that
    leaves the window keeps its norm (support loss), so the optimum cannot create agreement by discarding it."""
    fr, sp = spaces(grid, L)
    base = packet(grid, 350, 10, 0.4)
    extra = 0.6 * packet(grid, 494, 2.5, 0.8)      # near the window end
    A, B = spec(fr, base), spec(fr, base + extra)
    lag = 286                                       # an integer lag moves the segment as an exact block
    y = np.fft.irfft(sp.transform(B, lag * fr.dt, 0.0), fr.nf)
    i_end = fr.off + fr.n
    assert np.max(np.abs(y[:fr.off + lag])) < 1e-12  # nothing wrapped to the frame start
    assert np.allclose(y[fr.off + lag:i_end + lag], core.segment(fr, base + extra, 0.0), atol=1e-12)
    assert np.max(np.abs(y[i_end:])) > 0.1          # the edge packet moved past the window end, still present
    assert core.support_loss(sp, B, lag * fr.dt, 0.0) > 0.05
    # a sub-sample shift uses the band-limited interpolant: a segment cut by the gate rings (Gibbs) over the frame,
    # with negligible energy far from the segment; nothing is discarded (isometry)
    y = np.fft.irfft(sp.transform(B, 20.0, 0.0), fr.nf)
    assert np.sum(y[:fr.off] ** 2) < 1e-12 * np.sum(y ** 2)
    r = core.mismatch_opt(sp, A, B, 20.0, True)
    floor = 1.0 - sp.inner(A, B) / (sp.norm(A) * sp.norm(B))
    assert r["M"] == pytest.approx(floor, rel=1e-3)  # no shift reduces the mismatch caused by the extra packet


# ------------------------------------------------------------------------------------------------ direct implementation
def test_integer_lag_overlaps_match_direct_time_domain_sums(grid):
    fr, sp = spaces(grid, P)
    a = packet(grid, 125, 5, 0.5) + 0.02
    b = packet(grid, 127, 6, 0.4, 0.4) - 0.01
    sa, sb = core.segment(fr, a, 0.0), core.segment(fr, b, 0.0)
    cr = sp.cross(spec(fr, a), spec(fr, b))
    lags, z = cr.grid(40)
    pa, pb = core.place(fr, sa), core.place(fr, sb)
    for lag, zz in zip(lags, z):
        direct = float(np.sum(pa * np.roll(pb, lag)) * fr.dt)
        assert cr.scale * (cr.c0 + zz.real) == pytest.approx(direct, rel=1e-10, abs=1e-14)


def test_optimum_matches_a_dense_direct_search(grid):
    """Bounded refinement + Newton polish against a dense search on the trigonometric interpolant evaluated by an
    explicit DFT (independent of the inverse-FFT grid)."""
    fr, sp = spaces(grid, P)
    a = packet(grid, 125, 4, 0.55)
    b = packet(grid, 126.37, 4.4, 0.5, 0.3)
    A, B = spec(fr, a), spec(fr, b)
    r = core.mismatch_opt(sp, A, B, 5.0, True)
    om = fr.omega[sp.bins]
    X = A[sp.bins] * np.conj(B[sp.bins]) * 2.0
    taus = np.linspace(-1.6, -1.1, 20001)
    vals = np.abs(np.exp(1j * np.outer(taus, om)) @ X)
    j = int(np.argmax(vals))
    assert r["tau"] == pytest.approx(taus[j], abs=5e-5)
    best = sp.scale * (float((A[0] * B[0]).real) + vals[j])
    assert r["A"] * sp.norm(B) ** 2 >= best * (1 - 1e-12)


def test_symmetry_of_the_statistics(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 320, 15, 0.42) + 0.3 * packet(grid, 380, 30, 0.2)
    b = packet(grid, 322.4, 17, 0.40, 0.5)
    A, B = spec(fr, a), spec(fr, b)
    r1 = core.mismatch_opt(sp, A, B, 5.0, True)
    r2 = core.mismatch_opt(sp, B, A, 5.0, True)
    assert r1["M"] == pytest.approx(r2["M"], rel=1e-9)
    assert r1["tau"] == pytest.approx(-r2["tau"], abs=1e-7)
    assert r1["phi"] == pytest.approx(-r2["phi"], abs=1e-7)
    assert core.normalized_distance_sq(sp, A, B) == pytest.approx(core.normalized_distance_sq(sp, B, A), rel=1e-12)


def test_stable_difference_form_matches_the_direct_form(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 320, 15, 0.42)
    d = 1e-6 * packet(grid, 400, 10, 0.3)
    A, B, D = spec(fr, a + d), spec(fr, a), spec(fr, d)
    m_stable = core.normalized_distance_sq(sp, A, B, D)
    m_direct = core.normalized_distance_sq(sp, A, B)
    assert m_stable == pytest.approx(m_direct, rel=1e-4)
    # identical totals with a known zero difference give exactly zero
    assert core.normalized_distance_sq(sp, B, B, np.zeros_like(B)) == 0.0


# ------------------------------------------------------------------------------------------------ sensitivity
def test_padding_does_not_change_the_unshifted_statistics(grid):
    a = packet(grid, 320, 15, 0.42)
    b = packet(grid, 321.3, 15, 0.42, 0.2)
    out = []
    for pad in (4, 8, 16):
        fr, sp = spaces(grid, L, pad)
        A, B = spec(fr, a), spec(fr, b)
        out.append((core.normalized_distance_sq(sp, A, B), core.mismatch_opt(sp, A, B, 5.0, True)))
    for m, r in out[1:]:
        assert m == pytest.approx(out[0][0], rel=1e-12)
        assert r["M"] == pytest.approx(out[0][1]["M"], rel=1e-6, abs=1e-14)
        assert r["tau"] == pytest.approx(out[0][1]["tau"], abs=1e-6)


def test_parabolic_peak_interpolation_is_a_coarser_variant(grid):
    fr, sp = spaces(grid, L)
    a = packet(grid, 320, 15, 0.42)
    b = packet(grid, 321.234, 15, 0.42)
    A, B = spec(fr, a), spec(fr, b)
    rb = core.mismatch_opt(sp, A, B, 5.0, True, "brent")
    rp = core.mismatch_opt(sp, A, B, 5.0, True, "parabolic")
    assert rb["M"] <= rp["M"] + 1e-15
    assert rp["tau"] == pytest.approx(rb["tau"], abs=0.5 * C.DT)


def test_tukey_gate_ramps_lie_inside_the_window():
    g = core.gate(1001, 5.0, 0.07)
    assert g[0] == 0.0 and g[-1] == 0.0 and np.all(g[100:-100] == 1.0)
    ramp = int(np.flatnonzero(g == 1.0)[0])
    assert ramp * 0.07 == pytest.approx(5.0, abs=0.1)
    assert np.all(core.gate(50, 0.0, 0.07) == 1.0)
