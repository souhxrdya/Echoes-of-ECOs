"""The unknown-mass fit (METHOD.md sec. 5) on synthetic signals whose answer is known.

Each case checks the objective at the truth and the optimizer's recovery.  Tolerances are derived per case, never
fixed at an observed value:
* the objective at the truth: the spline leaves a mismatch quadratic in its error, which scales as h^4, so the fit
  through every second sample leaves about 256 times more; that value over 16 bounds it (conservative);
* the location: the optimizer's stopping error |H^-1 g| at the fitted point (doubled), a roundoff floor
  sqrt(2 * 64 eps / lambda_min) (an error of 64 eps in M), and the spline's own effect on the location measured by
  sampling refinement (every second sample moves it about 15 times as far);
* features carried by the location: a dilation error d ln(mu) moves a feature at time t by t d ln(mu), a phase by
  w t d ln(mu) + w d tau;
* a narrow-band packet's phase and amplitude: its analytic-signal leakage exp(-(w0 sigma)^2 / 2).
"""
from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

from eco_distinguish import conventions as C
from eco_distinguish import core
from eco_distinguish import massfit as mf

T = np.arange(C.N_SAMPLES) * C.DT
P = mf.MASS_PRODUCTION
EPS = np.finfo(float).eps
T_END = P.window[1]


def two_tones(x, phase=0.0):
    """The reviewer's signal: two damped tones, large at both window edges."""
    return np.exp(-x / 400.0) * (np.cos(0.4 * x + phase) + 0.7 * np.cos(0.61 * x + phase))


def damped(u, w=0.4, decay=400.0, t0=0.0, phase=0.0):
    return np.exp(-(u - t0) / decay) * np.cos(w * (u - t0) - phase)


W0, SIG, TC = 0.4, 15.0, 295.0
LEAK = math.exp(-(W0 * SIG) ** 2 / 2.0)


def packet(u, phase=0.0, sig=SIG, w=W0, tc=TC):
    """A narrow-band packet well inside Lu (at the window's ends it is below exp(-24))."""
    return np.exp(-(u - tc) ** 2 / (2.0 * sig ** 2)) * np.cos(w * (u - tc) - phase)


def floor_at(a, b, mu, tau, ms=P) -> float:
    """The spline's mismatch at an exact truth, bounded by sampling refinement."""
    return mf.Objective(a, b, T, replace(ms, stride=2)).point(mu, tau)["M"] / 16.0 + 64 * EPS


def loc_tol(a, b, best, ms=P) -> float:
    """Allowed max-norm distance (production grid steps) of the fitted location from the truth."""
    obj = mf.Objective(a, b, T, ms)
    z = np.array([math.log(best["mu"]) / mf.HX, best["tau"] / mf.HY])
    H = obj.hessian(best["mu"], best["tau"])
    lam = np.linalg.eigvalsh(H)
    assert lam[0] > 0.0, "the truth must be an identified minimum here"
    stop = 2.0 * float(np.max(np.abs(np.linalg.solve(H, obj.fun_grad(z)[1]))))
    rnd = math.sqrt(2.0 * 64 * EPS / lam[0])
    b2 = mf.fit(a, b, T, replace(ms, stride=2))["basins"][0]
    return stop + rnd + mf.scaled_distance(b2, best) / 15.0


def assert_recovered(a, b, mu0, tau0, phi0=0.0, w_max=0.61, ms=P):
    f = mf.fit(a, b, T, ms)
    best = f["basins"][0]
    tol = loc_tol(a, b, best, ms)
    assert abs(math.log(best["mu"] / mu0)) <= tol * mf.HX
    assert abs(best["tau"] - tau0) <= tol * mf.HY
    dphi = (best["phi"] - phi0 + math.pi) % (2 * math.pi) - math.pi
    assert abs(dphi) <= w_max * (tol * mf.HY + T_END * tol * mf.HX) + 1e-9
    truth = mf.Objective(a, b, T, ms).point(mu0, tau0)["M"]
    assert truth <= floor_at(a, b, mu0, tau0, ms)
    assert best["M"] <= truth + 64 * EPS                    # never worse than the truth
    assert best["M"] <= f["mu1"][0]["M"] + 64 * EPS          # never worse than mu = 1
    return f, best


# ------------------------------------------------------------------------------------------------ the phase
def _frame_overlap(A, B, nf, phi):
    """<A, R_phi B> in an odd zero frame of length nf: positive DFT bins times exp(-i phi), negative ones times
    exp(+i phi), the zero-frequency bin unrotated (the withdrawn frame convention), by plain FFTs."""
    buf = np.zeros(nf)
    buf[:B.size] = B
    X = np.fft.fft(buf)
    k = np.fft.fftfreq(nf)
    rot = np.where(k > 0, np.exp(-1j * phi), np.where(k < 0, np.exp(1j * phi), 1.0))
    y = np.fft.ifft(X * rot).real
    return float(A @ y[:A.size])


def _frame_max(A, B, nf):
    from scipy.optimize import minimize_scalar
    grid = np.linspace(-math.pi, math.pi, 721)
    vals = [_frame_overlap(A, B, nf, g) for g in grid]
    j = int(np.argmax(vals))
    r = minimize_scalar(lambda g: -_frame_overlap(A, B, nf, g), bounds=(grid[j] - 0.01, grid[j] + 0.01),
                        method="bounded", options={"xatol": 1e-12})
    return 1.0 - (-r.fun) / (np.linalg.norm(A) * np.linalg.norm(B)), float(r.x)


def test_the_phase_is_the_zero_extension_limit_of_explicit_frame_rotations():
    """The mismatch and the phase of explicit rotations in frames of growing length converge to the production
    values (the zero-extension limit) as O(1 / N_f): a frame's zero-frequency bin and its wrap are its only
    differences."""
    obj = mf.Objective(two_tones(T) + 0.3, damped(T, w=0.43, decay=250.0, phase=0.3) - 0.2, T)
    A, B = obj.A, obj.segment(1.0, 0.0)
    pt = obj.point(1.0, 0.0)
    n = A.size
    errs, dphis = [], []
    for factor in (8, 32, 128):
        nf = factor * n + 1
        M, phi = _frame_max(A, B, nf)
        errs.append(abs(M - pt["M"]))
        dphis.append(abs((phi - pt["phi"] + math.pi) % (2 * math.pi) - math.pi))
    # O(1/N_f): each fourfold frame divides the difference by about 4; at least by 2
    assert errs[1] <= errs[0] / 2.0 and errs[2] <= errs[1] / 2.0
    assert dphis[2] <= dphis[0] / 4.0 + 1e-9


def test_the_rotation_moves_a_carrier_by_minus_phi_and_the_quadrature_is_orthogonal():
    """R_phi cos(w t) = cos(w t - phi) away from the segment's edges (the edge effect of the ideal transformer decays
    as 1 / (K |sin(w dt)|) at K samples from an edge), <A, H A> = 0 to roundoff, and the in-window share of H A is
    below one."""
    w, phi = 0.4, 1.0
    x = np.cos(w * T[:4001])
    y = mf.rotate(x, phi, 0)
    k = np.arange(1500, 2501)
    K = 1500
    assert np.max(np.abs(y[k] - np.cos(w * T[k] - phi))) <= 4.0 / (math.pi * K * abs(math.sin(w * C.DT)))
    obj = mf.Objective(two_tones(T) + 0.3, two_tones(T), T)
    assert abs(float(obj.A @ obj.Ah)) <= obj.A.size * EPS * float(obj.A @ obj.A) * 8
    assert 0.0 <= obj.ell < 1.0


# ------------------------------------------------------------------------------------------------ the counterexample
def _independent_M(mu, tau):
    """The pre-cut statistic at a fixed (mu, tau) from the analytic b, without the production code: b read on a's
    clock on the window's samples, the quadrature by a direct sum of the ideal transformer, plain norms."""
    idx = np.flatnonzero((T > 190.0) & (T <= 398.9))
    tw = T[idx]
    A = two_tones(tw)
    B = two_tones(1.08 * (tw - tau) / mu - 2.3)
    n = A.size
    kk = np.arange(-(n - 1), n)
    h = np.where(kk % 2 != 0, 2.0 / (np.pi * np.where(kk == 0, 1, kk)), 0.0)
    HA = np.array([np.dot(h[n - 1 + i - np.arange(n)], A) for i in range(n)])
    return 1.0 - math.hypot(A @ B, HA @ B) / (np.linalg.norm(A) * np.linalg.norm(B))


def test_the_reviewers_counterexample_is_recovered_with_the_delay_before_the_cut():
    """a = f(t), b = f(1.08 t - 2.3): b((t + 2.3) / 1.08) = a(t) on the whole window, edges included.  Truth mu = 1.08,
    tau = -2.3 M, phi = 0.  The independent evaluation vanishes there to roundoff; the production objective to the
    spline's error; the fit recovers it."""
    a, b = two_tones(T), two_tones(1.08 * T - 2.3)
    assert _independent_M(1.08, -2.3) <= 2984 * 64 * EPS
    assert _independent_M(1.07807, -1.603) > 1e3 * floor_at(a, b, 1.08, -2.3)      # the withdrawn optimum
    f, best = assert_recovered(a, b, 1.08, -2.3)
    assert best["boundary_mu"] == 0.0 and best["boundary_tau"] == 0.0


# ------------------------------------------------------------------------------------------------ known changes
@pytest.mark.parametrize("d", [3.1, -4.2])
def test_pure_delays_of_both_signs(d):
    """b(t) = a(t - d): b is delayed by d, so the truth is tau = -d (positive tau delays b) at mu = 1."""
    a = two_tones(T)
    b = two_tones(T - d)
    assert_recovered(a, b, 1.0, -d)


def test_a_delay_of_whole_samples_reads_the_records_own_samples():
    a = two_tones(T)
    b = two_tones(T - 35 * C.DT)
    obj = mf.Objective(a, b, T)
    assert obj.point(1.0, -35 * C.DT)["M"] <= obj.idx.size * EPS ** 2 * 64


@pytest.mark.parametrize("mu0,tau0,c", [(0.86, 1.3, 2.5), (1.0, -2.7, 0.4), (1.17, 4.1, 1.0)])
def test_mass_ratios_below_at_and_above_one_with_delay_and_amplitude(mu0, tau0, c):
    """b(s) = c f(mu0 s + tau0) reads as c a(t) at (mu0, tau0): A* = 1 / c."""
    a = two_tones(T)
    b = c * two_tones(mu0 * T + tau0)
    f, best = assert_recovered(a, b, mu0, tau0)
    assert abs(best["A"] * c - 1.0) <= math.sqrt(best["M"] * 2.0) + 1e-9


def test_identity_and_amplitude_scaling():
    a = two_tones(T) + 0.3 * packet(T)
    obj = mf.Objective(a, a, T)
    assert np.array_equal(obj.segment(1.0, 0.0), obj.A)          # mu = 1, tau = 0 reads the record's own samples
    assert obj.point(1.0, 0.0)["M"] <= obj.idx.size * EPS ** 2 * 64
    o3 = mf.Objective(a, 3.7 * a, T)
    for mu, tau in ((0.9, 1.1), (1.13, -3.3)):
        assert abs(o3.point(mu, tau)["M"] - obj.point(mu, tau)["M"]) <= 64 * EPS
        assert o3.point(mu, tau)["A"] == pytest.approx(obj.point(mu, tau)["A"] / 3.7, rel=64 * EPS)


def test_significant_edges_and_a_nonzero_mean():
    """A constant offset is part of the signal (no zero-frequency bin, no special treatment): a = f + 0.8,
    b(s) = f(1.08 s - 2.3) + 0.8 is matched exactly at (1.08, -2.3)."""
    a = two_tones(T) + 0.8
    b = two_tones(1.08 * T - 2.3) + 0.8
    assert_recovered(a, b, 1.08, -2.3)


@pytest.mark.parametrize("phi0,c", [(0.9, 1.7), (-2.4, 0.6)])
def test_phase_and_amplitude_of_a_narrow_band_packet(phi0, c):
    """b(s) = c packet(mu0 s + tau0) with its carrier phase moved by phi0: R_phi undoes it at phi = -phi0 up to the
    packet's analytic-signal leakage; A* = 1 / c."""
    mu0, tau0 = 1.06, -1.9
    a = packet(T)
    b = c * packet(mu0 * T + tau0, phase=phi0)
    f = mf.fit(a, b, T)
    best = f["basins"][0]
    tol = loc_tol(a, b, best)
    assert abs(math.log(best["mu"] / mu0)) <= tol * mf.HX
    assert abs(best["tau"] - tau0) <= tol * mf.HY
    dphi = (best["phi"] + phi0 + math.pi) % (2 * math.pi) - math.pi
    assert abs(dphi) <= W0 * (tol * mf.HY + TC * tol * mf.HX) + 4.0 * LEAK
    assert abs(best["A"] * c - 1.0) <= 4.0 * LEAK + (W0 * tol * mf.HY) ** 2 + 1e-9
    assert mf.Objective(a, b, T).point(mu0, tau0)["M"] <= floor_at(a, b, mu0, tau0) + 4.0 * LEAK ** 2


# ------------------------------------------------------------------------------------------------ the objective
def test_the_analytic_gradient_agrees_with_central_differences():
    obj = mf.Objective(two_tones(T) + 0.2, damped(T, w=0.43, decay=250.0, phase=0.3), T)
    for z in ([10.3, -20.5], [-40.0, 33.3], [0.0, 0.0]):
        z = np.array(z)
        g = obj.fun_grad(z)[1]
        for i in range(2):
            h = 1e-4
            e = np.zeros(2)
            e[i] = h
            fd = (obj.fun_grad(z + e)[0] - obj.fun_grad(z - e)[0]) / (2 * h)
            # central differences: O(h^2) truncation plus roundoff 64 eps / h
            assert abs(fd - g[i]) <= 1e-6 * abs(g[i]) + 64 * EPS / h + 1e-12


def test_the_grid_row_equals_point_evaluation():
    obj = mf.Objective(two_tones(T), damped(T, w=0.43, decay=250.0, phase=0.3), T)
    nodes = obj.tau_nodes()
    for mu in (0.8, 1.0, 1.137):
        row = obj.row(mu, nodes)
        direct = np.array([obj.point(mu, x)["M"] for x in nodes.tau])
        assert np.max(np.abs(row - direct)) <= 1e-12
    assert nodes.tau[0] == -P.tau_max and nodes.tau[-1] == P.tau_max
    assert obj.mu_nodes()[P.n_mu // 2] == 1.0


def test_a_refinement_never_returns_a_point_above_its_start_and_is_stationary():
    obj = mf.Objective(two_tones(T), two_tones(1.08 * T - 2.3), T)
    for start in ((1.0, 0.0), (0.85, 4.9), (1.2, -5.0)):
        r = obj.refine(*start)
        assert r["M"] <= obj.point(*start)["M"]
        assert r["converged"] and r["pgrad"] <= C.MASS_FIT["g_accept"]


def test_the_polish_reaches_the_stationary_point_of_a_flat_valley_from_displaced_starts():
    """One dominant damped tone and a weak second one: M is a long, flat valley in (ln mu, tau), as near the QH-BH
    minima.  The line search stops where M's roundoff hides the slope, at a point that depends on its start.  The
    polish (Newton steps on the analytic gradient) reaches the same stationary point from every start, far closer
    together than the line search alone, and recovers the exact truth within the spline's own error."""
    mu0, tau0 = 1.0003, 0.4

    def sig(u):
        return damped(u, decay=40.0) + 1e-3 * damped(u, w=0.61, decay=150.0)

    a, b = sig(T), sig(mu0 * T + tau0)
    starts = [(mu0 * math.exp(dx * mf.HX), tau0 + dy * mf.HY) for dx in (-0.4, 0.0, 0.4) for dy in (-0.6, 0.0, 0.6)]
    obj = mf.Objective(a, b, T)
    lam = np.linalg.eigvalsh(obj.hessian(mu0, tau0))
    assert 0.0 < lam[0] < 1e-2 * lam[1]                        # a valley, not a round minimum
    polished = [obj.refine(*s) for s in starts]
    raw = mf.Objective(a, b, T)
    raw.polish = lambda pt, *args, **kw: pt                    # the line search alone
    unpolished = [raw.refine(*s) for s in starts]

    def spread(pts, k):
        return max(q[k] for q in pts) - min(q[k] for q in pts)

    assert all(q["converged"] for q in polished + unpolished)
    assert spread(polished, "tau") <= 1e-12 and spread(polished, "mu") <= 1e-14
    assert spread(unpolished, "tau") > 100.0 * spread(polished, "tau")
    best = polished[0]
    assert best["M"] <= min(q["M"] for q in unpolished) + C.MASS_FIT["polish_rise"]
    tol = loc_tol(a, b, best)
    assert abs(best["tau"] - tau0) <= tol * mf.HY and abs(math.log(best["mu"] / mu0)) <= tol * mf.HX


# ------------------------------------------------------------------------------------------------ support
def test_the_window_end_is_derived_from_the_support():
    """At mu = 0.8 and tau = -5 M the window end t2 reads b at (t2 + 5) / 0.8, which must lie at least 15 M before
    the record's last sample: t2 <= 0.8 (519.89 - 15) - 5 = 398.912 M."""
    cap = mf.window_cap(T, P.mu_lo, P.tau_max)
    assert cap == pytest.approx(0.8 * (T[-1] - 15.0) - 5.0, abs=1e-12)
    assert P.window[1] <= cap and T[core.window_indices(T, P.window)][-1] == pytest.approx(398.86)
    tab = mf.support_table(T, float(T[-1]), mf.mass_variants())
    assert all(v["supported"] for v in tab["settings"].values())
    a = two_tones(T)
    with pytest.raises(core.SupportError):                            # the earlier [190, 400] M
        mf.Objective(a, a, T, replace(P, window=(190.0, 400.0, True)))
    with pytest.raises(core.SupportError):                            # |tau| <= 20 M needs its shorter window
        mf.Objective(a, a, T, replace(P, tau_max=20.0))
    mf.Objective(a, a, T, replace(P, tau_max=20.0, window=C.MASS_SHIFT_WINDOWS[20.0]))


def test_invalid_samples_end_the_support_and_are_never_filled():
    a = two_tones(T)
    b = two_tones(0.9 * T)
    mf.Objective(a, b, T)
    short = b.copy()
    short[-1] = np.nan                                                # the production window needs every sample
    with pytest.raises(core.SupportError):
        mf.Objective(a, short, T)
    hole = b.copy()
    hole[int(300.0 / C.DT)] = np.nan                                  # a hole ends the leading finite run
    with pytest.raises(core.SupportError):
        mf.Objective(a, hole, T)
    a_out = a.copy()
    a_out[: int(150.0 / C.DT)] = np.nan                               # the reference is read on its window only
    a_out[int(450.0 / C.DT):] = np.nan
    mf.Objective(a_out, b, T)
    a_in = a.copy()
    a_in[int(250.0 / C.DT)] = np.nan
    with pytest.raises(core.SupportError):
        mf.Objective(a_in, b, T)


# ------------------------------------------------------------------------------------------------ the pivot
@pytest.mark.parametrize("p", [100.0, C.MASS_PROMPT_PIVOT, 295.0])
def test_a_pivot_is_a_reparameterization_of_the_delay(p):
    """b(p + (t - p - tau_p) / mu) = b((t - tau_0) / mu) with tau_0 = tau_p + p (1 - mu): the same evaluation times up
    to the rounding of the time arithmetic, hence the same objective."""
    a = two_tones(T)
    b = damped(T, w=0.43, decay=250.0, phase=0.3) + 0.5 * packet(T)
    o_p = mf.Objective(a, b, T, replace(P, pivot=p, tau_max=0.0))
    o_0 = mf.Objective(a, b, T)
    n = 0
    for mu, tau_p in ((0.86, 1.2), (1.09, -0.7), (1.0, 2.0), (0.97, 0.5)):
        tau_0 = tau_p + p * (1.0 - mu)
        if abs(tau_0) > P.tau_max:
            continue
        n += 1
        assert np.max(np.abs(o_p.times(mu, tau_p) - o_0.times(mu, tau_0))) <= 8 * EPS * 600.0
        assert abs(o_p.point(mu, tau_p)["M"] - o_0.point(mu, tau_0)["M"]) <= 1e-12
    assert n >= 1


def test_the_prompt_clock_is_a_changed_timing_assumption():
    """Bounding the delay at the prompt peak instead of the source time changes the domain: a truth inside one
    domain can lie outside the other, and the fit that cannot reach it stops at its delay bound above it."""
    p = C.MASS_PROMPT_PIVOT
    prompt = mf.mass_variants()["prompt_clock"]
    a = two_tones(T)
    mu0 = 0.9
    # truth (0.9, -1 M) at the source time is tau_p = -1 - p (1 - mu0) = -16.1 M at the prompt: outside its bound
    b = two_tones(mu0 * T - 1.0)
    prod = mf.fit(a, b, T)["basins"][0]
    alt = mf.fit(a, b, T, prompt)["basins"][0]
    tol = loc_tol(a, b, prod)
    assert abs(math.log(prod["mu"] / mu0)) <= tol * mf.HX and abs(prod["tau"] + 1.0) <= tol * mf.HY
    assert alt["boundary_tau"] == 1.0 and alt["M"] > prod["M"] + floor_at(a, b, mu0, -1.0)
    # the converse: tau_p = 2 M at the prompt is tau_0 = 2 + p (1 - mu0) = 17.1 M at the source time
    tau0 = 2.0 + p * (1.0 - mu0)
    b2 = two_tones(mu0 * T + tau0)
    prod2 = mf.fit(a, b2, T)["basins"][0]
    alt2 = mf.fit(a, b2, T, prompt)["basins"][0]
    assert prod2["boundary_tau"] == 1.0
    tol2 = loc_tol(a, b2, alt2, prompt)
    assert alt2["boundary_tau"] == 0.0 and alt2["M"] < prod2["M"]
    assert abs(math.log(alt2["mu"] / mu0)) <= tol2 * mf.HX and abs(alt2["tau"] - 2.0) <= tol2 * mf.HY


# ------------------------------------------------------------------------------------------------ minima
W1, W2, OMEGA, DEC = 0.40, 0.46, 0.42, 1000.0
MU1, MU2 = OMEGA / W1, OMEGA / W2


def two_modes(eps):
    """a has two modes of weights 1 and 1 + eps; b one mode that matches the first at mu = 1.05 and the second at
    mu = 0.913 (b read on a's clock has frequency OMEGA / mu)."""
    a = damped(T, w=W1, decay=DEC) + (1.0 + eps) * damped(T, w=W2, decay=DEC)
    b = damped(T, w=OMEGA, decay=DEC / MU1)
    return a, b


def _near(basins, mu):
    return min(basins, key=lambda m: abs(math.log(m["mu"] / mu)))


def _lowest_near(basins, mu):
    """The lowest minimum within 1 % of mu (the other mode's overlap moves each minimum by a fraction of a percent)."""
    return min((m for m in basins if abs(math.log(m["mu"] / mu)) < 0.01), key=lambda m: m["M"])


def test_competing_minima_are_all_found_and_a_near_tie_stays_two_basins():
    """Equal weights: b matches either of a's modes, at 1.05 or at 0.913.  Both are found; their depths nearly tie
    (only b's decay mismatch at the second separates them), and the barrier between them is far larger than the tie:
    an ambiguous winner, not one flat basin."""
    a, b = two_modes(0.0)
    f = mf.fit(a, b, T)
    m1, m2 = _lowest_near(f["basins"], MU1), _lowest_near(f["basins"], MU2)
    assert mf.scaled_distance(m1, m2) > 10.0
    assert mf.barrier(f["obj"], m1, m2) > 10.0 * abs(m1["M"] - m2["M"])


def test_label_tracking_through_a_branch_switch():
    """The weights decide which minimum is lowest.  Labels fixed at eps = -0.03 (the first mode deeper) and tracked at
    eps = +0.015 (the second deeper; the switch lies near eps = -0.007) keep both labels MATCHED, find the second below
    label 0 (negative margin and gap), and the stability rule reads SWITCHES."""
    a, b = two_modes(-0.03)
    f = mf.fit(a, b, T)
    labels = mf.nominal_labels(f)
    assert abs(math.log(labels[0]["mu"] / MU1)) < 0.01
    k2 = min((k for k in range(1, len(labels)) if abs(math.log(labels[k]["mu"] / MU2)) < 0.01),
             key=lambda k: labels[k]["M"])
    a2, _ = two_modes(+0.015)
    r = mf.track(a2, b, T, labels)
    assert r["tracking"]["states"][0] == "MATCHED" and r["tracking"]["states"][k2] == "MATCHED"
    assert r[f"w:Lu:gap_{k2}"] < 0.0 and r["w:Lu:margin"] < 0.0
    assert r["w:Lu:M_fit"] < r["w:Lu:M_win"]
    st, _ = mf.stability_state(len(labels), {"MATCHED": 1}, r["w:Lu:margin"], "test", {"dec": "RESOLVED"})
    assert st == "SWITCHES"
    # and without the switch the same rule needs a resolved margin
    assert mf.stability_state(len(labels), {"MATCHED": 1}, 0.01, None, {"dec": "UNRESOLVED"})[0] == "UNDECIDED"
    assert mf.stability_state(len(labels), {"MATCHED": 1, "MOVED": 1}, 0.01, None, {"dec": "RESOLVED"})[0] == \
        "UNDECIDED"
    assert mf.stability_state(1, {"MATCHED": 1}, None, None, None)[0] == "SINGLE"


def test_one_tone_pins_the_delay_only_through_the_gates_edge_terms():
    """For one tone a delay is a phase on the infinite line, so on the window only the edge terms of the rotated
    hard-edged segment can pin it: along tau, M stays below their first-order bound |H B_W - B~_W| / |B_W| (B~ the
    exact quadrature).  Two tones of different frequencies cannot be re-phased by one rotation: their beat pins the
    delay, and M grows far beyond the single tone's along the same range.  A single-mode alignment therefore reports
    a delay set by the gate, not one carried by the signal."""
    mu0, w = 1.07, 0.4
    a, b = np.cos(w * T), np.cos(w * mu0 * T)
    obj = mf.Objective(a, b, T)
    taus = np.linspace(-P.tau_max, P.tau_max, 41)
    one = [obj.point(mu0, x)["M"] for x in taus]
    bound = max(np.linalg.norm(mf.quadrature(obj.segment(mu0, x)) - np.sin(w * (obj.tw - x)))
                / np.linalg.norm(obj.segment(mu0, x)) for x in taus)
    assert max(one) <= bound
    o2 = mf.Objective(two_tones(T), two_tones(mu0 * T), T)
    assert min(o2.point(mu0, x)["M"] for x in (-P.tau_max, P.tau_max)) > 10.0 * max(one)


def test_a_flat_valley_is_not_identified_and_its_competitors_are_flat():
    """A pure damped exponential: a delay only rescales its amplitude, which the normalized statistic ignores, so M
    vanishes (to rounding) along the whole delay range at mu = 1.  Every minimum the search finds lies on that valley
    with no barrier to the winner (FLAT), and the location is not identified."""
    a = np.exp(-T / 120.0)
    f = mf.fit(a, a.copy(), T)
    best = f["basins"][0]
    assert len(f["basins"]) > 1 and all(abs(math.log(m["mu"])) <= 1e-9 for m in f["basins"])
    assert max(m["tau"] for m in f["basins"]) - min(m["tau"] for m in f["basins"]) > P.tau_max
    assert all(mf.barrier(f["obj"], best, m) <= C.MASS_FIT["eps_M"] for m in f["basins"][1:])
    for delta in (1e-12, 1e-9, 1e-6):
        assert mf.identifiability(f["obj"], best, delta)["identified"] is False


def test_merging_reads_the_states_before_any_merge():
    """Three competitors on one point all merge, whatever the order of the pairs (METHOD.md sec. 5)."""
    a, b = two_modes(0.0)
    f = mf.fit(a, b, T)
    labels = mf.nominal_labels(f)
    k = next(i for i in range(1, len(labels)) if not labels[i]["boundary_tau"])
    tripled = labels[:k + 1] + [dict(labels[k], label=len(labels)), dict(labels[k], label=len(labels) + 1)]
    r = mf.track(a, b, T, tripled)
    st = r["tracking"]["states"]
    assert st[0] == "MATCHED" and st[k] == st[-1] == st[-2] == "MERGED"


def test_a_minimum_outside_the_domain_is_flagged_at_its_bound():
    a = two_tones(T)
    f = mf.fit(a, two_tones(1.3 * T), T)                            # the best mass ratio 1.3 lies outside
    assert f["basins"][0]["boundary_mu"] == 1.0 and f["basins"][0]["mu"] == pytest.approx(P.mu_hi, rel=1e-12)
    g = mf.fit(a, two_tones(T - 7.0), T)                            # the best delay -7 M lies outside
    assert g["basins"][0]["boundary_tau"] == 1.0 and g["basins"][0]["tau"] == pytest.approx(-P.tau_max, abs=1e-12)


# ------------------------------------------------------------------------------------------------ the dilation
def _cut_then_dilate(a, b, t, mu):
    """The first withdrawn definition: cut and gate L first, dilate the gated segment about the window start."""
    from scipy.interpolate import CubicSpline
    bounds = C.WINDOWS["L"]
    fr = core.make_frame(t, bounds, extra=int(math.ceil(0.25 * core.window_indices(t, bounds).size)) + 4)
    sp = core.white_space(fr)
    seg = core.segment(fr, b, 0.0)
    ts = np.arange(seg.size) * fr.dt
    tq = np.arange(int(math.floor((seg.size - 1) * mu + 1e-9)) + 1) * fr.dt / mu
    tq = tq[tq <= ts[-1] + 1e-12]
    dil = CubicSpline(ts, seg)(np.minimum(tq, ts[-1]))
    return core.mismatch_opt(sp, core.spectrum(fr, core.segment(fr, a, 0.0)), core.spectrum(fr, dil), 5.0, True,
                             "brent")["M"]


def test_the_earlier_cut_then_dilate_pair():
    """a(t) = d(t - 190), b(t) = d(1.15 (t - 190)): read on a's clock about 190 M, b matches a on the whole window.
    Cutting and gating first and then dilating the gated segment leaves the dilated segment's excess beyond the window
    end as a 0.027 mismatch: 1 - sqrt(1 - s), s = 0.0534 its share of the norm^2."""
    mu0, t0 = 1.15, 190.0
    a = damped(T, t0=t0)
    b = np.exp(-mu0 * (T - t0) / 400.0) * np.cos(0.4 * mu0 * (T - t0))
    ms = replace(P, pivot=t0)
    assert mf.Objective(a, b, T, ms).point(mu0, 0.0)["M"] <= floor_at(a, b, mu0, 0.0, ms)
    assert _cut_then_dilate(a, b, T, mu0) == pytest.approx(0.02707, abs=5e-4)


@pytest.mark.parametrize("mu0", [0.84, 0.93, 1.0, 1.07, 1.2])
def test_an_exactly_rescaled_record_reads_as_the_reference(mu0):
    """b(u) = a(mu0 u): read on a's clock about the source time, b(t / mu0) = a(t) on the whole window."""
    a = two_tones(T)
    b = two_tones(mu0 * T)
    assert mf.Objective(a, b, T).point(mu0, 0.0)["M"] <= floor_at(a, b, mu0, 0.0)


def test_rescaled_window_peak_is_the_stage3_peak_at_mu_1_and_refuses_unsupported_windows():
    x = damped(T, w=0.5) * (T > 150.0)
    for w in ("PR", "L"):
        lo, hi, closed = C.WINDOWS[w]
        m = (T >= lo) & ((T <= hi) if closed else (T < hi))
        assert core.rescaled_window_peak(x, T, C.WINDOWS[w], 1.0) == float(np.max(np.abs(x[m])))
    mu = 1.0472
    m = (T >= 190.0 / mu) & (T <= 500.0 / mu)
    assert core.rescaled_window_peak(x, T, C.WINDOWS["L"], mu) == float(np.max(np.abs(x[m])))
    with pytest.raises(core.SupportError):
        core.rescaled_window_peak(x, T, C.WINDOWS["L"], 0.98)


@pytest.mark.parametrize("order,expected", [(3, 4.0), (5, 6.0)])
def test_spline_error_converges_at_its_order_under_sampling_refinement(order, expected):
    w = 1.0
    x = damped(T, w=w)
    tw = T[(T >= 190.0) & (T <= 398.9)]
    mu = 1.17
    exact = damped(tw / mu, w=w)
    e1 = np.max(np.abs(core.Rescaled(x, T, order, 1)(tw, mu) - exact))
    e2 = np.max(np.abs(core.Rescaled(x, T, order, 2)(tw, mu) - exact))
    assert abs(math.log2(e2 / e1) - expected) <= 0.5
