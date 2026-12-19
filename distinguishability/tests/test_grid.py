"""The comparison-grid study of the unknown-mass fit (METHOD.md sec. 5, 'Comparison grid').

The production comparison nodes are the window's samples t_k = k h, the midpoints of cells of width h on the fixed
edges [t_first - h/2, t_last + h/2].  Level r compares at the midpoints of r equal sub-cells of every cell, with both
members read from their native records.  These tests check the geometry, the accelerated rows against direct sums
that share none of the row's code, exact recovery and convergence on signals whose answer is known, and the rules
that grade the levels and carry their term into the records.  Tolerances are roundoff scales or derived per case.
"""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.signal import fftconvolve

from eco_distinguish import conventions as C
from eco_distinguish import core
from eco_distinguish import massfit as mf

T = np.arange(C.N_SAMPLES) * C.DT
P = mf.MASS_PRODUCTION
H = C.DT
DT_NATIVE = H / 2.0                                   # the stage-3 native fine spacing of WH, BS, QH and BH runs
TN = np.arange(int(round(520.0 / DT_NATIVE)) + 1) * DT_NATIVE


def two_tones(x):
    return np.exp(-x / 400.0) * (np.cos(0.4 * x) + 0.7 * np.cos(0.61 * x + 0.3))


def other(x):
    return np.exp(-x / 250.0) * (np.cos(0.43 * x + 1.0) + 0.4 * np.cos(0.7 * x))


def native(fn):
    """A native record on the 0.035 M grid, read through core.NativeSum (the production reader)."""
    return core.NativeSum([(TN, fn(TN), 1.0)])


# ------------------------------------------------------------------------------------------------ geometry
@pytest.mark.parametrize("r", mf.GRID_LEVELS)
def test_the_levels_are_midpoints_of_the_same_fixed_cells(r):
    """n r nodes at left + (j + 1/2) h / r, left = t_first - h/2: the same outer edges at every level, the first and
    last nodes h / (2 r) inside them, and level 1 is the production nodes bit for bit."""
    a = native(two_tones)
    obj = mf.Objective.on_cells(a, a, T, r)
    idx = core.window_indices(T, P.window)
    left, right = T[idx[0]] - H / 2.0, T[idx[-1]] + H / 2.0
    assert obj.tw.size == idx.size * r and obj.dt == H / r
    assert obj.tw == pytest.approx(left + (np.arange(obj.tw.size) + 0.5) * H / r, rel=0, abs=1e-11)
    assert obj.tw[0] - left == pytest.approx(H / (2 * r), abs=1e-11)
    assert right - obj.tw[-1] == pytest.approx(H / (2 * r), abs=1e-11)
    assert np.mean(obj.tw) == pytest.approx(0.5 * (left + right), abs=1e-9)
    assert obj.search_dt == H and obj.off in (0.0, 0.5)
    if r == 1:
        assert np.array_equal(obj.tw, T[idx])
    # the production window's fixed edges
    assert (left, right) == pytest.approx((190.015, 398.895), abs=1e-9)


def test_a_level_refuses_a_domain_its_native_record_cannot_support():
    """The native record must cover every trial of the domain, 15 M short of its last sample (never extrapolated)."""
    short = core.NativeSum([(TN[TN <= 400.0], two_tones(TN[TN <= 400.0]), 1.0)])
    with pytest.raises(core.SupportError):
        mf.Objective.on_cells(native(two_tones), short, T, 2)
    with pytest.raises(core.SupportError):
        short.f(np.array([390.0]))


def test_level_one_reads_the_production_samples_where_the_native_grid_contains_them():
    """At level 1 the nodes are native samples of a 0.035 M record, so the reference is its samples exactly."""
    a = native(two_tones)
    obj = mf.Objective.on_cells(a, a, T, 1)
    assert np.array_equal(obj.A, two_tones(obj.tw))


# ------------------------------------------------------------------------------------------------ the rows
def _direct(a, b, tw, mu, tau, p=P.pivot):
    """M from first principles: the zero-extended discrete Hilbert phase by FFT convolution, plain sums."""
    A = a.f(tw)
    B = b.f(p + (tw - p - tau) / mu)
    n = A.size
    Ah = fftconvolve(A, mf.hilbert_kernel(n))[n - 1:2 * n - 1]
    return 1.0 - math.hypot(A @ B, Ah @ B) / (math.sqrt(A @ A) * math.sqrt(B @ B))


@pytest.mark.parametrize("r", mf.GRID_LEVELS)
def test_the_accelerated_rows_equal_direct_sums_on_every_level(r):
    """Every node of the search's rows (the offset lattices of the refined levels included, every residue of the
    decimated correlations) against direct sums of independent code, at the mu edges and inside."""
    a, b = native(two_tones), native(other)
    obj = mf.Objective.on_cells(a, b, T, r)
    nodes = obj.tau_nodes()
    assert nodes.tau[0] == -P.tau_max and nodes.tau[-1] == P.tau_max
    for mu in (P.mu_lo, 0.931, 1.0, 1.0472, P.mu_hi):
        row = obj.row(mu, nodes)
        pts = np.array([obj.point(mu, x)["M"] for x in nodes.tau])
        assert np.max(np.abs(row - pts)) <= 1e-12
        for x in nodes.tau[::23]:
            assert obj.point(mu, x)["M"] == pytest.approx(_direct(a, b, obj.tw, mu, x), abs=1e-12)


# ------------------------------------------------------------------------------------------------ known answers
MU0, TAU0 = 1.07, 1.3


@pytest.mark.parametrize("r", mf.GRID_LEVELS)
def test_an_exact_rescaling_is_recovered_on_every_level(r):
    """b(s) = a(mu0 s + tau0): read on a's clock, b((t - tau0) / mu0) = a(t) at every node of every level.  M at the
    truth is the native spline's floor, and every level's fit returns the truth."""
    a = native(two_tones)
    b = native(lambda s: two_tones(MU0 * s + TAU0))
    obj = mf.Objective.on_cells(a, b, T, r)
    floor = obj.point(MU0, TAU0)["M"]
    assert floor <= 1e-11
    f = mf.fit(None, None, T, obj=obj)
    best = f["basins"][0]
    assert best["M"] <= floor + 1e-12
    assert abs(math.log(best["mu"] / MU0)) <= 1e-6 and abs(best["tau"] - TAU0) <= 1e-4


def test_the_grid_error_of_a_known_mismatch_is_second_order_and_predicts_a_finer_level():
    """At a fixed (mu, tau) the levels h, h/2, h/4 of a smooth pair converge at order 2 (the midpoint rule on fixed
    cells and the discrete quadrature); the h-level error (16/15) |S(h/4) - S(h)| predicts the change to h/8."""
    a, b = native(two_tones), native(other)
    S = {r: mf.Objective.on_cells(a, b, T, r).point(0.97, 0.8)["M"] for r in (1, 2, 4, 8)}
    d1, d2 = S[1] - S[2], S[2] - S[4]
    g = mf.grade_grid([S[1], S[2], S[4]], [d1, d2])
    assert g["state"] == "CONVERGED" and abs(g["p_obs"] - 2.0) <= 0.05
    e_h = (16.0 / 15.0) * abs(S[4] - S[1])
    assert g["e_h"] == pytest.approx(e_h, rel=0.05)
    # S(h) - S(h/8) = (1 - 4^-3) x the h-level error, at order 2
    assert abs(abs(S[1] - S[8]) - (1.0 - 4.0 ** -3) * e_h) <= 0.02 * e_h


def test_paired_changes_are_formed_within_each_level():
    """dM_1 and the margin of a grid level are differences of that level's own values (never of separately
    refined terms), and every label keeps its identity on every level."""
    a, b = native(two_tones), native(other)
    f = mf.fit(None, None, T, obj=mf.Objective.on_cells(a, b, T, 1))
    labels = mf.nominal_labels(f)
    g = mf.grid_study(a, b, T, labels)
    assert sorted(g) == list(mf.GRID_LEVELS)
    for r, rec in g.items():
        assert rec["w:Lu:dM_1"] == rec["w:Lu:M_1"] - rec["w:Lu:M_fit"]
        assert len(rec["tracking"]["states"]) == len(labels)
        assert rec["tracking"]["states"][0] == "MATCHED"
        if len(labels) > 1 and math.isfinite(rec["w:Lu:margin"]):
            assert rec["w:Lu:margin"] >= -C.MASS_FIT["eps_M"]
    rows = mf.grid_rows(g, len(labels))
    assert sorted(rows, key=int) == [str(r) for r in mf.GRID_LEVELS]


# ------------------------------------------------------------------------------------------------ grading rules
def test_the_grading_rules_in_order():
    s = 0.18
    conv = mf.grade_grid([s, s + 4e-6, s + 5e-6], [-4e-6, -1e-6])
    assert conv["state"] == "CONVERGED" and conv["p_obs"] == pytest.approx(2.0)
    assert conv["e_h"] == pytest.approx(16.0 / 15.0 * 5e-6) and conv["u"] == pytest.approx(1.25 * conv["e_h"])
    rnd = mf.grade_grid([s, s, s], [1e-17, -1e-17])
    assert rnd["state"] == "ROUNDOFF" and rnd["u"] == 0.0
    flip = mf.grade_grid([s, s + 2e-6, s + 1e-6], [-2e-6, 1e-6])               # a change of sign
    assert flip["state"] == "NON_ASYMPTOTIC" and flip["u"] == pytest.approx(1.25 * 2e-6)
    slow = mf.grade_grid([s, s + 2e-6, s + 3e-6], [-2e-6, -1e-6])              # order 1: outside 2 +- 0.5
    assert slow["state"] == "NON_ASYMPTOTIC" and slow["p_obs"] == pytest.approx(1.0)
    assert slow["u"] == pytest.approx(1.25 * max(2e-6, 3e-6 / (1 - 0.25)))
    flat = mf.grade_grid([s, s + 1.0e-6, s + 1.0e-6 + 0.8e-6], [-1.0e-6, -0.8e-6])   # order 0.32: bounds nothing
    assert flat["state"] == "UNQUANTIFIED" and flat["u"] is None
    floor = mf.grade_grid([s, s + 4e-9, s + 5e-9], [-4e-9, -1e-9], floor=2e-9)  # inside the optimizer's floor
    assert floor["state"] == "FLOOR" and floor["u"] == pytest.approx(1.25 * 5e-9)
    for bad in ([s, float("nan"), s], [s, None, s]):
        assert mf.grade_grid(bad, [0.0, 0.0])["state"] == "UNQUANTIFIED"


def _nominal(v, **kw):
    out = {"w:Lu:M_fit": v, "w:Lu:boundary_mu": 0.0, "w:Lu:boundary_tau": 0.0}
    out.update(kw)
    return out


def _checks(v):
    return {n: {"w:Lu:M_fit": v} for n in mf.CHECKS}


def test_a_missing_level_leaves_the_term_missing_and_a_bound_is_not_a_value():
    nom = _nominal(0.18)
    lv = lambda vals: {r: {"w:Lu:M_fit": x, "w:Lu:tau": 5.0, "w:Lu:boundary_tau": 1.0} for r, x in
                       zip(mf.GRID_LEVELS, vals)}
    gone = mf.grid_term("w:Lu:M_fit", nom, _checks(0.18), lv([0.18, float("nan"), 0.18]))
    assert gone["state"] == "UNQUANTIFIED" and gone["u"] is None
    assert mf.grid_term("w:Lu:M_fit", nom, _checks(0.18), None)["u"] is None
    held = mf.grid_term("w:Lu:tau", _nominal(0.18, **{"w:Lu:tau": 5.0}),
                        {n: {"w:Lu:tau": 5.0} for n in mf.CHECKS}, lv([0.18, 0.18, 0.18]))
    assert held["state"] == "AT_BOUND" and held["u"] is None
    # the bridge is counted once: only its excess over the interpolation part of u_num enters
    ch = _checks(0.18)
    ch["quintic"]["w:Lu:M_fit"] = 0.18 + 3e-11
    ok = mf.grid_term("w:Lu:M_fit", nom, ch, lv([0.18 - 2e-11, 0.18 + 4e-6 - 2e-11, 0.18 + 5e-6 - 2e-11]))
    assert ok["state"] == "CONVERGED" and ok["bridge"] == pytest.approx(2e-11, rel=1e-3)
    assert ok["bridge_excess"] == 0.0 and ok["u"] == ok["u_ladder"]


def test_the_optimizer_floor_is_the_largest_change_under_the_optimizer_checks():
    """f = max(|S_NM - S|, |S_+ - S|, |S_- - S|): a displaced start that ends elsewhere on a flat minimum sets the
    floor even where Nelder-Mead reproduces the production point.  f enters u_num, and level differences inside it
    are graded FLOOR, not CONVERGED."""
    key, S = "w:Lu:tau", 0.0013707545
    checks = {n: {key: S} for n in mf.CHECKS}
    checks["start_minus"][key] = S + 2e-8
    assert mf.numerical_term(key, {key: S}, checks) == pytest.approx(2e-8, rel=1e-9)
    nom = {key: S, "w:Lu:boundary_mu": 0.0, "w:Lu:boundary_tau": 0.0}
    lv = {r: {key: x, "w:Lu:boundary_tau": 0.0} for r, x in zip(mf.GRID_LEVELS, (S, S - 2e-9, S - 2.5e-9))}
    g = mf.grid_term(key, nom, checks, lv)
    assert g["state"] == "FLOOR" and g["floor"] == pytest.approx(2e-8, rel=1e-9)
    checks["start_minus"][key] = S
    assert mf.grid_term(key, nom, checks, lv)["state"] == "CONVERGED"
    var = mf.mass_variants()
    assert set(mf.OPTIMIZER_CHECKS) <= set(mf.CHECKS) and all(var[n].kind == "numerical" for n in mf.CHECKS)
    assert var["start_plus"].describe()["start_offset_steps"] == -var["start_minus"].start_offset == \
        C.MASS_FIT["start_offset"]
    assert "start_offset_steps" not in P.describe()


def _rec(v, levels=None, basis="COMPLETE"):
    from eco_signatures import evidence as ev3
    return {"v": v, "basis": basis, "mode": ev3.ESTIMATE, "sigma_ref": 1e-7, "u_other": 0.0, "levels": levels or
            [v, v, v]}


def test_a_descriptive_grid_term_must_hold_on_every_level_and_a_missing_one_cannot_resolve():
    """With a NON_ASYMPTOTIC grid term a decision must clear 3u on each grid level; a level below gives
    LEVEL_DEPENDENT.  Without the grid term the record cannot be COMPLETE, so RESOLVED becomes NOT_DECISIVE."""
    gt = {"state": "NON_ASYMPTOTIC", "levels": [1e-5, 2e-7, 1e-5]}
    assert mf._decide(_rec(1e-5), gt) == "LEVEL_DEPENDENT"
    gt_ok = {"state": "NON_ASYMPTOTIC", "levels": [1e-5, 1e-5, 1e-5]}
    assert mf._decide(_rec(1e-5), gt_ok) == "RESOLVED"
    assert mf._decide(_rec(1e-5, basis="REFINEMENT_ONLY"), gt_ok) == "NOT_DECISIVE"
    assert mf._decide(_rec(1e-7), gt_ok) == "LEVEL_DEPENDENT"
    assert mf._decide(_rec(1e-7), {"state": "CONVERGED", "levels": [1e-7] * 3}) == "UNRESOLVED"


def _section7(key, v, e):
    """A one-run realization set for record(): converged 4th-order ladders whose fine-level estimate is e (as in
    tests/test_uncertainty.py), interpolation and controls at the nominal value."""
    d_mf = 15 * e / 1.25
    lad = (v + 17 * d_mf, v + d_mf)
    runs = {"A": {"order": 4.0, "controls_state": "ASSESSED", "controls_reason": "", "interp": True,
                  "n_controls": 1}}
    return {"nominal": {key: v, "w:Lu:boundary_mu": 0.0, "w:Lu:boundary_tau": 0.0},
            "paired": {0: {key: lad[0]}, 1: {key: lad[1]}}, "member": {"A": {0: {key: lad[0]}, 1: {key: lad[1]}}},
            "interp": {"A": {key: v}}, "controls": {("A", "c"): {key: v}}, "runs": runs}


def test_a_value_resolved_on_the_production_grid_alone_is_unresolved_with_its_grid_term():
    """A deliberately unresolved case, end to end through record(): section 7's terms and u_num are far below the
    value, so with grid levels that agree M_fit is RESOLVED; with levels that converge at order 2 by a change
    comparable to the value, the stored u (section 7 + u_num + u_grid) exceeds a third of it and the record is
    UNRESOLVED.  The grid term is stored apart, with its state and levels."""
    key, v = "w:Lu:M_fit", 2.0e-6
    real = _section7(key, v, 1e-10)
    checks = {n: {key: v} for n in mf.CHECKS}
    flat = {r: {key: v} for r in mf.GRID_LEVELS}
    ok, _ = mf.record(key, real, checks, True, flat)
    assert ok["gs"] == "ROUNDOFF" and ok["u_grid"] == 0.0 and ok["dec"] == "RESOLVED"
    lv = [v, v + 1.5e-6, v + 1.875e-6]                     # d1 / d2 = 4: order 2, e_h = (16/15) 1.875e-6
    conv = {r: {key: x} for r, x in zip(mf.GRID_LEVELS, lv)}
    out, detail = mf.record(key, real, checks, True, conv)
    assert out["gs"] == "CONVERGED" and out["gl"] == lv
    assert out["u_grid"] == pytest.approx(1.25 * 16.0 / 15.0 * 1.875e-6)
    assert out["u"] == pytest.approx(ok["u"] + out["u_grid"])
    assert out["dec"] == "UNRESOLVED" and out["b"] == "COMPLETE"
    assert detail["grid"]["p_obs"] == pytest.approx(2.0) and detail["grid"]["bridge_excess"] == 0.0


# ------------------------------------------------------------------------------------------------ the reports
def test_stability_precedence():
    """A confirmed switch stands whatever is missing elsewhere; a lost label 0 or an unresolved margin is UNDECIDED,
    with a search failure named apart from a minimum that moved; SINGLE needs label 0 everywhere and no competitor."""
    res = {"dec": "RESOLVED"}
    assert mf.stability_state(3, {"MATCHED": 7, "SEARCH_FAILED": 1}, -1e-3, "grid:4", res)[0] == "SWITCHES"
    assert mf.stability_state(3, {"MATCHED": 8}, 0.01, None, res, n_deeper=1)[0] == "SWITCHES"
    st, why = mf.stability_state(3, {"MATCHED": 7, "UNCONVERGED": 1}, 0.01, None, res)
    assert st == "UNDECIDED" and "search failures" in why
    st, why = mf.stability_state(3, {"MATCHED": 7, "MOVED": 1}, 0.01, None, res)
    assert st == "UNDECIDED" and "not found where it was" in why
    assert mf.stability_state(1, {"MATCHED": 8}, None, None, None)[0] == "SINGLE"
    assert mf.stability_state(1, {"MATCHED": 7, "SEARCH_FAILED": 1}, None, None, None)[0] == "UNDECIDED"
    assert mf.stability_state(1, {"MATCHED": 8}, 0.02, None, {"dec": "UNRESOLVED"})[0] == "UNDECIDED"
    assert mf.stability_state(3, {"MATCHED": 8}, 0.01, None, res)[0] == "STABLE"


def test_mark_states():
    ok = {"1": {"min_dM": 0.0, "n_missing": 0}, "f": {"min_dM": 0.01, "n_missing": 0}}
    assert mf.mark_state(ok) == "PASS"
    assert mf.mark_state(dict(ok, f={"min_dM": 0.01, "n_missing": 1})) == "INCOMPLETE"
    assert mf.mark_state(dict(ok, f={"min_dM": None, "n_missing": 9})) == "INCOMPLETE"
    assert mf.mark_state(dict(ok, f={"min_dM": -1e-6, "n_missing": 1})) == "FAIL"
    assert mf.mark_state({}) == "INCOMPLETE"


def test_location_classes_are_disjoint_and_need_complete_evidence():
    free = {"mu": False, "tau": False}
    assert mf.location_state({"mu": False, "tau": True}, free, "STABLE", False, False, [])[0] == "BOUNDARY"
    assert mf.location_state(free, {"mu": True, "tau": False}, "STABLE", False, True, [])[0] == "BOUNDARY"
    assert mf.location_state(free, free, "STABLE", False, True, [])[0] == "INTERIOR_IDENTIFIED"
    assert mf.location_state(free, free, "SINGLE", False, True, [])[0] == "INTERIOR_IDENTIFIED"
    for args in (("UNDECIDED", False, True, []), ("SWITCHES", False, True, []), ("STABLE", True, True, []),
                 ("STABLE", False, True, ["tau"]), ("STABLE", False, False, []), ("STABLE", False, None, [])):
        assert mf.location_state(free, free, *args)[0] == "INTERIOR_UNRESOLVED", args


def test_a_held_coordinate_is_not_identified():
    """At a bound the region within delta says nothing beyond the bound: half-widths are conditional and the
    location is not identified; inside, a positive-definite model whose region closes is identified."""
    Hs = [[2.0, 0.1], [0.1, 1.0]]
    inside = mf.identify(Hs, [0.0, 0.0], 1.0, 0.0, (False, False), 1e-6)
    assert inside["identified"] is True
    held = mf.identify(Hs, [0.0, -0.3], 1.0, 5.0, (False, True), 1e-6)
    assert held["identified"] is False and "tau bound" in held["why"]
    assert held["half_width_tau"] == pytest.approx(1e-6 / 0.3 * mf.HY)
    assert mf.identify(Hs, [0.0, 0.0], 1.0, 0.0, (False, False), None)["identified"] is None
    assert mf.identify([[1.0, 0.0], [0.0, -1.0]], [0.0, 0.0], 1.0, 0.0, (False, False), 1e-6)["identified"] is False
