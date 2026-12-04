"""The refinement rule in the atlas and its figures (evidence.decide): a NON_ASYMPTOTIC ladder's sigma_num is a
descriptive level spread, kept in the records and never an uncertainty of a decision.  With every ladder CONVERGED a
decision is made on the fine value with the Richardson-type estimates (ESTIMATE, exactly as before); with a
NON_ASYMPTOTIC ladder it is made on each of the three refinement levels with the other terms alone (LEVELS): the state
the levels share, else LEVEL_DEPENDENT (not decisive); an UNQUANTIFIED ladder or an unknown term decides nothing.

For every converted site (GS-1 / WH-1 match, GS-2 / WH-2 trend steps, BHQ-1 residual comparison, QH-1 delay and
first-packet amplitude ratio, CTL-1 pole rows, UNL-1 root checks, QH-3 packet support, and the fig2 / fig7 / fig8 /
fig9 drawing of these) the tests feed synthetic inputs, through the producer where it is a function of synthetic
components, and check: (a) the descriptive spread never decides (an inflated or a negligible spread gives the same
clause, and a spread can no longer manufacture a pass or an agreement the levels do not show), (b) a negligible
spread with levels that agree gives the decision of the all-CONVERGED case, (c) an outcome that changes with
resolution decides nothing, (d) an UNQUANTIFIED ladder or an unknown term decides nothing, (e) all-CONVERGED inputs
are decided exactly as before.  No stored result is read."""
from types import SimpleNamespace

import numpy as np
import pytest
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

import test_closure_atlas as ta
import test_closure_figures as tf
from eco_atlas import atlas, figures
from eco_atlas.atlas import COMPLETE, FAIL, PASS, REFINEMENT_ONLY, UNQUANTIFIED, UNT
from eco_signatures import controls, evidence, qhlong, ringing, rules, signatures
from test_closure_atlas import cat, repo  # noqa: F401 (fixtures)
from test_closure_figures import cheap_qh, fresh, out  # noqa: F401 (fixtures)

K = rules.K_SIG
SPREADS = (1e-15, 1e3)            # a negligible and an inflated descriptive spread


def lad(state, sigma=None, levels=None):
    return {"state": state, "sigma_num": sigma, "levels": None if levels is None else list(levels),
            "p_obs": 4.0 if state == "CONVERGED" else None,
            "sigma_kind": {"CONVERGED": "RICHARDSON_ESTIMATE", "NON_ASYMPTOTIC": "DESCRIPTIVE_SPREAD"}.get(state)}


def conv(v, s=1e-7):
    """A CONVERGED ladder with its three levels (fine = v)."""
    return lad("CONVERGED", s, [v, v, v])


def na(levels, spread):
    """A NON_ASYMPTOTIC ladder [coarse, medium, fine] with a descriptive spread (never an uncertainty)."""
    return lad("NON_ASYMPTOTIC", spread, levels)


UNQ = lad("UNQUANTIFIED")


def same(c1, c2):
    return (c1["status"], c1["basis"], c1["clause"], c1["value"]) == (c2["status"], c2["basis"], c2["clause"],
                                                                         c2["value"])


# ================================================================================ GS-1 / WH-1: _match_clause
MODE = SimpleNamespace(branch_id="GS-0", family="f", omega=complex(0.44, -0.0636), sigma_num=1e-9)
MR, MI = MODE.omega.real, MODE.omega.imag
U_MATCH = 1e-7 + 1e-7 + 1e-9      # method + controls + the mode's sigma_num: the other terms


def mcomp(re_lad, re=None, im_lad=None, method=1e-7, ctl=1e-7, cstate="ASSESSED"):
    re = MR if re is None else re
    return {"omega": [re, MI], "re": re_lad, "im": im_lad or conv(MI, 1e-12), "sigma_method_re": method,
            "sigma_method_im": method, "sigma_controls_re": ctl, "sigma_controls_im": ctl, "controls_state": cstate,
            "amplitude_at_start_over_A_ref": 0.1, "tail_like": False, "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0]}


def match(c, floor=COMPLETE):
    (row,) = ringing.compare_with_modes([c], [MODE])
    return row, atlas._match_clause("GS 0.44", row, floor)


@pytest.mark.parametrize("spread", SPREADS)
def test_match_spread_never_decides(spread):
    # (a) every level 1e-4 off the pole: a tension on every level, whatever the spread (an inflated one used as a sigma
    # used to make it agree)
    row, cl = match(mcomp(na([MR + 1e-4] * 3, spread), re=MR + 1e-4))
    assert row["state"] == "TENSION" and row["refinement_mode"] == ["LEVELS", "ESTIMATE"]
    assert cl["status"] == FAIL and cl["basis"] == COMPLETE
    assert row["combined_sigma"][0] == pytest.approx(U_MATCH)              # the other terms only
    _, other = match(mcomp(na([MR + 1e-4] * 3, SPREADS[0] if spread == SPREADS[1] else SPREADS[1]), re=MR + 1e-4))
    assert same(cl, other)
    assert atlas._match_ratio(row) == pytest.approx(1e-4 / U_MATCH, rel=1e-6)
    # a negligible spread no longer passes a fine value whose coarser levels disagree
    row, cl = match(mcomp(na([MR + 1e-4, MR + 1e-8, MR + 1e-8], spread), re=MR + 1e-8))
    assert cl["status"] != PASS


def test_match_negligible_spread_is_the_converged_decision():
    # (b)
    row_l, cl_l = match(mcomp(na([MR + 1e-8] * 3, 1e-15), re=MR + 1e-8))
    row_c, cl_c = match(mcomp(lad("CONVERGED", 1e-15), re=MR + 1e-8))
    assert row_l["state"] == row_c["state"] == "CONSISTENT"
    assert (cl_l["status"], cl_l["basis"]) == (cl_c["status"], cl_c["basis"]) == (PASS, COMPLETE)


def test_match_level_dependent_decides_nothing():
    # (c) within on the medium and fine levels, beyond on the coarse one
    row, cl = match(mcomp(na([MR + 1e-4, MR + 1e-8, MR + 1e-8], 1e-15), re=MR + 1e-8))
    assert row["state"] == "SEEN_LEVEL_DEPENDENT"
    assert cl["status"] == UNT and cl["basis"] == COMPLETE and "changes with resolution" in cl["clause"]
    assert cl["value"]["level_differences"]["re"] == pytest.approx([1e-4, 1e-8, 1e-8], rel=1e-6)
    assert figures.component_kind({"omega": [MR, MI], "matched_mode": row}, COMPLETE) == "matched_level_dependent"


@pytest.mark.parametrize("c", [mcomp(UNQ), mcomp(lad("NON_ASYMPTOTIC", 1e-3)), mcomp(conv(MR), method=None),
                               mcomp(conv(MR), cstate="LOST_IN_CONTROL")])
def test_match_unknown_term_decides_nothing(c):
    # (d) an UNQUANTIFIED ladder, a NON_ASYMPTOTIC one without its levels, a missing method term, a lost component
    row, cl = match(c)
    assert row["state"] == "SEEN_UNQUANTIFIED" and (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED)
    assert atlas._match_ratio(row) is None


@pytest.mark.parametrize("d", [5e-7, 1e-6])
def test_match_all_converged_is_unchanged(d):
    # (e) |d| against K_SIG x (estimate + method + controls + the mode's sigma_num) on the fine value
    s = 1e-7
    row, cl = match(mcomp(lad("CONVERGED", s), re=MR + d))
    u = s + U_MATCH
    assert row["combined_sigma"][0] == pytest.approx(u)
    assert cl["status"] == (PASS if d <= K * u else FAIL)
    assert atlas._match_ratio(row) == pytest.approx(d / u, rel=1e-6)          # the Im difference is zero


# ================================================================================ GS-2 / WH-2: _pole_trend
A, B = (0.44, -0.0636), (0.40, -0.030)      # GS: Re decreases (sign -1), the decay time grows (sign +1)


def tcomp(w, re=None, im=None, method=1e-7):
    c = ta.comp(w, s=1e-7)
    c.update({k: v for k, v in (("re", re), ("im", im)) if v is not None})
    c["sigma_method_re"] = c["sigma_method_im"] = method
    return c


def point(c):
    return {"pole": c["omega"], "sigma": [atlas.comp_sigma(c, "re"), atlas.comp_sigma(c, "im")],
            "decay_time": 1.0 / abs(c["omega"][1])}


def step(ca, cb, q="re", sign=-1, basis=COMPLETE):
    return atlas._pole_trend("step", point(ca), point(cb), ca, cb, q, sign, basis)


def test_trend_spread_never_decides():
    # (a) the step is resolved on every level whatever the spread; a negligible spread no longer resolves a step that
    # the coarse level does not show
    cls = [step(tcomp(A, re=na([A[0]] * 3, s)), tcomp(B, re=conv(B[0]))) for s in SPREADS]
    assert cls[0]["status"] == PASS and "(on every refinement level)" in cls[0]["clause"] and same(*cls)
    assert cls[0]["value"]["uncertainty_other_terms"] == pytest.approx(4e-7)          # method + controls, both ends
    lvd = [step(tcomp(A, re=na([B[0], A[0], A[0]], s)), tcomp(B, re=conv(B[0]))) for s in SPREADS]
    assert lvd[0]["status"] == UNT and same(*lvd)
    dec = [step(tcomp(A, im=na([A[1]] * 3, s)), tcomp(B, im=conv(B[1])), "decay", +1) for s in SPREADS]
    assert dec[0]["status"] == PASS and same(*dec)


def test_trend_negligible_spread_is_the_converged_decision():
    # (b)
    lv = step(tcomp(A, re=na([A[0]] * 3, 1e-15)), tcomp(B, re=conv(B[0])))
    es = step(tcomp(A, re=lad("CONVERGED", 1e-15)), tcomp(B))
    assert (lv["status"], lv["basis"]) == (es["status"], es["basis"]) == (PASS, COMPLETE)


def test_trend_level_dependent_and_opposite_steps():
    # (c) no step on the coarse level, a resolved one on the others: not decisive
    c = step(tcomp(A, re=na([B[0], A[0], A[0]], 1e-15)), tcomp(B, re=conv(B[0])))
    assert c["status"] == UNT and c["basis"] == COMPLETE and "changes with resolution" in c["clause"]
    assert c["value"]["level_states"] == ["UNRESOLVED", "RESOLVED", "RESOLVED"]
    c = step(tcomp(A, im=na([-0.020, A[1], A[1]], 1e-15)), tcomp(B, im=conv(B[1])), "decay", +1)
    assert c["status"] == UNT and "changes with resolution" in c["clause"]
    # the opposite step on every level fails on a COMPLETE basis only
    ca, cb = tcomp(A, re=na([0.30] * 3, 1e3)), tcomp(B, re=conv(B[0]))
    ca["omega"] = [0.30, A[1]]
    assert step(ca, cb)["status"] == FAIL
    assert step(ca, cb, basis=REFINEMENT_ONLY)["status"] == UNT


@pytest.mark.parametrize("ca, cb", [
    (tcomp(A, re=UNQ), tcomp(B)),                                        # an UNQUANTIFIED ladder
    (tcomp(A, re=lad("NON_ASYMPTOTIC", 1e-3)), tcomp(B)),                # NON_ASYMPTOTIC without its levels
    (tcomp(A, re=na([A[0]] * 3, 1e-3)), tcomp(B)),                       # the CONVERGED end without its levels
    (tcomp(A, re=na([A[0]] * 3, 1e-3), method=None), tcomp(B, re=conv(B[0])))])   # a method term unknown
def test_trend_unknown_term_decides_nothing(ca, cb):
    # (d)
    c = step(ca, cb)
    assert (c["status"], c["basis"]) == (UNT, UNQUANTIFIED)


@pytest.mark.parametrize("q, sign", [("re", -1), ("decay", +1), ("re", +1), ("decay", -1)])
def test_trend_all_converged_is_unchanged(q, sign):
    # (e) trend_clause with the components' complete sigmas, exactly as before
    ca, cb = tcomp(A), tcomp(B)
    a, b = point(ca), point(cb)
    want = (atlas.trend_clause("step", a["pole"][0], b["pole"][0], a["sigma"][0], b["sigma"][0], sign, COMPLETE)
            if q == "re" else atlas.trend_clause("step", a["decay_time"], b["decay_time"], atlas._sd(a), atlas._sd(b),
                                                 sign, COMPLETE))
    assert atlas._pole_trend("step", a, b, ca, cb, q, sign, COMPLETE) == want


def test_gs2_and_wh2_claims_decide_on_the_levels(cat):
    base = ta.run(ta.make_sig())
    sig = ta.make_sig()
    g44, g47 = (sig["entries"][e]["ringing"]["stable_components"][0] for e in ta.GS_IDS)
    g44["re"], g47["re"] = na([A[0]] * 3, 1e3), conv(B[0])
    w05, w02 = (sig["entries"][e]["ringing"]["stable_components"][0] for e in ta.WH_IDS)
    w05["re"], w02["re"] = na([0.25] * 3, 1e3), conv(0.30)
    c = ta.run(sig)
    gs = ta.one(c["GS-2"], "Re(dominant pole) decreases")
    wh = ta.one(c["WH-2"], "slowest-pole frequency increases")
    assert gs["status"] == wh["status"] == PASS and "(on every refinement level)" in gs["clause"]
    assert (c["GS-2"]["status"], c["WH-2"]["status"]) == (base["GS-2"]["status"], base["WH-2"]["status"])
    assert c["GS-2"]["numbers"][0]["refinement_mode"] == ["LEVELS", "ESTIMATE"]
    assert "descriptive, not an uncertainty" in c["GS-2"]["statement"]
    g44["re"], w05["re"] = na([B[0], A[0], A[0]], 1e-15), na([0.30, 0.25, 0.25], 1e-15)
    c = ta.run(sig)
    assert ta.one(c["GS-2"], "Re(dominant pole) decreases")["status"] == UNT
    assert ta.one(c["WH-2"], "slowest-pole frequency increases")["status"] == UNT
    assert c["GS-2"]["status"] == c["WH-2"]["status"] == "UNDETERMINED"


# ================================================================================ BHQ-1: _bh_residual_clause
BH_A = 0.03


def amp(v, re_lad, im_lad, meth=(1e-9, 1e-9)):
    return {"a190_over_A_ref": [v.real, v.imag], "a190_sigma_method": list(meth), "a190_re": re_lad,
            "a190_im": im_lad}


def bhq(res_re, res=-BH_A, ctl=1e-9, meth=(1e-9, 1e-9), floor=COMPLETE, itp=0.0):
    r_c = amp(complex(res, 0.0), res_re, conv(0.0, 1e-15), meth)
    b_c = amp(complex(BH_A, 0.0), conv(BH_A, 1e-15), conv(0.0, 1e-15))
    rv = signatures._bh_compare(r_c, b_c, {"sum_abs": ctl}, {"state": "ASSESSED", "sum_abs": itp})
    return rv, atlas._bh_residual_clause("GS 0.44: residual n = 0", rv, floor)


@pytest.mark.parametrize("spread", SPREADS)
def test_bh_residual_spread_never_decides(spread):
    # (a) minus the BH amplitude on every level: MINUS_BH on the levels whatever the spread
    rv, cl = bhq(na([-BH_A] * 3, spread))
    assert (rv["state"], rv["refinement_mode"]) == ("MINUS_BH", "LEVELS")
    assert cl["status"] == PASS and cl["basis"] == COMPLETE and "(on every refinement level)" in cl["clause"]
    assert rv["uncertainty"] == pytest.approx(5e-9)                       # method terms + controls, no spread
    assert same(cl, bhq(na([-BH_A] * 3, SPREADS[1] if spread == SPREADS[0] else SPREADS[0]))[1])
    # a spread used as a sigma no longer passes a fine value whose coarse level is beyond the tolerance
    rv, cl = bhq(na([-BH_A - 1e-4, -BH_A, -BH_A], spread))
    assert rv["state"] == "LEVEL_DEPENDENT" and cl["status"] == UNT
    # a stored MINUS_BH that its own levels do not show is an inconsistent input
    rv["state"] = "MINUS_BH"
    cl = atlas._bh_residual_clause("x", rv, COMPLETE)
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED) and "not shown on every refinement level" in cl["clause"]


def test_bh_residual_negligible_spread_is_the_converged_decision():
    # (b)
    _, lv = bhq(na([-BH_A] * 3, 1e-15))
    _, es = bhq(lad("CONVERGED", 1e-15))
    assert (lv["status"], lv["basis"]) == (es["status"], es["basis"]) == (PASS, COMPLETE)


def test_bh_residual_level_dependent_decides_nothing():
    # (c)
    rv, cl = bhq(na([-BH_A - 1e-4, -BH_A, -BH_A], 1e-15))
    assert rv["level_states"] == ["DIFFERENT", "MINUS_BH", "MINUS_BH"]
    assert cl["status"] == UNT and "changes with resolution" in cl["clause"]
    ring = {"bh_ringing": {"residual_vs_bh_reference": rv},
            "stable_components": [{"omega": [0.3737, -0.089], "bh_qnm_like": True, "a190_over_A_ref": [-BH_A, 0.0]}]}
    assert figures._bh_level_dependent_index(ring) == 0
    assert figures.component_kind(ring["stable_components"][0], COMPLETE, True) == "bh_like_level_dependent"


@pytest.mark.parametrize("kw", [{"res_re": UNQ}, {"res_re": lad("NON_ASYMPTOTIC", 1e-3)},
                                {"res_re": na([-BH_A] * 3, 1e-3), "meth": (None, 1e-9)}])
def test_bh_residual_unknown_term_decides_nothing(kw):
    # (d)
    rv, cl = bhq(**kw)
    assert rv["state"] == "UNQUANTIFIED" and (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED)


@pytest.mark.parametrize("res, ctl, want", [(-BH_A, 1e-9, PASS), (-BH_A - 1e-4, 1e-9, FAIL), (-BH_A, None, UNT)])
def test_bh_residual_all_converged_is_unchanged(res, ctl, want):
    # (e) on the fine values with u = method + controls + the four estimates, as before; without the controls term
    # (REFINEMENT_ONLY) nothing is decided
    rv, cl = bhq(lad("CONVERGED", 1e-12), res=res, ctl=ctl)
    assert rv["refinement_mode"] == "ESTIMATE"
    u_known = 4e-9 + 1e-12 + 3e-15                       # method terms + the four estimates
    assert rv["uncertainty"] == pytest.approx(u_known if ctl is None else u_known + ctl)
    assert rv["basis"] == (REFINEMENT_ONLY if ctl is None else COMPLETE)
    assert cl["status"] == want


# ================================================================================ QH-1: delay and first-packet ratio
PRED = 8 * np.log(100.0)
DT_TERMS = {"sum_non_refinement": 1e-7, "controls": 5e-8, "interpolation": 2e-8, "method": 3e-8, "missing": []}


def qh1_delay(ladder, measured=PRED + 1e-6, terms=True):
    """The QH-1 delay clause of one pair; ``terms``: True (every other term known, DT_TERMS), False (no delay_terms
    record) or a delay_terms dict."""
    sig = ta.make_sig()
    sh = sig["qh_hierarchy_shifts"][0]
    sh.update(delay_measured_xcorr=measured, delay_measured_xcorr_levels=ladder)
    if terms:
        sh["delay_terms"] = dict(DT_TERMS if terms is True else terms)
    else:
        sh.pop("delay_terms", None)                       # the fixture's record (controls not assessed) removed
    return ta.one(ta.run(sig)["QH-1"], "measured delay")


def dterms(controls=5e-8, cstate="ASSESSED", interpolation=2e-8, method=3e-8):
    """A delay_terms record as delays._hierarchy_terms writes it (sum_non_refinement None and the missing terms named
    when a term is None; cstate None: a record without a controls state)."""
    t = {"controls": controls, "interpolation": interpolation, "method": method}
    miss = [k for k, v in t.items() if v is None]
    out = {**t, "sum_non_refinement": None if miss else sum(t.values()), "missing": miss}
    if cstate is not None:
        out["controls_state"] = cstate
    return out


NOT_ASSESSED = dict(controls=None, cstate="NOT_ASSESSED")
UNKNOWN_OTHER_TERMS = {                                  # a delay whose other terms are not all known: no decision
    "no delay_terms record": False,
    "method unknown": dterms(method=None),
    "interpolation unknown": dterms(interpolation=None),
    "lost in a control": dterms(controls=None, cstate="LOST_IN_CONTROL"),
    "controls state not recorded": dterms(controls=None, cstate=None),
    "controls not assessed and method unknown": dterms(method=None, **NOT_ASSESSED)}


def test_qh1_delay_spread_never_decides(cat):
    # (a) the delay on every level within the tolerance: PASS whatever the spread
    cls = [qh1_delay(na([PRED + 1e-6] * 3, s)) for s in SPREADS]
    assert cls[0]["status"] == PASS and cls[0]["basis"] == COMPLETE and same(*cls)
    assert "on every refinement level" in cls[0]["clause"] and cls[0]["value"]["refinement_mode"] == "LEVELS"
    # an excess on the coarse level alone is not decisive, whatever the spread (a small one used as a sigma passed it)
    cls = [qh1_delay(na([PRED + 5e-3, PRED + 1e-6, PRED + 1e-6], s)) for s in SPREADS]
    assert cls[0]["status"] == UNT and same(*cls)


def test_qh1_delay_negligible_spread_is_the_converged_decision(cat):
    # (b)
    lv, es = qh1_delay(na([PRED + 1e-6] * 3, 1e-15)), qh1_delay(lad("CONVERGED", 1e-15))
    assert (lv["status"], lv["basis"]) == (es["status"], es["basis"]) == (PASS, COMPLETE)


def test_qh1_delay_level_dependent_and_fail(cat):
    # (c) and a FAIL on every level
    c = qh1_delay(na([PRED + 5e-3, PRED + 1e-6, PRED + 1e-6], 1e-15))
    assert c["status"] == UNT and "not decisive" in c["clause"]
    assert c["value"]["delay_difference_levels"] == pytest.approx([5e-3, 1e-6, 1e-6], abs=1e-12)
    c = qh1_delay(na([PRED + 5e-3] * 3, 1e-15), measured=PRED + 5e-3)
    assert (c["status"], c["basis"]) == (FAIL, COMPLETE)


def test_qh1_delay_unknown_ladder_decides_nothing(cat):
    # (d) an UNQUANTIFIED ladder or a NON_ASYMPTOTIC one without its levels decides nothing
    for ladder in (UNQ, lad("NON_ASYMPTOTIC", 1e-3)):
        c = qh1_delay(ladder)
        assert (c["status"], c["basis"]) == (UNT, UNQUANTIFIED)


@pytest.mark.parametrize("case", sorted(UNKNOWN_OTHER_TERMS))
@pytest.mark.parametrize("d", [1e-6, 9e-4, 5e-3])
def test_qh1_delay_unknown_other_term_decides_nothing(cat, case, d):
    # (d) on the levels the delay is decided with its other terms (evidence.decide): an unknown one (no record, a method
    # or interpolation term unknown, the delay lost in a control, a controls state not recorded) decides nothing, for a
    # delay well within (1e-6), near (9e-4) or beyond (5e-3) the 1e-3 M tolerance on every level.  It used to pass the
    # first two within the remaining terms (REFINEMENT_ONLY), dropping the known ones
    ladder, terms = na([PRED + d] * 3, 1e-15), UNKNOWN_OTHER_TERMS[case]
    c = qh1_delay(ladder, PRED + d, terms)
    assert (c["status"], c["basis"]) == (UNT, UNQUANTIFIED), c["clause"]
    assert "not decided" in c["clause"] and c["value"]["uncertainty"] is None
    assert c["value"]["refinement_mode"] == "LEVELS" and c["value"]["refinement_sigma"] is None
    assert c["value"]["delay_difference_levels"] == pytest.approx([d] * 3, abs=1e-12)
    # evidence.decide gives no state with an unknown other term, whatever the levels
    rule = lambda q, u: "WITHIN" if abs(q) + K * u <= rules.QH_SHIFT_DELAY_TOL else "NOT_WITHIN"
    assert evidence.decide(rule, d, None, [ladder], [d] * 3)["state"] is None
    # the spread never decides: an inflated one gives the same clause
    assert same(c, qh1_delay(na([PRED + d] * 3, 1e3), PRED + d, terms))


def test_qh1_delay_controls_not_assessed_keeps_the_known_terms(cat):
    # a control that was not assessed is the REFINEMENT_ONLY convention: the levels are decided with the KNOWN
    # interpolation and method terms (never dropped), so the verdict is never better than with every term known
    big = dterms(interpolation=1e-4, method=1e-4, **NOT_ASSESSED)            # K x 2e-4 = 6e-4
    c = qh1_delay(na([PRED + 9e-4] * 3, 1e-15), PRED + 9e-4, big)
    assert (c["status"], c["basis"]) == (UNT, REFINEMENT_ONLY)                # 9e-4 + 6e-4 > 1e-3: no pass (was PASS)
    assert c["value"]["uncertainty"] == pytest.approx(K * 2e-4)
    assert "(interpolation, method; without a controls term)" in c["clause"]
    assert "max over the levels 0.0009 + 0.0006 above the tolerance without a controls term: not decisive" in c["clause"]
    known = qh1_delay(na([PRED + 9e-4] * 3, 1e-15), PRED + 9e-4, dterms(controls=0.0, interpolation=1e-4, method=1e-4))
    assert known["status"] == UNT and known["basis"] == COMPLETE             # every term known (controls 0): no pass
    small = dterms(**NOT_ASSESSED)
    c = qh1_delay(na([PRED + 1e-6] * 3, 1e-15), PRED + 1e-6, small)
    assert (c["status"], c["basis"]) == (PASS, REFINEMENT_ONLY) and c["value"]["uncertainty"] == pytest.approx(K * 5e-8)
    # (a) the spread never decides
    assert same(c, qh1_delay(na([PRED + 1e-6] * 3, 1e3), PRED + 1e-6, small))
    # beyond the tolerance on every level without the controls term: not decisive (never a FAIL), but with every term
    # known (COMPLETE) a FAIL
    c = qh1_delay(na([PRED + 5e-3] * 3, 1e-15), PRED + 5e-3, small)
    assert (c["status"], c["basis"]) == (UNT, REFINEMENT_ONLY) and "not decisive" in c["clause"]
    assert qh1_delay(na([PRED + 5e-3] * 3, 1e-15), PRED + 5e-3, dterms())["status"] == FAIL
    # (c) a delay that changes with resolution
    c = qh1_delay(na([PRED + 5e-3, PRED + 1e-6, PRED + 1e-6], 1e-15), PRED + 1e-6, small)
    assert c["status"] == UNT and "not decisive" in c["clause"]


_RANK_ST = {PASS: 0, UNT: 1, FAIL: 2}


@pytest.mark.parametrize("d", [1e-6, 7e-4, 9e-4, 2e-3, 5e-3])
@pytest.mark.parametrize("itp, meth", [(2e-8, 3e-8), (1e-4, 1e-4), (0.0, 0.0)])
def test_qh1_delay_verdict_is_monotone_in_the_known_terms(cat, d, itp, meth):
    # a missing term can only take a verdict away: with the controls not assessed the clause never passes where the
    # same levels with the controls term known (as 0, the most favourable value) do not; an unknown method term decides
    # nothing at all
    ladder = na([PRED + d] * 3, 1e-15)
    full = qh1_delay(ladder, PRED + d, dterms(controls=0.0, interpolation=itp, method=meth))
    part = qh1_delay(ladder, PRED + d, dterms(interpolation=itp, method=meth, **NOT_ASSESSED))
    assert part["status"] != FAIL and (part["status"] != PASS or full["status"] == PASS)
    assert part["basis"] == REFINEMENT_ONLY and atlas._RANK[part["basis"]] >= atlas._RANK[full["basis"]]
    assert qh1_delay(ladder, PRED + d, dterms(interpolation=itp, method=None))["status"] == UNT


@pytest.mark.parametrize("terms", [True, "not assessed"])
def test_qh1_delay_all_converged_is_unchanged(cat, terms):
    # (e) _tri on the fine value with K_SIG x (estimate + other terms), as before with every term known; with the
    # controls not assessed, the known interpolation and method terms stay in, on a REFINEMENT_ONLY basis (they used to
    # be dropped there)
    s, d = 1e-7, 1e-6
    c = qh1_delay(lad("CONVERGED", s), PRED + d, dterms(**NOT_ASSESSED) if terms == "not assessed" else terms)
    full = terms is True
    other = DT_TERMS["sum_non_refinement"] if full else DT_TERMS["interpolation"] + DT_TERMS["method"]
    want = atlas._tri("x", d, K * (s + other), rules.QH_SHIFT_DELAY_TOL, COMPLETE if full else REFINEMENT_ONLY)
    assert (c["status"], c["basis"]) == (want["status"], want["basis"])
    assert c["value"]["value"] == pytest.approx(d, abs=1e-12)
    assert c["value"]["uncertainty"] == pytest.approx(want["value"]["uncertainty"])
    assert c["value"]["refinement_mode"] == "ESTIMATE" and c["value"]["refinement_sigma"] == s


@pytest.mark.parametrize("case", sorted(UNKNOWN_OTHER_TERMS))
def test_qh1_delay_estimate_unknown_other_term_decides_nothing(cat, case):
    # on the fine value of a CONVERGED ladder the other terms are taken as on the levels: an unknown one (no record, a
    # method or interpolation term unknown, lost in a control, a controls state not recorded) decides nothing.  It used
    # to pass on the refinement estimate alone (REFINEMENT_ONLY), as if the unknown term were zero
    c = qh1_delay(lad("CONVERGED", 1e-7), PRED + 1e-6, UNKNOWN_OTHER_TERMS[case])
    assert (c["status"], c["basis"]) == (UNT, UNQUANTIFIED), c["clause"]
    assert "not decided" in c["clause"] and c["value"]["uncertainty"] is None
    assert c["value"]["refinement_mode"] == "ESTIMATE"


AMP = 0.0011


def ratio(la, lb, amp_a=AMP, ctl=True):
    sig = ta.make_sig()
    sa, sb = (sig["entries"][e] for e in ta.QH_IDS)
    pa, pb = sa["pulses"]["pulses"][0], sb["pulses"]["pulses"][0]
    pa.update(a_levels=la, amplitude_over_A_ref=amp_a, amplitude_analytic_over_A_ref=amp_a + 1e-9)
    pb["a_levels"] = lb
    if not ctl:
        sa["pulses"]["controls"]["sum_rel_da"] = [None]
    return atlas._amp_ratio_clause("ratio", sa, sb, pa, pb, [COMPLETE, COMPLETE])[0], (sa, sb, pa, pb)


def test_qh1_amplitude_ratio_spread_never_decides():
    # (a)
    cls = [ratio(na([AMP] * 3, s), conv(AMP))[0] for s in SPREADS]
    assert cls[0]["status"] == PASS and cls[0]["basis"] == COMPLETE and same(*cls)
    assert "on every refinement level" in cls[0]["clause"] and cls[0]["value"]["numerical_sigma_A_ref"] == [None, None]
    cls = [ratio(na([1.01 * AMP, AMP, AMP], s), conv(AMP))[0] for s in SPREADS]
    assert cls[0]["status"] == UNT and same(*cls)


def test_qh1_amplitude_ratio_negligible_spread_is_the_converged_decision():
    # (b)
    lv, es = ratio(na([AMP] * 3, 1e-15), conv(AMP))[0], ratio(lad("CONVERGED", 1e-15), conv(AMP))[0]
    assert (lv["status"], lv["basis"]) == (es["status"], es["basis"]) == (PASS, COMPLETE)


def test_qh1_amplitude_ratio_level_dependent_and_fail():
    # (c) a 1% difference on the coarse level only is not decisive; on every level it fails
    c = ratio(na([1.01 * AMP, AMP, AMP], 1e-15), conv(AMP))[0]
    assert c["status"] == UNT and "not decisive" in c["clause"]
    c = ratio(na([1.01 * AMP] * 3, 1e-15), conv(AMP), amp_a=1.01 * AMP)[0]
    assert (c["status"], c["basis"]) == (FAIL, COMPLETE)


@pytest.mark.parametrize("la, ctl", [(UNQ, True), (lad("NON_ASYMPTOTIC", 1e-3), True), (na([AMP] * 3, 1e-3), False)])
def test_qh1_amplitude_ratio_unknown_term_decides_nothing(la, ctl):
    # (d) an UNQUANTIFIED ladder, one without its levels, an unknown control term
    c = ratio(la, conv(AMP), ctl=ctl)[0]
    assert (c["status"], c["basis"]) == (UNT, UNQUANTIFIED)


def test_qh1_amplitude_ratio_all_converged_is_unchanged():
    # (e) the fine ratio with u = K_SIG (r (u1/A1 + u2/A2) + m_r), u the estimate + control term, as before
    c, (sa, sb, pa, pb) = ratio(lad("CONVERGED", 1e-12), lad("CONVERGED", 2e-12), amp_a=1.0005 * AMP)
    (ua, ba), (ub, bb) = atlas._amp_sigma(sa, 0, method=False), atlas._amp_sigma(sb, 0, method=False)
    a1, a2 = pa["amplitude_over_A_ref"], pb["amplitude_over_A_ref"]
    r = a2 / a1
    want = atlas._tri("ratio", r - 1, K * (r * (ua / a1 + ub / a2) + atlas._ratio_method(pa, pb)),
                      rules.QH_AMPLITUDE_REL, atlas.worst(ba, bb, COMPLETE, COMPLETE))
    assert (c["status"], c["basis"], c["value"]["value"], c["value"]["uncertainty"]) == \
        (want["status"], want["basis"], want["value"]["value"], want["value"]["uncertainty"])
    assert ua == pytest.approx(1e-12 + 1e-9 * 1.0005 * AMP)


# ================================================================================ CTL-1: _ctl_pole_clause
W = (0.44, -0.0636)


def ccomp(re_lad, re=W[0], cstate="ASSESSED", method=1e-7, ctl=1e-7):
    return {"omega": [re, W[1]], "re": re_lad, "im": conv(W[1]), "sigma_method_re": method, "sigma_method_im": method,
            "sigma_controls_re": ctl, "sigma_controls_im": ctl, "controls_state": cstate,
            "amplitude_at_start_over_A_ref": 0.1, "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0]}


def ctl_row(b_re, b=W[0], cstate="ASSESSED", e0_re=None, floor=COMPLETE):
    row = controls._compare_pair(ccomp(e0_re or conv(W[0])), ccomp(b_re, b, cstate))
    return row, atlas._ctl_pole_clause("GS@S5: object pole", row, floor)


@pytest.mark.parametrize("spread", SPREADS)
def test_ctl_spread_never_decides(spread):
    # (a) a control pole 1e-4 away on every level: CHANGED whatever the spread; within the known terms (controls term
    # unknown) it is OUTSIDE, so an inflated spread can no longer make the known-terms agreement that passed it
    row, cl = ctl_row(na([W[0] + 1e-4] * 3, spread), W[0] + 1e-4)
    assert row["state"] == "CHANGED" and cl["status"] == FAIL
    row_k, cl_k = ctl_row(na([W[0] + 1e-4] * 3, spread), W[0] + 1e-4, "NOT_ASSESSED", floor=REFINEMENT_ONLY)
    assert row_k["state"] == "UNQUANTIFIED" and row_k["known_terms"]["state"] == "OUTSIDE"
    assert (cl_k["status"], cl_k["basis"]) == (UNT, UNQUANTIFIED)
    other = ctl_row(na([W[0] + 1e-4] * 3, SPREADS[1] if spread == SPREADS[0] else SPREADS[0]), W[0] + 1e-4,
                    "NOT_ASSESSED", floor=REFINEMENT_ONLY)[1]
    assert same(cl_k, other)


def test_ctl_negligible_spread_is_the_converged_decision():
    # (b) complete: UNCHANGED on every level; known terms: WITHIN on every level passes REFINEMENT_ONLY (a ladder that
    # is not CONVERGED no longer blocks a pass decided on its levels)
    for cstate, floor, want in (("ASSESSED", COMPLETE, (PASS, COMPLETE)),
                                ("NOT_ASSESSED", REFINEMENT_ONLY, (PASS, REFINEMENT_ONLY))):
        row_l, cl_l = ctl_row(na([W[0] + 1e-8] * 3, 1e-15), W[0] + 1e-8, cstate, floor=floor)
        row_c, cl_c = ctl_row(lad("CONVERGED", 1e-15), W[0] + 1e-8, cstate, floor=floor)
        assert (cl_l["status"], cl_l["basis"]) == (cl_c["status"], cl_c["basis"]) == want
        assert _modes(row_l) == ["LEVELS", "ESTIMATE"]


def _modes(row):
    return (row.get("known_terms") or row)["refinement_mode"]


def test_ctl_level_dependent_decides_nothing():
    # (c) complete and within the known terms
    row, cl = ctl_row(na([W[0] + 1e-4, W[0] + 1e-8, W[0] + 1e-8], 1e-15), W[0] + 1e-8)
    assert row["state"] == "LEVEL_DEPENDENT" and cl["status"] == UNT and "changes with resolution" in cl["clause"]
    row, cl = ctl_row(na([W[0] + 1e-4, W[0] + 1e-8, W[0] + 1e-8], 1e-15), W[0] + 1e-8, "NOT_ASSESSED",
                      floor=REFINEMENT_ONLY)
    assert row["known_terms"]["state"] == "LEVEL_DEPENDENT"
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED) and "changes with resolution" in cl["clause"]
    moved = {**row, "state": "MOVED", "comparison_state": "LEVEL_DEPENDENT", "controls_basis": ["ASSESSED", "ASSESSED"]}
    cl = atlas._ctl_pole_clause("x", moved, COMPLETE)
    assert cl["status"] == UNT and "changes with resolution" in cl["clause"]


@pytest.mark.parametrize("b_re, cstate", [(UNQ, "ASSESSED"), (lad("NON_ASYMPTOTIC", 1e-3), "NOT_ASSESSED"),
                                          (na([W[0]] * 3, 1e-3), "LOST_IN_CONTROL")])
def test_ctl_unknown_term_decides_nothing(b_re, cstate):
    # (d)
    row, cl = ctl_row(b_re, W[0], cstate, floor=REFINEMENT_ONLY)
    assert row["state"] == "UNQUANTIFIED" and (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED)


@pytest.mark.parametrize("d, floor, want", [(1e-8, COMPLETE, PASS), (1e-4, COMPLETE, FAIL),
                                            (1e-4, REFINEMENT_ONLY, UNT)])
def test_ctl_all_converged_is_unchanged(d, floor, want):
    # (e) the fine difference against K_SIG x (estimates + method + controls of both sides), as before
    row, cl = ctl_row(conv(W[0] + d), W[0] + d, floor=floor)
    assert row["combined_sigma"][0] == pytest.approx(2e-7 + 4e-7)
    assert row["state"] == ("UNCHANGED" if d <= K * 6e-7 else "CHANGED") and cl["status"] == want


# ================================================================================ UNL-1: root-check rows
def unl1(sig, **row):
    c = ta.run(sig, {"unlisted": ta.unlisted_file(**row)})["UNL-1"]
    return ta.one(c, "a root of the library's pole condition"), c


def _unlisted(sig):
    return sig["entries"]["wh-r0_over_M-2.02-E0"]["ringing"]["stable_components"][2]


def test_unl1_rows(cat):
    lv = {"refinement_mode": ["LEVELS", "ESTIMATE"], "level_differences": {"re": [1e-8, 2e-8, 1e-8], "im": None}}
    sig = ta.make_sig()
    _unlisted(sig)["re"] = na([0.47] * 3, 1e3)
    # (a) a row decided without a refinement mode while the component's ladder is not CONVERGED: not used
    cl, _ = unl1(sig)
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED) and "descriptive level spread" in cl["clause"]
    # (b) decided on the levels: passes on its basis
    cl, c = unl1(sig, **lv)
    assert (cl["status"], cl["basis"]) == (PASS, COMPLETE) and cl["value"]["refinement_mode"] == ["LEVELS", "ESTIMATE"]
    # (c) changes with resolution
    cl, c = unl1(sig, state="ROOT_FOUND_LEVEL_DEPENDENT", **lv)
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED) and "changes with resolution" in cl["clause"]
    assert "ROOT_FOUND_LEVEL_DEPENDENT" in c["caveats"] and c["status"] == "UNDETERMINED"
    # (d) an unknown term
    cl, _ = unl1(sig, state="ROOT_FOUND_COMPARISON_UNQUANTIFIED", basis=None, **lv)
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED)
    # (e) all-CONVERGED rows are read as before
    sig = ta.make_sig()
    assert unl1(sig)[0]["status"] == PASS
    assert unl1(sig, state="ROOT_NEARBY_TENSION")[0]["status"] == FAIL
    assert unl1(sig, state="ROOT_NEARBY_TENSION", basis=REFINEMENT_ONLY)[0]["status"] == UNT


def test_unlisted_component_kind_level_dependent():
    c = {"omega": [0.5, -0.1], "unlisted": True, "cavity_pole": None,
         "root_check": {"state": "ROOT_FOUND_LEVEL_DEPENDENT"}}
    assert figures.component_kind(c) == "unlisted_level_dependent"
    c["root_check"]["state"] = "NOT_CONFIRMED"
    assert figures.component_kind(c) == "unlisted_undecided"


# ================================================================================ QH-3: packet support
def qh3(repo, **pk2):
    lng = ta.qh_long_file(repo)
    lng["packets"][1].update(pk2)
    c = ta.run(ta.make_sig(), {"qh_long": lng})["QH-3"]
    return ta.one(c, "packet 2 (t_peak"), c


def test_qh3_support(cat, repo):
    # (e) a CONVERGED local ladder (ESTIMATE), or a record without a mode whose ladder was CONVERGED: as before
    for kw in ({}, {"local_refinement_mode": "ESTIMATE", "local_refinement_state": "CONVERGED"}):
        cl, _ = qh3(repo, **kw)
        assert (cl["status"], cl["basis"]) == (PASS, COMPLETE)
    # (b) a NON_ASYMPTOTIC local ladder, every level's peak / other local terms above K_FLOOR
    cl, _ = qh3(repo, local_refinement_mode="LEVELS", local_support_state="SUPPORTED",
                peak_over_local_uncertainty_levels=[40.0, 45.0, 50.0])
    assert (cl["status"], cl["basis"]) == (PASS, COMPLETE) and "on every refinement level" in cl["clause"]
    # (a) a support decided against a descriptive spread (no mode recorded) is not used; a stored support that its
    # levels do not show neither
    cl, c = qh3(repo, local_refinement_state="NON_ASYMPTOTIC")
    assert cl["status"] == UNT and "recorded without a refinement mode" in cl["clause"]
    assert "spacings between consecutive supported packets -" in c["statement"]       # packet 2 no longer supported
    cl, _ = qh3(repo, local_refinement_mode="LEVELS", local_support_state="SUPPORTED",
                peak_over_local_uncertainty_levels=[5.0, 45.0, 50.0])
    assert cl["status"] == UNT and "not shown on every refinement level" in cl["clause"]
    # (c) changes with resolution
    cl, _ = qh3(repo, supported=False, local_refinement_mode="LEVELS", local_support_state="LEVEL_DEPENDENT",
                peak_over_local_uncertainty_levels=[5.0, 45.0, 50.0])
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED) and "changes with resolution" in cl["clause"]
    # (d) an unknown local term: no support
    cl, _ = qh3(repo, supported=False, local_refinement_mode=None, local_support_state=None,
                peak_over_local_uncertainty=None)
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED)


def test_qh3_spacing_on_levels_is_labelled(cat, repo):
    lng = ta.qh_long_file(repo)
    lng["packets"][1]["spacing_t_peak"] = {"value": 150.0, "uncertainty": 0.1, "refinement_mode": "LEVELS",
                                           "value_levels": [150.2, 150.1, 150.0], "truncated_window": False}
    c = ta.run(ta.make_sig(), {"qh_long": lng})["QH-3"]
    assert "150 (levels 150.2/150.1/150) +- 0.1 (other terms)" in c["statement"]
    assert "+- holds the other terms only" in c["statement"]
    assert "150 +- 0.2" in c["statement"]                                     # the CONVERGED pair as before


# ================================================================================ figures
def test_fig2_level_dependent_kinds(out, fresh):
    sig = tf.make_sig()
    ring = sig["entries"]["gs-a"]["ringing"]
    ring["stable_components"] += [
        tf._comp(0.70 - 0.08j, matched_mode={"branch_id": "GS-ld", "state": "SEEN_LEVEL_DEPENDENT",
                                             "refinement_mode": ["LEVELS", "ESTIMATE"], "combined_sigma": [1e-7, 1e-7],
                                             "level_differences": {"re": [1e-4, 1e-8, 1e-8], "im": None}}),
        tf._comp(0.73 - 0.09j, unlisted=True, cavity_pole=None,
                 root_check={"state": "ROOT_FOUND_LEVEL_DEPENDENT", "root": [0.7301, -0.09],
                             "refinement_mode": ["LEVELS", "ESTIMATE"], "component_sigma": [1e-7, 1e-7],
                             "level_differences": {"re": [1e-4, 1e-8, 1e-8], "im": None}})]
    ring["bh_ringing"] = {"residual_vs_bh_reference": {"state": "LEVEL_DEPENDENT", "refinement_mode": "LEVELS"}}
    figures.fig_modes(tf.make_lib(), sig)
    fig = out.saved["fig2_modes_complex_plane.png"]
    kinds = {ln.get_gid().split(":")[-1]: ln for ln in tf.by_gid(fig, "component:gs-a", Line2D)}
    for k in ("matched_level_dependent", "unlisted_level_dependent", "bh_like_level_dependent"):
        assert (kinds[k].get_marker(), kinds[k].get_fillstyle()) == figures.KIND[k][:2]
    assert "bh_like" not in kinds
    txt = tf.joined(fig)
    for k in ("matched_level_dependent", "unlisted_level_dependent", "bh_like_level_dependent"):
        assert " ".join(figures.KIND[k][3].split()) in txt
    assert "SEEN_LEVEL_DEPENDENT): decides nothing" in txt and "cavity pole undecided" in txt
    assert "Re level differences 0.0001/1e-08/1e-08" in txt and "absent" not in txt.lower()
    ld = figures.STATUS["fig2_modes_complex_plane.png"]["level_dependent"]
    assert ld == ["GS 0.44: BH-ringing residual comparison LEVEL_DEPENDENT",
                  "GS 0.44 component 10: SEEN_LEVEL_DEPENDENT (GS-ld)",
                  "GS 0.44 component 11: ROOT_FOUND_LEVEL_DEPENDENT"]
    assert len({v[:2] for v in figures.KIND.values()}) == len(figures.KIND)


def _dashes(lc):
    return len(lc.get_linestyle()[0][1] or [])


def test_fig7_decay_time_on_the_levels(out, fresh):
    sig = tf.make_sig()
    sig["entries"]["gs-a"]["class"]["trapping"].update(
        slowest_over_bh_decay_time_sigma=0.01, lifetime_refinement_mode="LEVELS",
        slowest_over_bh_decay_time_levels=[1.40, 1.45, 1.397], lifetime_level_states=["UNRESOLVED", "LONG_LIVED",
                                                                                   "UNRESOLVED"])
    figures.fig_trends(tf.make_lib(), sig)
    fig = out.saved["fig7_trends.png"]
    (bar,) = tf.by_gid(fig, "trend_unc:gs-a", LineCollection)
    assert _dashes(bar) == 4                                                   # dash-dot: the other terms only
    seg = bar.get_segments()[0]
    assert seg[1][1] - seg[0][1] == pytest.approx(2 * 0.01 * figures.TAU_BH)
    (lv,) = tf.by_gid(fig, "trend_levels:gs-a", Line2D)
    assert list(lv.get_ydata()) == pytest.approx([x * figures.TAU_BH for x in (1.40, 1.45, 1.397)])
    txt = tf.joined(fig)
    assert "NON_ASYMPTOTIC Im ladder: dash-dot bar = method + controls only" in txt
    assert "changes with resolution: unresolved" in txt
    # (e) a CONVERGED ladder: a solid bar, no level ticks
    sig["entries"]["gs-a"]["class"]["trapping"]["lifetime_refinement_mode"] = "ESTIMATE"
    figures.fig_trends(tf.make_lib(), sig)
    fig = out.saved["fig7_trends.png"]
    assert _dashes(tf.by_gid(fig, "trend_unc:gs-a", LineCollection)[0]) == 0 and not tf.by_gid(fig, "trend_levels")


def test_ctl_z_on_the_levels():
    row = {"difference": [1e-3, 1e-4], "combined_sigma": [1e-4, 1e-4], "refinement_mode": ["LEVELS", "ESTIMATE"],
           "level_differences": {"re": [2e-4, 1.5e-3, 1e-3], "im": None}}
    z, basis = figures._ctl_z(row)
    assert basis == "complete" and z == pytest.approx(1.5e-3 / (K * 1e-4))      # the worst level, not the fine one
    assert figures._ctl_z_levels(row) == pytest.approx([2e-4 / 3e-4, 1.5e-3 / 3e-4, 1e-3 / 3e-4])
    # (d) a LEVELS axis without its levels, an unknown sigma; a row recorded without a mode whose ladders are not all
    # CONVERGED (its sigma may hold a descriptive spread)
    assert figures._ctl_z({**row, "level_differences": {"re": None, "im": None}}) == (None, None)
    assert figures._ctl_z({**row, "combined_sigma": [None, 1e-4]}) == (None, None)
    legacy = {"difference": [1e-3, 1e-4], "combined_sigma": [1e-4, 1e-4],
              "ladders": {"e0": {"re": {"state": "NON_ASYMPTOTIC"}, "im": {"state": "CONVERGED"}},
                          "control": {"re": {"state": "CONVERGED"}, "im": {"state": "CONVERGED"}}}}
    assert figures._ctl_z(legacy) == (None, None)
    # (e) an all-CONVERGED row (with or without a recorded mode): max |d| / (K_SIG sigma), as before
    legacy["ladders"]["e0"]["re"]["state"] = "CONVERGED"
    est = {**legacy, "refinement_mode": ["ESTIMATE", "ESTIMATE"]}
    assert figures._ctl_z(legacy) == figures._ctl_z(est) == (pytest.approx(1e-3 / (K * 1e-4)), "complete")
    assert figures._ctl_z_levels(est) is None
    # within the known terms: their own modes and levels
    kt = {"difference": [1e-3, 1e-4], "combined_sigma": None,
          "known_terms": {"combined_sigma": [1e-4, 1e-4], "refinement_mode": ["LEVELS", "ESTIMATE"],
                          "level_differences": {"re": [1e-5, 1e-5, 1e-5], "im": None}}}
    assert figures._ctl_z(kt) == (pytest.approx(1e-4 / (K * 1e-4)), "known terms only")


def test_fig8_level_dependent_row(out, fresh):
    sig = tf.make_sig()
    ctl = tf.make_controls()
    row = {"e0": [0.44, -0.06], "category": "object_pole", "state": "LEVEL_DEPENDENT", "difference": [1e-3, 1e-4],
           "combined_sigma": [1e-4, 1e-4], "refinement_mode": ["LEVELS", "ESTIMATE"],
           "level_differences": {"re": [2e-4, 1.5e-3, 1e-3], "im": None}, "controls_basis": ["ASSESSED", "ASSESSED"]}
    ctl["rows"]["GS@S3"]["poles"] = [row]
    ctl["rows"]["GS@S3"]["control_floor_L"] = {"state": COMPLETE}
    tf.write(out.results / "signatures.json", sig)
    tf.write(out.results / "controls.json", ctl)
    figures.fig_controls(None, sig)
    fig = out.saved["fig8_controls.png"]
    (pt,) = tf.by_gid(fig, "row:GS@S3:object_pole:LEVEL_DEPENDENT:e00", Line2D)
    assert (pt.get_marker(), pt.get_fillstyle()) == figures.CTL_STATE["LEVEL_DEPENDENT"]
    assert pt.get_color() != figures.WARN                                     # it decides nothing
    assert pt.get_ydata()[0] == pytest.approx(1.5e-3 / (K * 1e-4))
    (span,) = tf.by_gid(fig, "row:GS@S3:object_pole:LEVEL_DEPENDENT:e00:levels", LineCollection)
    seg = span.get_segments()[0]
    assert [seg[0][1], seg[1][1]] == pytest.approx([2e-4 / 3e-4, 1.5e-3 / 3e-4])
    txt = tf.joined(fig)
    assert " ".join(figures.CTL_STATE_READING["LEVEL_DEPENDENT"].split()) in txt
    assert "the comparison changes with resolution: decides nothing; atlas CTL-1 UNTESTED" in txt
    assert "DESCRIPTIVE" not in txt and "absent" not in txt.lower()
    assert figures.STATUS["fig8_controls.png"]["level_dependent"] == [
        "GS@S3 object_pole e00 0.4400-0.0600i: LEVEL_DEPENDENT"]
    assert atlas._ctl_pole_clause("x", row, COMPLETE)["status"] == UNT      # the atlas decides nothing either


_FULL = {"local_support_state": "SUPPORTED", "present_in_all_constructions": True, "peak_over_local_uncertainty": 276.0,
         "local_uncertainty_at_peak_over_A_ref": {"refinement": 1e-9, "construction": 2e-9, "start": 1e-10,
                                                  "independent": 1e-10, "interpolation": 1e-12, "noncausal_floor": 1e-9}}
_LV = {**_FULL, "local_refinement_mode": "LEVELS", "peak_over_local_uncertainty": None,
       "local_uncertainty_at_peak_over_A_ref": {**_FULL["local_uncertainty_at_peak_over_A_ref"], "refinement": None}}
_EST = {**_FULL, "local_refinement_mode": "ESTIMATE", "local_refinement_state": "CONVERGED"}
SUPPORT_CASES = {             # (packet record, supported as atlas QH-3 reads it)
    "CONVERGED local ladder (ESTIMATE)": ({"supported": True, **_EST}, True),
    "older layout, CONVERGED local ladder": ({"supported": True, **_FULL, "local_refinement_state": "CONVERGED"},
                                             True),
    # re-audit ITEM1-F5: the stored flag of an ESTIMATE packet is read only with the numbers that make it
    "ESTIMATE, stored supported, peak / u below K_FLOOR": ({"supported": True, **_EST,
                                                           "peak_over_local_uncertainty": 2.0}, False),
    "ESTIMATE, stored supported, a local term unknown": (
        {"supported": True, **_EST, "local_uncertainty_at_peak_over_A_ref": {
            **_FULL["local_uncertainty_at_peak_over_A_ref"], "interpolation": None}}, False),
    "ESTIMATE, stored supported, not in every construction": ({"supported": True, **_EST,
                                                              "present_in_all_constructions": False}, False),
    "ESTIMATE, stored supported, support state not SUPPORTED": ({"supported": True, **_EST,
                                                                "local_support_state": "NOT_SUPPORTED"}, False),
    "LEVELS, every level at K_FLOOR or above": ({"supported": True, **_LV,
                                                 "peak_over_local_uncertainty_levels": [40.0, 45.0, 50.0]}, True),
    "LEVELS, a level below K_FLOOR": ({"supported": True, **_LV,
                                       "peak_over_local_uncertainty_levels": [5.0, 45.0, 50.0]}, False),
    "LEVELS, a level unknown": ({"supported": True, **_LV, "peak_over_local_uncertainty_levels": [None, 45.0, 50.0]},
                                False),
    "older layout, NON_ASYMPTOTIC local ladder": ({"supported": True, "local_refinement_state": "NON_ASYMPTOTIC"},
                                                  False),
    "stored supported, support LEVEL_DEPENDENT": ({"supported": True, **_LV, "local_support_state": "LEVEL_DEPENDENT",
                                                   "peak_over_local_uncertainty_levels": [5.0, 45.0, 50.0]}, False),
    "LEVEL_DEPENDENT": ({"supported": False, **_LV, "local_support_state": "LEVEL_DEPENDENT",
                         "peak_over_local_uncertainty_levels": [5.0, 45.0, 50.0],
                         "reason": "peak / local uncertainty on the levels changes with resolution"}, False),
    "not supported": ({"supported": False, "reason": "peak below 10x the local uncertainty"}, False)}


@pytest.mark.parametrize("case", sorted(SUPPORT_CASES))
def test_fig9_support_is_the_atlas_reading(case):
    # (a) a stored 'supported' that rests on a descriptive spread, or that its own levels do not show, is not drawn as
    # supported and its forward prediction is not judged; (b)/(e) a support shown on every level or on a CONVERGED
    # local ladder is; (c) a support test that changes with resolution decides nothing (oracle: atlas._qh_support)
    rec, want = SUPPORT_CASES[case]
    p = {"index": 2, "window": [440.0, 590.0], "amplitude_over_A_ref": 1e-5, "amplitude_uncertainty_over_A_ref": None,
         "forward_prediction": {"status": "PASS", "max_mismatch_levels": [0.03] * 3, "uses_data_before_M": 440.0,
                                "max_mismatch_method": 0.001, "basis": "REFINEMENT_ONLY"},
         **rec}
    ok, note = figures.qh_support(p)
    assert ok == atlas._qh_support(p)[0] == want
    assert note == atlas._qh_support(p)[1].strip()[1:-1] if atlas._qh_support(p)[1] else note == ""
    assert figures._pk_row(p).split()[2] == ("yes" if want else "no")
    fp = figures.fp_status_text(p)
    assert fp.startswith("PASS (REFINEMENT_ONLY) 0.03") if want else fp == "not judged (packet not supported)"
    why = figures._support_reason(p)
    if want:
        assert why is None
    elif rec["supported"] is True:
        assert why.startswith("stored as supported, not used by atlas QH-3 (") and note in why
    else:
        assert why.startswith(rec["reason"]) and (not note or why.endswith(f"; {note}"))


def test_fig9_level_dependent_support_is_listed(out, fresh, monkeypatch, cheap_qh):
    # (c) a packet whose support test changes with resolution: hollow, its forward prediction not judged, its reason
    # noted, and listed under level_dependent in figures_status
    monkeypatch.setattr(qhlong, "_load", tf._fake_load())
    lng = tf.make_qh_long()
    rec, _ = SUPPORT_CASES["LEVEL_DEPENDENT"]
    lng["packets"][1].update(rec)
    tf.write(out.results / "qh_long_packets.json", lng)
    figures.fig_qh_long(None, tf.make_sig())
    fig = out.saved["fig9_qh_long.png"]
    (mk,) = tf.by_gid(fig, "packet2:unsupported", Line2D)
    assert mk.get_fillstyle() == "none"
    txt = tf.joined(fig)
    assert ("packet 2 not supported: peak / local uncertainty on the levels changes with resolution; the support test, "
            "made on each refinement level of a NON_ASYMPTOTIC local ladder, changes with resolution: not decisive") in txt
    assert "FP not judged (packet not supported)" in txt and "absent" not in txt.lower()
    assert figures.STATUS["fig9_qh_long.png"]["level_dependent"] == ["packet 2: local support LEVEL_DEPENDENT"]
    # (e) the record without it: nothing listed
    tf.write(out.results / "qh_long_packets.json", tf.make_qh_long())
    figures.fig_qh_long(None, tf.make_sig())
    assert figures.STATUS["fig9_qh_long.png"]["level_dependent"] == []


def test_fig9_packet_on_the_levels(out, fresh, monkeypatch, cheap_qh):
    monkeypatch.setattr(qhlong, "_load", tf._fake_load())
    lng = tf.make_qh_long()
    p = lng["packets"][0]
    p.update(amplitude_refinement_mode="LEVELS", amplitude_levels_over_A_ref=[1.1e-3, 1.05e-3, 1e-3],
             local_refinement_mode="LEVELS", local_support_state="SUPPORTED",
             peak_over_local_uncertainty_levels=[40.0, 45.0, 50.0])
    p["observables"]["t_peak"].update(refinement_mode="LEVELS", refinement={"levels": [325.1, 325.05, 325.0]})
    tf.write(out.results / "qh_long_packets.json", lng)
    figures.fig_qh_long(None, tf.make_sig())
    fig = out.saved["fig9_qh_long.png"]
    assert _dashes(tf.by_gid(fig, "packet1:yerr", LineCollection)[0]) == 4
    assert _dashes(tf.by_gid(fig, "packet1:xerr", LineCollection)[0]) == 4
    (al,) = tf.by_gid(fig, "packet1:amp_levels", Line2D)
    assert list(al.get_ydata()) == pytest.approx([1.1e-3, 1.05e-3, 1e-3])
    (tl,) = tf.by_gid(fig, "packet1:t_levels", Line2D)
    assert list(tl.get_xdata()) == pytest.approx([325.1, 325.05, 325.0])
    txt = tf.joined(fig)
    assert "packet 1: amplitude ladder NON_ASYMPTOTIC: dash-dot bar = the other terms only" in txt
    assert "+- 1e-08 L" in txt and "L: a NON_ASYMPTOTIC refinement ladder (LEVELS)" in txt
    assert "local support SUPPORTED" in txt and "absent" not in txt.lower()
    # (e) CONVERGED ladders (no mode LEVELS): solid bars, no level ticks, no L mark or key
    tf.write(out.results / "qh_long_packets.json", tf.make_qh_long())
    figures.fig_qh_long(None, tf.make_sig())
    fig = out.saved["fig9_qh_long.png"]
    assert _dashes(tf.by_gid(fig, "packet1:yerr", LineCollection)[0]) == 0
    assert _dashes(tf.by_gid(fig, "packet1:xerr", LineCollection)[0]) == 0
    assert not tf.by_gid(fig, "packet1:amp_levels") and not tf.by_gid(fig, "packet1:t_levels")
    txt = tf.joined(fig)
    assert "+- 1e-08 L" not in txt and "L: a NON_ASYMPTOTIC refinement ladder" not in txt


def test_qh2_forward_prediction_reports_its_levels(cat):
    """A LEVELS dt or amplitude ratio has an uncertainty from the other terms only: its value on each refinement level
    is reported beside it (clause value and numbers), and a level that is missing is never filled in."""
    sig = ta.make_sig()
    q = sig["entries"]["qh-EplM-1e+08-E0"]
    q["pulses"] = ta.pulses(2)
    lv = [{"dt": 0.13646763, "amplitude_ratio": 0.99824439}, {"dt": 0.13646766, "amplitude_ratio": 0.99824440},
          {"dt": 0.13646767, "amplitude_ratio": 0.99824440}]
    q["qh_loop"]["forward_prediction"] = {"status": "PASS", "basis": "COMPLETE", "max_mismatch_levels": [0.03] * 3,
                                          "max_mismatch_controls": 1e-5, "dt": 0.13646767, "uncertainty_dt": 0.17,
                                          "refinement_mode_dt": "LEVELS", "amplitude_ratio": 0.9982444,
                                          "refinement_mode_amplitude_ratio": "LEVELS", "levels": lv}
    c = ta.run(sig)["QH-2"]
    val = ta.one(c, "forward prediction of the second packet")["value"]
    assert val["dt_levels"] == [0.13646763, 0.13646766, 0.13646767]
    assert val["amplitude_ratio_levels"] == [0.99824439, 0.99824440, 0.99824440]
    assert c["numbers"]["qh-EplM-1e+08-E0"]["forward_prediction"]["dt_levels"] == val["dt_levels"]
    lv[1]["dt"] = None
    val = ta.one(ta.run(sig)["QH-2"], "forward prediction of the second packet")["value"]
    assert val["dt_levels"] is None and val["amplitude_ratio_levels"] is not None
