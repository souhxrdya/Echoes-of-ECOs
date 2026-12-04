"""One rule for decisions on laddered quantities in signatures.py, warnings_.py, measures.py and qhlong.py
(evidence.decide): a NON_ASYMPTOTIC sigma_num is a descriptive level spread, kept in every record and never an
uncertainty in a decision.  Every ladder CONVERGED: the fine value with the other terms plus the Richardson-type
estimates (ESTIMATE, as before); a ladder NON_ASYMPTOTIC: the quantity recomputed on each refinement level and decided
with the other terms alone (LEVELS), LEVEL_DEPENDENT when the levels disagree; an UNQUANTIFIED ladder or an unknown
other term decides nothing.

Per converted site: (a) an inflated descriptive spread no longer drives the decision (it used to hide a difference,
pass a test, or hold back a decision every level makes); (b) a negligible spread gives the same decision through the
levels; (c) a decision that changes with resolution decides nothing; (d) an UNQUANTIFIED ladder or an unknown term
decides nothing; (e) every ladder CONVERGED: the decision made before.  Synthetic inputs only; the "old" helpers below
restate the rules as they were before this change, for comparison.
"""
import math
import types
import unittest
from unittest import mock

import numpy as np

from eco_signatures import evidence, measures, qhlong, ringing, rules, signatures
from eco_signatures import warnings_ as warn

K = rules.K_SIG
NA, CV, UQ = evidence.NON_ASYMPTOTIC, evidence.CONVERGED, evidence.UNQUANTIFIED


def conv(v, eps, p=2.0):
    """Three levels converging at order p towards v (differences 2^p smaller per level): a CONVERGED ladder at p."""
    return [v + eps, v + eps * 2.0 ** -p, v + eps * 4.0 ** -p]


def flat(v, eps):
    """(v, v + eps, v): differences that do not decrease, a NON_ASYMPTOTIC ladder whose spread eps is descriptive."""
    return [v, v + eps, v]


def state_of(levels, p=2.0):
    return evidence.scalar_uncertainty(levels, p).state


# ------------------------------------------------------------------ signatures._bh_compare (BHQ-1 input)
def component(re_levels, im_levels, meth=(1e-7, 1e-7), p=2.0):
    """A stable ringing component as ringing.extract reports it: a(T_REF)/A_ref on the fine level, the ladders of its
    real and imaginary parts (ringing._graded, roundoff referred to |a|) and its method terms."""
    fine = [x for x in (re_levels[2], im_levels[2])]
    scale = abs(complex(*fine))
    return {"a190_over_A_ref": fine, "a190_re": ringing._graded(re_levels, p, scale).as_dict(),
            "a190_im": ringing._graded(im_levels, p, scale).as_dict(), "a190_sigma_method": list(meth)}


BH = component(conv(0.5, 1e-9), conv(0.0, 1e-9))                     # the BH reference: all ladders CONVERGED
CTL = {"state": "ASSESSED", "n_controls": 2, "per_control": {"c1": 5e-8, "c2": 5e-8}, "lost": [], "sum_abs": 1e-7}
NO_CTL = {"state": "NOT_ASSESSED", "reason": "synthetic: none", "sum_abs": None}
ITP = {"state": "ASSESSED", "residual": 0.0, "bh_reference": 0.0, "sum_abs": 0.0}     # re-audit I2-F4 (0: no shift)
U_OTHER = 4e-7 + 1e-7                                                # method terms of both components + controls


def residual(re_levels, **kw):
    return component(re_levels, conv(0.0, 1e-9), **kw)


def old_bh(r_c, b_c, ctl):
    """The comparison as made before: every sigma_num, descriptive or not, added to the uncertainty."""
    s = complex(*r_c["a190_over_A_ref"]) + complex(*b_c["a190_over_A_ref"])
    num = [c[k]["sigma_num"] for c in (r_c, b_c) for k in ("a190_re", "a190_im")]
    meth = [x for c in (r_c, b_c) for x in c["a190_sigma_method"]]
    u_ref = evidence.combine(*num, *meth)
    u = evidence.combine(u_ref, ctl["sum_abs"]) if ctl.get("sum_abs") is not None else None
    uu = u if u is not None else u_ref
    return signatures.minus_bh_state(abs(s), abs(complex(*b_c["a190_over_A_ref"])), uu), uu


class BHCompareLevels(unittest.TestCase):
    def test_a_inflated_spread_no_longer_hides_a_difference(self):
        r = residual(flat(-0.5 + 2e-3, 1e-2))                     # |s| = 2e-3 on every level, spread 1e-2
        self.assertEqual(r["a190_re"]["state"], NA)
        self.assertEqual(old_bh(r, BH, CTL)[0], "UNINFORMATIVE")    # the spread as an uncertainty hid it
        c = signatures._bh_compare(r, BH, CTL, ITP)
        self.assertEqual((c["state"], c["refinement_mode"], c["basis"]), ("DIFFERENT", evidence.LEVELS, "COMPLETE"))
        self.assertEqual(c["level_states"], ["DIFFERENT"] * 3)
        self.assertAlmostEqual(c["uncertainty"], U_OTHER, delta=1e-18)       # method + controls, no spread
        self.assertAlmostEqual(c["uncertainty_refinement_method"], 4e-7, delta=1e-18)
        lad = c["refinement_ladders"]["residual_re"]                         # the spread stays in the record
        self.assertEqual((lad["state"], lad["sigma_kind"]), (NA, "DESCRIPTIVE_SPREAD"))
        self.assertAlmostEqual(lad["sigma_num"], 1e-2, delta=1e-15)
        self.assertEqual(len(c["abs_sum_levels"]), 3)
        self.assertAlmostEqual(c["abs_sum_levels"][1], 1.2e-2, delta=1e-8)

    def test_a_inflated_spread_no_longer_blocks_a_match_every_level_shows(self):
        r = residual(flat(-0.5 + 1e-4, 2e-4))                     # |s_l| <= 3e-4 < tolerance 5e-4 on every level
        self.assertEqual(old_bh(r, BH, CTL)[0], "UNINFORMATIVE")
        c = signatures._bh_compare(r, BH, CTL, ITP)
        self.assertEqual((c["state"], c["level_states"]), ("MINUS_BH", ["MINUS_BH"] * 3))
        for a, tol in zip(c["abs_sum_levels"], c["tolerance_levels"]):
            self.assertLessEqual(a, tol)

    def test_b_negligible_spread_same_decision_through_the_levels(self):
        cases = ((flat(-0.5 + 1e-4, 1e-9), (1e-7, 1e-7), "MINUS_BH"),
                 (flat(-0.5 + 2e-3, 1e-9), (1e-7, 1e-7), "DIFFERENT"),
                 (flat(-0.5 + 1e-4, 1e-9), (1e-4, 1e-4), "UNINFORMATIVE"))       # method terms too large to decide
        for re_levels, meth, want in cases:
            r = residual(re_levels, meth=meth)
            self.assertEqual(r["a190_re"]["state"], NA)
            c = signatures._bh_compare(r, BH, CTL, ITP)
            self.assertEqual(c["refinement_mode"], evidence.LEVELS)
            self.assertEqual(c["state"], want)
            self.assertEqual(old_bh(r, BH, CTL)[0], want)

    def test_c_level_dependent_comparison_decides_nothing(self):
        r = residual([-0.5 + 2e-3, -0.5 + 1e-4, -0.5 + 1e-4])        # DIFFERENT on the coarse level only
        self.assertEqual(r["a190_re"]["state"], NA)
        c = signatures._bh_compare(r, BH, CTL, ITP)
        self.assertEqual(c["state"], evidence.LEVEL_DEPENDENT)
        self.assertEqual(c["level_states"], ["DIFFERENT", "MINUS_BH", "MINUS_BH"])
        self.assertNotIn(c["state"], ("MINUS_BH", "DIFFERENT"))
        # without controls the same levels are decided on the method terms alone (REFINEMENT_ONLY), still undecided
        c = signatures._bh_compare(r, BH, NO_CTL, ITP)
        self.assertEqual((c["state"], c["basis"]), (evidence.LEVEL_DEPENDENT, "REFINEMENT_ONLY"))
        self.assertAlmostEqual(c["uncertainty"], 4e-7, delta=1e-18)

    def test_d_unquantified_ladder_or_unknown_term_decides_nothing(self):
        r = component(conv(-0.5 + 1e-4, 1e-8), [None, 1e-9, 1e-9])        # Im undefined on a level
        self.assertEqual(r["a190_im"]["state"], UQ)
        c = signatures._bh_compare(r, BH, CTL, ITP)
        self.assertEqual((c["state"], c["basis"], c["refinement_mode"]), ("UNQUANTIFIED", "UNQUANTIFIED", None))
        self.assertIsNone(c["uncertainty"])
        self.assertIsNone(c["uncertainty_refinement_method"])
        for meth in ((math.nan, 1e-7), (None, 1e-7)):                       # an unknown method term is never zero
            r = residual(flat(-0.5 + 1e-4, 1e-9), meth=meth)
            c = signatures._bh_compare(r, BH, CTL, ITP)
            self.assertEqual((c["state"], c["basis"]), ("UNQUANTIFIED", "UNQUANTIFIED"))
            self.assertIsNone(c["uncertainty"])

    def test_e_all_converged_as_before(self):
        cases = ((conv(-0.5 + 1e-4, 1e-8), CTL, "MINUS_BH", "COMPLETE"),
                 (conv(-0.5 + 2e-3, 1e-8), CTL, "DIFFERENT", "COMPLETE"),
                 (conv(-0.5 + 1e-4, 1e-2), CTL, "UNINFORMATIVE", "COMPLETE"),      # a large CONVERGED estimate
                 (conv(-0.5 + 1e-4, 1e-8), NO_CTL, "MINUS_BH", "REFINEMENT_ONLY"))
        for re_levels, ctl, want, basis in cases:
            r = residual(re_levels)
            self.assertEqual(r["a190_re"]["state"], CV)
            c = signatures._bh_compare(r, BH, ctl, ITP)
            old_state, old_u = old_bh(r, BH, ctl)
            self.assertEqual((c["state"], old_state), (want, want))
            self.assertEqual((c["refinement_mode"], c["basis"]), (evidence.ESTIMATE, basis))
            self.assertAlmostEqual(c["uncertainty"], old_u, delta=1e-12 * old_u)   # summation order only
            self.assertNotIn("abs_sum_levels", c)
            self.assertIsNone(c.get("level_states"))


# ------------------------------------------------------------------ signatures: loop-delay test rows
TAU, S_TAU = 100.0, 0.1


def spacing(levels, meth=0.1, p=2.0):
    """A pulses spacing ladder: the scalar ladder of the three levels' spacings, the fine value and its method term."""
    return evidence.scalar_uncertainty(levels, p).as_dict() | {"value": levels[2], "value_crest": levels[2],
                                                               "sigma_method": meth}


def old_loop(sp, tau, s_tau, c):
    """(status, uncertainty, refinement-and-method-only status) as decided before: sigma_num always added."""
    def dec(u, d):
        if u is None:
            return "NOT_RUN"
        if K * u > rules.LOOP_TEST_MAX_REL_TOL * tau:
            return "UNINFORMATIVE"
        return "PASS" if abs(d) <= K * u else "FAIL"
    u_ref = evidence.combine(sp["sigma_num"], sp["sigma_method"], s_tau)
    u = evidence.combine(u_ref, c)
    d = sp["value"] - tau
    return dec(u, d), u, dec(u_ref, d)


class LoopDelayLevels(unittest.TestCase):
    def test_a_inflated_spread_no_longer_passes_a_spacing(self):
        sp = spacing([104.0, 102.0, 104.0])                 # 2-4 M off the delay on every level; spread 2 M
        self.assertEqual(sp["state"], NA)
        self.assertEqual(old_loop(sp, TAU, S_TAU, 0.1)[0], "PASS")
        row = signatures._loop_delay_row(sp, TAU, S_TAU, 0.1, 0.0)
        self.assertEqual((row["status"], row["refinement_mode"]), ("FAIL", evidence.LEVELS))
        self.assertEqual(row["level_states"], ["FAIL"] * 3)
        self.assertEqual(row["difference_levels"], [4.0, 2.0, 4.0])
        self.assertAlmostEqual(row["uncertainty"], 0.3, delta=1e-12)          # method + loop spread + controls
        self.assertEqual((row["sigma_num"], row["sigma_kind"]), (2.0, "DESCRIPTIVE_SPREAD"))   # kept as a record
        self.assertEqual(row["status_refinement_method_only"], "FAIL")
        status, ld = signatures._loop_aggregate([row])
        self.assertEqual((status, ld), ("FAIL", []))

    def test_b_negligible_spread_same_status_through_the_levels(self):
        for levels, want in ((flat(100.2, 1e-6), "PASS"), (flat(102.0, 1e-6), "FAIL")):
            sp = spacing(levels)
            self.assertEqual(sp["state"], NA)
            row = signatures._loop_delay_row(sp, TAU, S_TAU, 0.1, 0.0)
            old, _, old_rm = old_loop(sp, TAU, S_TAU, 0.1)
            self.assertEqual((row["status"], old), (want, want))
            self.assertEqual(row["status_refinement_method_only"], old_rm)
            self.assertEqual(row["refinement_mode"], evidence.LEVELS)

    def test_c_level_dependent_row_makes_the_test_not_run(self):
        sp = spacing([101.0, 100.2, 100.25], meth=0.05)    # 1 M off on the coarse level, within K_SIG u on the others
        self.assertEqual(sp["state"], NA)
        row = signatures._loop_delay_row(sp, TAU, S_TAU, 0.05, 0.0)
        self.assertEqual(row["status"], evidence.LEVEL_DEPENDENT)
        self.assertEqual(row["level_states"], ["FAIL", "PASS", "PASS"])
        ok = signatures._loop_delay_row(spacing(conv(100.2, 0.4)), TAU, S_TAU, 0.1, 0.0)
        self.assertEqual(ok["status"], "PASS")
        self.assertEqual(signatures._loop_aggregate([ok, row]), ("NOT_RUN", [1]))

    def test_aggregate_order(self):
        rows = lambda *s: [{"status": x} for x in s]
        agg = signatures._loop_aggregate
        self.assertEqual(agg(rows("PASS", "PASS")), ("PASS", []))
        self.assertEqual(agg(rows("PASS", "UNINFORMATIVE")), ("UNINFORMATIVE", []))
        self.assertEqual(agg(rows("UNINFORMATIVE", "LEVEL_DEPENDENT")), ("NOT_RUN", [1]))
        self.assertEqual(agg(rows("NOT_RUN", "PASS")), ("NOT_RUN", []))
        self.assertEqual(agg(rows("LEVEL_DEPENDENT", "FAIL")), ("FAIL", [0]))

    def test_d_unquantified_ladder_or_unknown_term_is_not_run(self):
        sp = spacing([None, 100.2, 100.2])
        self.assertEqual(sp["state"], UQ)
        row = signatures._loop_delay_row(sp, TAU, S_TAU, 0.1, 0.0)
        self.assertEqual((row["status"], row["status_refinement_method_only"]), ("NOT_RUN", "NOT_RUN"))
        self.assertIsNone(row["uncertainty"])
        sp = spacing(flat(100.2, 1e-6))
        row = signatures._loop_delay_row(sp, TAU, S_TAU, None, 0.0)          # controls term unknown: never zero
        self.assertEqual((row["status"], row["status_refinement_method_only"]), ("NOT_RUN", "PASS"))
        row = signatures._loop_delay_row(spacing(flat(100.2, 1e-6), meth=None), TAU, S_TAU, 0.1, 0.0)
        self.assertEqual((row["status"], row["status_refinement_method_only"]), ("NOT_RUN", "NOT_RUN"))

    def test_e_all_converged_as_before(self):
        for levels, tau, want in ((conv(100.2, 0.4), TAU, "PASS"), (conv(102.0, 0.4), TAU, "FAIL"),
                                  (conv(1.2, 0.4), 1.0, "UNINFORMATIVE")):
            sp = spacing(levels)
            self.assertEqual(sp["state"], CV)
            row = signatures._loop_delay_row(sp, tau, S_TAU, 0.1, 0.0)
            old, old_u, old_rm = old_loop(sp, tau, S_TAU, 0.1)
            self.assertEqual((row["status"], old), (want, want))
            self.assertEqual(row["status_refinement_method_only"], old_rm)
            self.assertEqual(row["refinement_mode"], evidence.ESTIMATE)
            self.assertAlmostEqual(row["uncertainty"], old_u, delta=1e-12 * old_u)
            self.assertIsNone(row["level_states"])

    def test_qh_test_end_to_end(self):
        entry = types.SimpleNamespace(model="QH")

        def sig(second):
            return {"pulses": {"search_state": "COMPLETED", "n_separated": 3, "dominant_omega_L": 0.3,
                               "spacings": [spacing(conv(100.2, 0.4), meth=0.05), second],
                               "controls": {"state": "ASSESSED", "sum_abs_dt": [0.02, 0.03, 0.01]},
                               "interpolation": {"state": "ASSESSED", "abs_dt": [0.001, 0.002, 0.0]}},
                    "qh_loop": {"identity_check": {"loop_weighted_tau": TAU, "loop_tau_dispersion": S_TAU}}}
        out = signatures._loop_delay_test(entry, sig(spacing([101.0, 100.2, 100.25], meth=0.05)))
        self.assertEqual((out["status"], out["level_dependent_rows"]), ("NOT_RUN", [1]))
        self.assertAlmostEqual(out["rows"][0]["sigma_controls"], 0.05, delta=1e-15)      # packets 1 and 2
        self.assertAlmostEqual(out["rows"][1]["sigma_controls"], 0.04, delta=1e-15)      # packets 2 and 3
        self.assertAlmostEqual(out["rows"][0]["sigma_interp"], 0.003, delta=1e-15)       # re-audit I2-F4
        self.assertAlmostEqual(out["rows"][1]["sigma_interp"], 0.002, delta=1e-15)
        self.assertEqual(out["interp_state"], "ASSESSED")
        self.assertEqual([r["status"] for r in out["rows"]], ["PASS", evidence.LEVEL_DEPENDENT])
        out = signatures._loop_delay_test(entry, sig(spacing([104.0, 102.0, 104.0], meth=0.05)))
        self.assertEqual((out["status"], out["level_dependent_rows"]), ("FAIL", []))


# ------------------------------------------------------------------ warnings_: BH_DEFICIT follow-ups
T = np.arange(0.0, 520.05, 0.1)
N_L = int(evidence.window_mask(T, "L").sum())
F0, FE = rules.DEFICIT_F0, rules.DEFICIT_FE


class FakeEv(types.SimpleNamespace):
    @property
    def quantified(self):
        return self.state in ("COMPLETE", "REFINEMENT_ONLY")


def fake_windows(e_l2=1e-4, pr_state="COMPLETE"):
    """COMPLETE floors: the residual's L2 floor in L is e_l2 (r_l2 = 1, so the f_0 floor term is ~e_l2)."""
    def we(entry, name, bounds=None, signal="res"):
        if signal == "res":
            return FakeEv(state="COMPLETE", e_rms=e_l2 / math.sqrt(N_L), signal_rms=1.0, resolved=True)
        st = pr_state if (signal == "bh" and name == "PR") else "COMPLETE"
        return FakeEv(state=st, e_rms=1e-9, signal_rms=1.0, resolved=True)
    return we


def fake_levels(f0s, fews=(0.0, 0.0, 0.0)):
    """Level values of the follow-up scalars: f_0 and the whole-residual delayed-copy fraction f_E_whole."""
    def dl(entry, m, level):
        f0, few = f0s[level], fews[level]
        rem = None if f0 is None else 1.0 - f0
        return {"kappa": 0.3, "f_0": f0, "c_0": -0.7, "remainder_fraction": rem,
                "f_E_of_remainder": None if rem is None else few / rem, "f_E_whole": None if rem is None else few,
                "best_delay": 150.0, "remainder_rms": 1e-3, "r_l2": 1.0, "b_l2": 1.0, "copy_l2": 1.0}
    return dl


def deficit(f0s, fews=(0.0, 0.0, 0.0), **kw):
    e = types.SimpleNamespace(t=T, declared_order={"residual": 2.0})
    with mock.patch.object(warn, "window_evidence", fake_windows(**kw)), \
            mock.patch.object(warn, "_deficit_level", fake_levels(f0s, fews)):
        return warn.bh_deficit(e, "L")


def old_side(levels, floor, thr, p=2.0):
    """The follow-up decision as made before: floor term + sigma_num (whatever its state) as the uncertainty."""
    ev = evidence.scalar_uncertainty(levels, p)
    if floor is None:
        return None
    s = ev.sigma + floor if ev.sigma is not None else (floor if ev.reason.startswith("LEVELS_INDISTINGUISHABLE")
                                                       else None)
    if s is None:
        return None
    if all(x >= thr for x in levels) and levels[2] - K * s >= thr:
        return warn.ABOVE
    if all(x < thr for x in levels) and levels[2] + K * s < thr:
        return warn.BELOW
    return "OTHER"


class DeficitFollowUpLevels(unittest.TestCase):
    def test_a_inflated_spread_no_longer_holds_back_the_follow_up(self):
        # f_0 is far above 1/2 on every level; the spread 0.2 (descriptive) used to make it straddle (RAISED)
        lv = [0.95, 0.75, 0.95]
        self.assertEqual(state_of(lv), NA)
        self.assertEqual(old_side(lv, 1e-4, F0), "OTHER")
        d = deficit(lv)
        self.assertEqual(d["state"], "CONFIRMED", d["reason"])
        self.assertEqual((d["f_0_refinement_mode"], d["f_0_level_states"]), (evidence.LEVELS, [warn.ABOVE] * 3))
        self.assertEqual(d["f_0_uncertainty"], d["f_0_floor_term"])             # the floor term alone
        self.assertEqual(d["f_0_evidence"]["sigma_kind"], "DESCRIPTIVE_SPREAD")   # the spread stays in the record
        self.assertAlmostEqual(d["f_0_evidence"]["sigma_num"], 0.2, delta=1e-12)
        # and in the clearing branch: f_0 below 1/2 on every level, a delayed copy above 1/2 on every level
        d = deficit([0.05, 0.25, 0.05], fews=[0.8, 0.6, 0.8])
        self.assertEqual(old_side([0.05, 0.25, 0.05], 1e-4, F0), "OTHER")
        self.assertEqual(d["state"], "CLEARED", d["reason"])
        self.assertEqual((d["f_0_decision"], d["f_E_whole_decision"]), (warn.BELOW, warn.ABOVE))
        self.assertEqual(d["f_E_whole_refinement_mode"], evidence.LEVELS)
        self.assertEqual(d["f_E_whole_uncertainty"], d["f_E_floor_term"])

    def test_b_negligible_spread_same_decision_through_the_levels(self):
        for lv, floor, want in ((flat(0.9, 1e-7), 1e-4, warn.ABOVE), (flat(0.1, 1e-7), 1e-4, warn.BELOW),
                                (flat(0.5002, 1e-7), 1e-4, warn.STRADDLES)):
            self.assertEqual(state_of(lv), NA)
            f = warn._follow_up(lv, 2.0, floor, F0)
            self.assertEqual((f["side"], f["refinement_mode"]), (want, evidence.LEVELS))
            self.assertEqual(old_side(lv, floor, F0), want if want != warn.STRADDLES else "OTHER")
        self.assertEqual(deficit(flat(0.9, 1e-7))["state"], "CONFIRMED")
        self.assertEqual(deficit(flat(0.9, 1e-7), e_l2=0.2)["state"], "RAISED")        # the floor term decides

    def test_c_level_dependent_follow_up_is_raised(self):
        lv = [0.40, 0.90, 0.92]                                   # below 1/2 on the coarse level only
        self.assertEqual(state_of(lv), NA)
        d = deficit(lv)
        self.assertEqual(d["state"], "RAISED")
        self.assertEqual(d["f_0_decision"], evidence.LEVEL_DEPENDENT)
        self.assertEqual(d["f_0_level_states"], [warn.BELOW, warn.ABOVE, warn.ABOVE])
        self.assertIn("changes with resolution", d["reason"])
        few = [0.27, 0.81, 0.855]                                 # the delayed copy: below 1/2 on the coarse level
        self.assertEqual(state_of(few), NA)
        d = deficit([0.1, 0.1, 0.1], fews=few)
        self.assertEqual((d["state"], d["f_E_whole_decision"]), ("RAISED", evidence.LEVEL_DEPENDENT))
        self.assertIn("changes with resolution", d["reason"])
        self.assertEqual(d["f_E_whole_level_states"], [warn.BELOW, warn.ABOVE, warn.ABOVE])

    def test_d_unquantified_ladder_or_unknown_term_decides_nothing(self):
        d = deficit([None, 0.9, 0.9])                             # undefined on a level
        self.assertEqual(d["state"], "RAISED")
        self.assertIsNone(d["f_0_uncertainty"])
        self.assertIsNone(d["f_0_decision"])
        lv = [0.9, 0.8, 0.72]                                     # LOW_OBSERVED_ORDER: the levels bound nothing
        self.assertEqual(state_of(lv), UQ)
        self.assertEqual(deficit(lv)["state"], "RAISED")
        d = deficit([0.1, 0.1, 0.1], fews=[0.8, 0.8, 0.8], pr_state="REFINEMENT_ONLY")   # copy floor term unknown
        self.assertEqual(d["state"], "RAISED")
        self.assertIsNone(d["f_E_whole_uncertainty"])
        f = warn._follow_up(flat(0.9, 1e-3), 2.0, None, F0)
        self.assertIsNone(f["side"])
        self.assertEqual(f["evidence"]["state"], NA)                   # the record keeps the ladder

    def test_levels_that_agree_to_roundoff_keep_the_floor_term(self):
        d = deficit([0.9, 0.9, 0.9])
        self.assertEqual((d["state"], d["f_0_refinement_mode"]), ("CONFIRMED", warn.INDISTINGUISHABLE))
        self.assertEqual(d["f_0_uncertainty"], d["f_0_floor_term"])
        self.assertGreater(d["f_0_uncertainty"], 0.0)

    def test_e_all_converged_as_before(self):
        floor = 1e-4
        for lv in (conv(0.9, 0.01), conv(0.1, 0.01), conv(0.52, 0.16), conv(0.49, -0.16), conv(0.3, 0.4),
                   conv(0.7, -0.4)):
            self.assertEqual(state_of(lv), CV)
            f = warn._follow_up(lv, 2.0, floor, F0)
            self.assertEqual(f["refinement_mode"], evidence.ESTIMATE)
            new = f["side"] if f["side"] in (warn.ABOVE, warn.BELOW) else "OTHER"
            self.assertEqual(new, old_side(lv, floor, F0), lv)
            ev = evidence.scalar_uncertainty(lv, 2.0)
            self.assertEqual(f["uncertainty"], ev.sigma + floor)          # the same two-term sum, exactly
        d = deficit(conv(0.9, 0.01))
        self.assertEqual((d["state"], d["f_0_refinement_mode"]), ("CONFIRMED", evidence.ESTIMATE))
        self.assertEqual(d["f_0_uncertainty"], d["f_0_evidence"]["sigma_num"] + d["f_0_floor_term"])
        self.assertIsNone(d["f_0_level_states"])
        self.assertEqual(deficit(conv(0.52, 0.16))["state"], "RAISED")
        d = deficit(conv(0.1, 0.01), fews=conv(0.8, 0.01))
        self.assertEqual((d["state"], d["f_E_whole_refinement_mode"]), ("CLEARED", evidence.ESTIMATE))


# ------------------------------------------------------------------ measures.per_level: what sigma_total is
class MeasureRecords(unittest.TestCase):
    @staticmethod
    def entry(vals):
        return types.SimpleNamespace(declared_order={"residual": 2.0}, eco=[None] * 3, bh=[None] * 3, res=list(vals))

    def with_terms(self, vals, sc=1e-3, cs="ASSESSED", si=1e-3, is_="ASSESSED"):
        s = {"sigma_controls": sc, "controls_state": cs, "sigma_interp": si, "interp_state": is_}
        with mock.patch.object(measures, "sensitivity", lambda *a, **k: dict(s)):
            return measures.per_level(self.entry(vals), None, 2.0, g=lambda e, b, r: r)

    def test_kind_of_sigma_total(self):
        for vals, kind in ((conv(1.0, 1e-3), "ESTIMATE"), (flat(1.0, 1e-3), "DESCRIPTIVE"), ([1.0, 1.0, 1.0], None)):
            m = measures.per_level(self.entry(vals), lambda i, v=vals: v[i], 2.0)
            self.assertEqual(m["sigma_total_kind"], kind)
            self.assertIsNone(m["sigma_other"])                      # controls and interpolation not assessed
            self.assertEqual(m["missing"], ["controls", "interpolation"])

    def test_other_term_is_unknown_unless_both_assessed(self):
        self.assertAlmostEqual(self.with_terms(conv(1.0, 1e-3))["sigma_other"], 2e-3, delta=1e-18)
        self.assertIsNone(self.with_terms(conv(1.0, 1e-3), sc=None, cs="NOT_ASSESSED")["sigma_other"])
        self.assertIsNone(self.with_terms(conv(1.0, 1e-3), si=None, is_="NOT_ASSESSED")["sigma_other"])
        self.assertIsNone(self.with_terms(conv(1.0, 1e-3), sc=None, cs="LOST_IN_CONTROL")["sigma_other"])

    def test_a_decision_on_a_measure_uses_its_levels_not_sigma_total(self):
        m = self.with_terms(flat(1.0, 0.5))                  # spread 0.5: descriptive, inside sigma_total
        self.assertEqual((m["state"], m["sigma_total_kind"]), (NA, "DESCRIPTIVE"))
        within, target = evidence.within_rule(), 1.2
        self.assertEqual(within(m["value"] - target, m["sigma_total"]), evidence.WITHIN)   # the old reading
        d = evidence.decide(within, m["value"] - target, m["sigma_other"], [m], [x - target for x in m["levels"]])
        self.assertEqual((d["state"], d["refinement_mode"]), (evidence.BEYOND, evidence.LEVELS))
        m = self.with_terms(conv(1.0, 1e-3))                 # CONVERGED: sigma_other + sigma_num is sigma_total
        d = evidence.decide(within, m["value"] - 1.0, m["sigma_other"], [m])
        self.assertEqual(d["refinement_mode"], evidence.ESTIMATE)
        self.assertAlmostEqual(d["uncertainty"], m["sigma_total"], delta=1e-15)


# ------------------------------------------------------------------ qhlong: totals, ratios, spacings, local support
OTHERS = [1e-3, 2e-3, 1e-3, 5e-4, 5e-4]          # construction, start, independent, interpolation, method


def packet_obs(levels, others=OTHERS):
    ref = evidence.scalar_uncertainty(levels, 4)
    return {"value": levels[2], "refinement": ref.as_dict(), **qhlong._totals(ref, others)}


class LongQHTotals(unittest.TestCase):
    def test_e_converged_total_as_before(self):
        ref = evidence.scalar_uncertainty(conv(2.0, 1e-2, 4), 4)
        self.assertEqual(ref.state, CV)
        t = qhlong._totals(ref, OTHERS)
        self.assertEqual(t["refinement_mode"], evidence.ESTIMATE)
        self.assertEqual(t["total"], qhlong._sum([ref.sigma, *OTHERS]))          # the old total, exactly
        self.assertIsNone(t["total_with_descriptive_spread"])

    def test_a_descriptive_spread_is_not_in_the_total(self):
        ref = evidence.scalar_uncertainty(flat(2.0, 0.3), 4)
        self.assertEqual(ref.state, NA)
        t = qhlong._totals(ref, OTHERS)
        self.assertEqual(t["refinement_mode"], evidence.LEVELS)
        self.assertEqual(t["total"], qhlong._sum(OTHERS))
        self.assertEqual(t["total_with_descriptive_spread"], qhlong._sum([ref.sigma, *OTHERS]))   # a record

    def test_d_unquantified_or_unknown_term_has_no_total(self):
        t = qhlong._totals(evidence.scalar_uncertainty([2.0, 2.0, 2.0], 4), OTHERS)
        self.assertEqual((t["refinement_mode"], t["total"]), (None, None))
        for lv in (conv(2.0, 1e-2, 4), flat(2.0, 0.3)):
            t = qhlong._totals(evidence.scalar_uncertainty(lv, 4), [None, *OTHERS[1:]])
            self.assertIsNone(t["total"])                                         # unknown is never zero


class LongQHPairs(unittest.TestCase):
    def test_e_converged_ratio_and_spacing_as_before(self):
        oa, ob = packet_obs(conv(100.0, 1e-2, 4)), packet_obs(conv(160.0, 1e-2, 4))
        sp, ra = qhlong._spacing(oa, ob), qhlong._ratio(oa, ob)
        self.assertEqual((sp["refinement_mode"], ra["refinement_mode"]), (evidence.ESTIMATE, evidence.ESTIMATE))
        self.assertEqual(sp["uncertainty"], oa["total"] + ob["total"])
        self.assertEqual(ra["relative_uncertainty"], oa["total"] / abs(oa["value"]) + ob["total"] / abs(ob["value"]))
        self.assertEqual(sp["value"], ob["value"] - oa["value"])

    def test_a_levels_carry_a_descriptive_spread(self):
        oa, ob = packet_obs(conv(100.0, 1e-2, 4)), packet_obs(flat(160.0, 5.0))      # spread 5 M: descriptive
        sp, ra = qhlong._spacing(oa, ob), qhlong._ratio(oa, ob)
        self.assertEqual(sp["refinement_mode"], evidence.LEVELS)
        self.assertEqual(sp["uncertainty"], oa["total_non_refinement"] + ob["total_non_refinement"])
        self.assertLess(sp["uncertainty"], 1.0)                                      # not the 5 M spread
        la, lb = oa["refinement"]["levels"], ob["refinement"]["levels"]
        self.assertEqual(sp["value_levels"], [b - a for a, b in zip(la, lb)])        # the variation, level by level
        self.assertEqual(ra["value_levels"], [b / a for a, b in zip(la, lb)])
        self.assertEqual(ra["relative_uncertainty"],
                         oa["total_non_refinement"] / abs(oa["value"]) + ob["total_non_refinement"] / abs(ob["value"]))

    def test_d_unquantified_pair_has_no_uncertainty(self):
        oa, ob = packet_obs(conv(100.0, 1e-2, 4)), packet_obs([160.0, 160.0, 160.0])
        sp, ra = qhlong._spacing(oa, ob), qhlong._ratio(oa, ob)
        self.assertEqual((sp["refinement_mode"], sp["uncertainty"]), (None, None))
        self.assertIsNone(ra["relative_uncertainty"])
        self.assertIsNone(qhlong._ratio(packet_obs([0.0, 1.0, 1.0]), ob)["value_levels"])   # a zero level


X = np.arange(100.0)
PACKET = np.exp(-((X - 50.0) / 8.0) ** 2) * np.cos(0.3 * (X - 50.0))
PT = slice(40, 61)
SMALL = {"construction": 1e-3, "start": 1e-3, "independent": 1e-3, "interpolation": 1e-3, "noncausal_floor": 1e-3}
LARGE = {k: 3e-2 for k in SMALL}


def old_support(c3, crest_amp, others):
    """The local test as made before: refinement (estimate or descriptive) + the other local terms."""
    _, r_est = qhlong._local_refinement(c3, PT)
    total = qhlong._sum([r_est, *others.values()])
    snr = (crest_amp / total) if (total is not None and total > 0) else None
    return snr is not None and snr >= rules.K_FLOOR, snr


class LongQHLocalSupport(unittest.TestCase):
    @staticmethod
    def run_(factors, others=SMALL):
        c3 = [PACKET * f for f in factors]
        crest = float(np.max(np.abs(c3[2][PT])))
        return qhlong.local_support(c3, PT, crest, others), c3, crest

    def test_e_converged_as_before(self):
        for others in (SMALL, LARGE):
            sup, c3, crest = self.run_(conv(1.0, 1e-3, 4), others)
            self.assertEqual((sup["refinement_state"], sup["refinement_mode"]), (CV, evidence.ESTIMATE))
            old_ok, old_snr = old_support(c3, crest, others)
            self.assertEqual(sup["state"] == qhlong.SUPPORTED, old_ok)
            self.assertAlmostEqual(sup["snr"], old_snr, delta=1e-12 * old_snr)
        self.assertEqual(self.run_(conv(1.0, 1e-3, 4))[0]["state"], qhlong.SUPPORTED)
        self.assertEqual(self.run_(conv(1.0, 1e-3, 4), LARGE)[0]["state"], qhlong.NOT_SUPPORTED)

    def test_a_inflated_spread_no_longer_hides_a_packet_every_level_shows(self):
        sup, c3, crest = self.run_([1.0, 1.3, 1.0])                # spread 0.3 of the crest: descriptive
        self.assertEqual(sup["refinement_state"], NA)
        self.assertFalse(old_support(c3, crest, SMALL)[0])
        self.assertEqual((sup["state"], sup["refinement_mode"]), (qhlong.SUPPORTED, evidence.LEVELS))
        self.assertAlmostEqual(sup["uncertainty"], 5e-3, delta=1e-15)                 # the other terms alone
        self.assertAlmostEqual(sup["total_with_descriptive_spread"], sup["refinement_estimate"] + 5e-3, delta=1e-15)
        self.assertEqual(sup["snr"], min(sup["snr_levels"]))

    def test_b_negligible_spread_same_decision_through_the_levels(self):
        for others, want in ((SMALL, qhlong.SUPPORTED), (LARGE, qhlong.NOT_SUPPORTED)):
            sup, c3, crest = self.run_(flat(1.0, 1e-9), others)
            self.assertEqual((sup["refinement_state"], sup["refinement_mode"]), (NA, evidence.LEVELS))
            self.assertEqual(sup["state"], want)
            self.assertEqual(old_support(c3, crest, others)[0], want == qhlong.SUPPORTED)

    def test_c_level_dependent_is_not_supported(self):
        sup, _, _ = self.run_([0.04, 1.0, 1.2])                   # crest below K_FLOOR x 5e-3 on the coarse level
        self.assertEqual(sup["refinement_state"], NA)
        self.assertEqual(sup["state"], evidence.LEVEL_DEPENDENT)
        self.assertEqual(sup["level_states"], [qhlong.NOT_SUPPORTED, qhlong.SUPPORTED, qhlong.SUPPORTED])
        self.assertLess(sup["snr"], rules.K_FLOOR)

    def test_d_unquantified_or_unknown_term_decides_nothing(self):
        sup, _, _ = self.run_([1.0, 1.0, 1.0])                    # levels indistinguishable: UNQUANTIFIED
        self.assertEqual((sup["refinement_state"], sup["state"], sup["snr"]), (UQ, None, None))
        sup, _, _ = self.run_(flat(1.0, 1e-3), {**SMALL, "start": None})
        self.assertEqual((sup["state"], sup["uncertainty"], sup["snr"]), (None, None, None))
        sup, _, _ = self.run_(flat(1.0, 1e-3), {k: 0.0 for k in SMALL})   # a zero uncertainty is not a known one
        self.assertEqual((sup["state"], sup["snr"]), (qhlong.UNDEFINED, None))

    def test_level_names_and_mode_names_do_not_collide(self):
        self.assertEqual(qhlong.LEVELS, ("coarse", "medium", "fine"))
        self.assertEqual(qhlong.BY_LEVELS, evidence.LEVELS)


# ------------------------------------------------------------------ signatures: what else reads the new states
def _comp(**kw):
    c = {"omega": [0.3, -0.01], "quality": 15.0, "bh_qnm_like": False, "non_oscillatory": False,
         "matched_mode": None, "root_check": None}
    c.update(kw)
    return c


class CavityPoleLevelDependent(unittest.TestCase):
    def test_level_dependent_comparisons_decide_nothing(self):
        cp = signatures._cavity_pole
        v, why = cp(_comp(matched_mode={"branch_id": "o1", "state": "SEEN_LEVEL_DEPENDENT"}), True)
        self.assertIsNone(v)
        self.assertIn("changes with resolution", why)
        v, why = cp(_comp(root_check={"state": "ROOT_FOUND_LEVEL_DEPENDENT"}), True)
        self.assertIsNone(v)
        self.assertIn("changes with resolution", why)
        self.assertIs(cp(_comp(bh_qnm_like=True, matched_mode={"branch_id": "o1", "state": "SEEN_LEVEL_DEPENDENT"}),
                         True)[0], False)


class QHForwardLabels(unittest.TestCase):
    """The forward prediction's dt and amplitude-ratio uncertainties are descriptive: labelled, never decisive."""

    def run_(self, dts, mism=(0.01, 0.01, 0.01)):
        entry = types.SimpleNamespace(t=np.arange(0.0, 100.0, 0.1), params={"EplM": 1e8}, res=[0, 1, 2],
                                      declared_order={"residual": 2.0})

        def one(t, y, t1, t2, EplM, width):
            return {"t_cut": 20.0, "dt": dts[y], "dt_crest": dts[y], "t_measured": 30.0, "t_predicted": 30.0,
                    "t_measured_crest": 30.0, "t_predicted_crest": 30.0, "amplitude_ratio": 1.0 + dts[y],
                    "max_mismatch": mism[y], "relative_L2_mismatch": mism[y],
                    "max_mismatch_edge_variants": {"start-": mism[y], "start+": mism[y], "end-": mism[y]}}
        with mock.patch.object(signatures, "_qh_forward_one", one), \
                mock.patch.object(signatures, "control_sensitivity", lambda *a, **k: {"state": "NOT_ASSESSED"}):
            return signatures._qh_forward(entry, {"pulses": [{"t": 10.0}, {"t": 30.0}]})

    def test_modes_are_labelled_and_the_status_ignores_them(self):
        f = self.run_(flat(0.5, 2.0))
        self.assertEqual((f["refinement_mode_dt"], f["uncertainty_kind"], f["status"]),
                         (evidence.LEVELS, "DESCRIPTIVE", "PASS"))
        self.assertEqual(self.run_(conv(0.5, 0.01))["refinement_mode_dt"], evidence.ESTIMATE)
        self.assertIsNone(self.run_([0.5, 0.5, 0.5])["refinement_mode_dt"])
        # controls not assessed: an excess on one level is not decisive (never a FAIL without the control term)
        self.assertEqual(self.run_(flat(0.5, 2.0), mism=(0.01, 0.2, 0.01))["status"], "NOT_DECISIVE")


if __name__ == "__main__":
    unittest.main()
