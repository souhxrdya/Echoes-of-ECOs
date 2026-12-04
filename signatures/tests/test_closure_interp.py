"""Adversarial tests of the interpolation term of the ringing components, the BH comparison sum, the packets and the
spacings (re-audit I2-F4).

The term is the shift of an observable when it is recomputed on the fine record plus its signed common-grid
interpolation estimate (signatures.interp_sensitivity).  Each test feeds the case that would slip through: the term
left out of a decision that requires it, a term lost in its refit read as zero, an estimate that is undefined where
the observable reads treated as known, or an undefined sample outside the span filled in.  Synthetic inputs only.
"""
import math
import types
import unittest
from unittest import mock

import numpy as np

import test_closure_controls as tc
import test_closure_levels_signals as tls
from eco_signatures import atlas, classify, controls, evidence, numerics, ringing, rootcheck, rules, signatures

K = rules.K_SIG
NS = types.SimpleNamespace


def _entry(t, res=None, eco=None, bh=None):
    z = np.zeros_like(t)
    return NS(t=t, res=[z, z, z if res is None else res], eco=[z, z, z if eco is None else eco],
              bh=[z, z, z if bh is None else bh])


def _estimate(**kw):
    return mock.patch.object(numerics, "get_interp_signed", lambda entry: {"res": None, "eco": None, "bh": None, **kw})


# ------------------------------------------------------------------ the term itself
class InterpSensitivity(unittest.TestCase):
    T = np.linspace(0.0, 100.0, 1001)

    def test_only_the_span_is_perturbed_and_an_undefined_sample_outside_it_is_never_read(self):
        t = self.T
        ie = np.full_like(t, np.nan)
        ie[(t >= 40.0) & (t <= 60.0)] = 0.5
        seen = []

        def fn(y):
            seen.append(y.copy())
            return {"mid": float(y[(t >= 45.0) & (t <= 55.0)].mean()), "early": float(y[t < 30.0].sum())}
        with _estimate(res=ie):
            out = signatures.interp_sensitivity(_entry(t), fn, "res", (40.0, 60.0))
        self.assertEqual(out["state"], evidence.ASSESSED)
        self.assertAlmostEqual(out["abs"]["mid"], 0.5, delta=1e-15)
        self.assertEqual(out["abs"]["early"], 0.0)
        self.assertTrue(np.all(np.isfinite(seen[1])))                   # no NaN reached the observable
        self.assertTrue(np.array_equal(seen[1][t < 40.0], seen[0][t < 40.0]))
        self.assertEqual(out["lost"], [])

    def test_an_estimate_undefined_inside_the_span_is_not_assessed(self):
        t = self.T
        ie = np.full_like(t, np.nan)
        ie[(t >= 40.0) & (t <= 60.0)] = 0.5
        with _estimate(res=ie):
            out = signatures.interp_sensitivity(_entry(t), lambda y: {"x": 1.0}, "res", (30.0, 60.0))
        self.assertEqual(out["state"], evidence.NOT_ASSESSED)
        self.assertNotIn("abs", out)
        with _estimate(res=None):
            out = signatures.interp_sensitivity(_entry(t), lambda y: {"x": 1.0}, "res", (40.0, 60.0))
        self.assertEqual(out["state"], evidence.NOT_ASSESSED)
        self.assertIn("no interpolation estimate for res", out["reason"])

    def test_an_observable_the_refit_loses_is_unknown_not_zero(self):
        t = self.T
        with _estimate(res=np.full_like(t, 0.5)):
            out = signatures.interp_sensitivity(_entry(t), lambda y: {"x": None if y.max() > 0.1 else 1.0,
                                                                      "y": float(y.max())})
        self.assertIsNone(out["abs"]["x"])
        self.assertEqual(out["lost"], ["x"])
        self.assertAlmostEqual(out["abs"]["y"], 0.5, delta=1e-15)

    def test_each_signal_reads_its_own_record_and_estimate(self):
        t = self.T
        e = _entry(t, res=np.full_like(t, np.nan), bh=np.ones_like(t))
        with _estimate(res=np.full_like(t, 9.0), bh=np.full_like(t, 0.25)):
            out = signatures.interp_sensitivity(e, lambda y: {"m": float(y.mean())}, "bh")
        self.assertAlmostEqual(out["abs"]["m"], 0.25, delta=1e-12)      # the residual (NaN, 9.0) was not read


class AttachInterp(unittest.TestCase):
    def test_states(self):
        itp = {"state": "ASSESSED", "lost": ["re1"],
               "abs": {"re0": 1e-9, "im0": 2e-9, "ar0": 3e-9, "ai0": 4e-9, "re1": None, "im1": 1e-9, "ar1": 1e-9,
                       "ai1": 1e-9}}
        c0, c1, c2 = {}, {}, {}
        signatures._attach_interp(c0, 0, itp)
        signatures._attach_interp(c1, 1, itp)
        signatures._attach_interp(c2, 0, {"state": "NOT_ASSESSED", "reason": "no estimate"})
        self.assertEqual(c0, {"sigma_interp_re": 1e-9, "sigma_interp_im": 2e-9, "sigma_interp_a190": [3e-9, 4e-9],
                              "interp_state": "ASSESSED"})
        self.assertEqual(c1["interp_state"], "LOST_IN_INTERPOLATION")    # lost in its refit: unknown, never zero
        self.assertEqual((c2["interp_state"], c2["sigma_interp_re"], c2["sigma_interp_a190"]),
                         ("NOT_ASSESSED", None, [None, None]))


# ------------------------------------------------------------------ components
def _c(its="ASSESSED", itp=4e-9, cs="ASSESSED"):
    lad = {"state": "CONVERGED", "sigma_num": 1e-8, "levels": [0.4, 0.4, 0.4], "p_obs": 2.0}
    return {"omega": [0.4, -0.05], "re": dict(lad), "im": dict(lad), "sigma_method_re": 1e-9, "sigma_method_im": 1e-9,
            "controls_state": cs, "sigma_controls_re": 2e-9, "sigma_controls_im": 2e-9, "interp_state": its,
            "sigma_interp_re": itp, "sigma_interp_im": itp}


class ComponentTerms(unittest.TestCase):
    def test_the_term_is_added_and_the_basis_says_whether_it_was_assessed(self):
        u, basis = ringing.component_terms(_c(), "re")
        self.assertEqual(basis, "COMPLETE")
        self.assertAlmostEqual(u, 7e-9, delta=1e-24)
        for st in ("NOT_ASSESSED", "NOT_APPLICABLE", None):
            u, basis = ringing.component_terms(_c(its=st), "re")
            self.assertEqual(basis, "REFINEMENT_ONLY", st)
            self.assertAlmostEqual(u, 3e-9, delta=1e-24)
        u, basis = ringing.component_sigma(_c(), "im")
        self.assertAlmostEqual(u, 1e-8 + 7e-9, delta=1e-24)

    def test_a_term_lost_or_missing_is_unknown(self):
        self.assertEqual(ringing.component_terms(_c(its="LOST_IN_INTERPOLATION"), "re"), (None, "UNQUANTIFIED"))
        self.assertEqual(ringing.component_terms(_c(itp=None), "re"), (None, "UNQUANTIFIED"))
        self.assertIn("LOST_IN_INTERPOLATION", ringing._missing(_c(its="LOST_IN_INTERPOLATION")))
        self.assertIn("sigma_interp_re", ringing._missing(_c(itp=None)))
        self.assertEqual(ringing._missing(_c()), [])

    def test_the_atlas_reads_the_same_terms(self):
        u, basis = atlas._comp_terms(_c(), "re")
        self.assertEqual(basis, "COMPLETE")
        self.assertAlmostEqual(u, 7e-9, delta=1e-24)
        u, basis = atlas._comp_terms(_c(its="NOT_ASSESSED"), "re")
        self.assertEqual(basis, "REFINEMENT_ONLY")
        self.assertAlmostEqual(u, 3e-9, delta=1e-24)
        for c in (_c(its="LOST_IN_INTERPOLATION"), _c(itp=None), _c(cs="LOST_IN_CONTROL")):
            self.assertEqual(atlas._comp_terms(c, "re"), (None, "UNQUANTIFIED"))
        self.assertEqual(atlas.comp_basis(_c()), "COMPLETE")
        self.assertEqual(atlas.comp_basis(_c(its="NOT_ASSESSED")), "REFINEMENT_ONLY")
        self.assertEqual(atlas.comp_basis(_c(its="LOST_IN_INTERPOLATION")), "UNQUANTIFIED")

    def test_the_lifetime_qualifier_needs_the_term(self):
        import test_closure_levels_classes as tlc
        lv = [-0.026, -0.018, -0.02]
        self.assertEqual(classify._lifetime(tlc.slow_pole(lv))["state"], tlc.LONG)
        for kw in ({"interp_state": "NOT_ASSESSED"}, {"interp_state": "LOST_IN_INTERPOLATION"},
                   {"sigma_interp_im": None}):
            c = tlc.slow_pole(lv)
            c.update(kw)
            lt = classify._lifetime(c)
            self.assertEqual((lt["state"], lt["uncertainty"]), (tlc.UNQ, None), kw)
            self.assertIn("interpolation term is unknown", lt["qualifier"])
        c = tlc.slow_pole(lv)
        c["sigma_interp_im"] = 2e-2                              # K u ~ 13 tau_BH: no level decides
        lt = classify._lifetime(c)
        self.assertAlmostEqual(lt["uncertainty"], (1e-9 + 1e-11 + 2e-2) / 0.02 ** 2 / tlc.TAU, places=12)
        self.assertEqual(lt["state"], tlc.UNRES)


class RootCheckInterp(unittest.TestCase):
    def test_known_terms_leave_out_only_a_term_that_was_not_assessed(self):
        c = tc.comp(interp_state="NOT_ASSESSED", sigma_interp_re=None)
        self.assertEqual(rootcheck.other_terms(c, "re"), (1e-9, 1e-11, None))
        self.assertEqual(rootcheck.other_terms(c, "re", known_only=True), (1e-9, 1e-11))    # controls kept
        lost = tc.comp(interp_state="LOST_IN_INTERPOLATION")
        self.assertEqual(rootcheck.other_terms(lost, "re", known_only=True), (1e-9, 1e-11, None))
        self.assertIsNone(rootcheck.decision_sigma_of(lost, "re", known_only=True))

    def test_an_unassessed_term_keeps_only_a_consistent_result(self):
        c = tc.comp(interp_state="NOT_ASSESSED", sigma_interp_re=None, sigma_interp_im=None)
        r = tc.check("GS", c, {"single": tc.W + 1e-7})
        self.assertEqual((r["state"], r["basis"], r["known_terms_state"]),
                         ("CONFIRMED_POLE", "REFINEMENT_ONLY", "CONSISTENT"))
        self.assertIn("component.re.interpolation (NOT_ASSESSED)", r["missing"])
        self.assertEqual(r["component_sigma"], [None, None])
        self.assertEqual(r["component_sigma_known_terms"], [1e-6 + 1e-9 + 1e-11] * 2)      # the controls stay in
        r = tc.check("GS", c, {"single": tc.W + 1e-4})
        self.assertEqual((r["state"], r["known_terms_state"]), ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", "TENSION"))

    def test_a_lost_term_decides_nothing(self):
        r = tc.check("GS", tc.comp(interp_state="LOST_IN_INTERPOLATION"), {"single": tc.W + 1e-7})
        self.assertEqual((r["state"], r["basis"]), ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", None))
        self.assertIn("component.re.interpolation (LOST_IN_INTERPOLATION)", r["missing"])

    def test_the_term_enters_the_decision(self):
        r = tc.check("GS", tc.comp(), {"single": tc.W + 1e-4})
        self.assertEqual(r["state"], "ROOT_NEARBY_TENSION")
        r = tc.check("GS", tc.comp(sigma_interp_re=1e-3, sigma_interp_im=1e-3), {"single": tc.W + 1e-4})
        self.assertEqual((r["state"], r["basis"]), ("CONFIRMED_POLE", "COMPLETE"))
        self.assertAlmostEqual(r["component_sigma"][0], 1e-6 + 1e-9 + 1e-11 + 1e-3, delta=1e-18)


class ControlPairInterp(unittest.TestCase):
    def test_the_term_of_both_sides_enters_u(self):
        c = tc.comp()
        self.assertEqual(controls._compare_pair(c, tc.comp(tc.W + 1e-4))["state"], "CHANGED")
        row = controls._compare_pair(c, tc.comp(tc.W + 1e-4, sigma_interp_re=1e-3, sigma_interp_im=1e-3))
        self.assertEqual(row["state"], "UNCHANGED")
        self.assertAlmostEqual(row["combined_sigma"][0], 2e-6 + 2e-9 + 2e-11 + 1e-3, delta=1e-18)

    def test_an_unassessed_term_is_missing_and_decided_only_on_the_known_terms(self):
        b = tc.comp(tc.W + 1e-7, interp_state="NOT_ASSESSED", sigma_interp_re=None, sigma_interp_im=None)
        row = controls._compare_pair(tc.comp(), b)
        self.assertEqual(row["state"], "UNQUANTIFIED")
        self.assertIn("control.re.interpolation (NOT_ASSESSED)", row["missing"])
        self.assertEqual(row["known_terms"]["state"], "WITHIN")
        self.assertAlmostEqual(row["known_terms"]["combined_sigma"][0], 2e-6 + 2e-9, delta=1e-18)   # controls out

    def test_a_lost_or_missing_term_decides_nothing(self):
        for kw in ({"interp_state": "LOST_IN_INTERPOLATION"}, {"sigma_interp_re": None}):
            row = controls._compare_pair(tc.comp(), tc.comp(tc.W + 1e-7, **kw))
            self.assertEqual(row["state"], "UNQUANTIFIED", kw)
            self.assertNotIn("known_terms", row)


# ------------------------------------------------------------------ the BH comparison sum
class BHSumInterp(unittest.TestCase):
    def setUp(self):
        self.r = tls.residual(tls.conv(-0.5 + 1e-4, 1e-8))

    def test_lost_or_missing_is_unknown(self):
        for itp in ({"state": "LOST_IN_INTERPOLATION", "sum_abs": None}, {"state": "ASSESSED", "sum_abs": None}):
            c = signatures._bh_compare(self.r, tls.BH, tls.CTL, itp)
            self.assertEqual((c["state"], c["basis"]), ("UNQUANTIFIED", "UNQUANTIFIED"), itp)
            self.assertIsNone(c["uncertainty"])
            self.assertEqual(c["interpolation"], itp)

    def test_not_assessed_is_refinement_only_and_the_term_enters_u(self):
        full = signatures._bh_compare(self.r, tls.BH, tls.CTL, tls.ITP)
        self.assertEqual((full["state"], full["basis"]), ("MINUS_BH", "COMPLETE"))
        for itp in (None, {"state": "NOT_ASSESSED", "sum_abs": None}):
            c = signatures._bh_compare(self.r, tls.BH, tls.CTL, itp)
            self.assertEqual((c["state"], c["basis"]), ("MINUS_BH", "REFINEMENT_ONLY"))
        big = signatures._bh_compare(self.r, tls.BH, tls.CTL, {"state": "ASSESSED", "sum_abs": 1e-3})
        self.assertEqual((big["state"], big["basis"]), ("UNINFORMATIVE", "COMPLETE"))
        self.assertAlmostEqual(big["uncertainty"] - full["uncertainty"], 1e-3, delta=1e-15)

    def test_sum_of_the_two_shifts_without_cancellation(self):
        A = lambda a: {"state": "ASSESSED", "abs": {"a": a}, "lost": [] if a is not None else ["a"]}
        cases = (({"res": A(2e-9), "bh": A(3e-9)}, ("ASSESSED", 5e-9)),
                 ({"res": A(None), "bh": A(3e-9)}, ("LOST_IN_INTERPOLATION", None)),
                 ({"res": A(2e-9), "bh": {"state": "NOT_ASSESSED", "reason": "none"}}, ("NOT_ASSESSED", None)))
        for res, want in cases:
            with mock.patch.object(signatures, "interp_sensitivity", lambda e, fn, sg, span, res=res: res[sg]):
                out = signatures._bh_sum_interp(None, 1.0, (190.0, 300.0), (190.0, 300.0), {}, {})
            self.assertEqual(out["state"], want[0])
            if want[1] is None:
                self.assertIsNone(out["sum_abs"])
            else:
                self.assertAlmostEqual(out["sum_abs"], want[1], delta=1e-24)


# ------------------------------------------------------------------ packets and spacings
P = lambda tt, a: NS(t=tt, a=a)


class PulseInterp(unittest.TestCase):
    T = np.linspace(0.0, 500.0, 5001)

    def run_(self, ie, pert, floor=True):
        t = self.T
        base = [P(200.0, 1.0), P(300.0, 0.5), P(400.0, 0.2)]
        calls = {"n": 0}

        def detect(*a):
            calls["n"] += 1
            return NS(pulses=base if calls["n"] == 1 else pert)
        lf = NS(total=np.zeros_like(t) if floor else None)
        with mock.patch.object(evidence, "local_floor", lambda entry, signal, width: lf), \
                _estimate(res=ie), mock.patch.object(signatures.pulses, "detect", detect):
            return signatures._pulse_interp(NS(t=t, res=[t * 0] * 3), 2 * math.pi / 0.4, 100.0, [200.0, 300.0, 400.0])

    def test_a_lost_packet_is_unknown_not_zero(self):
        out = self.run_(np.full_like(self.T, 1e-9), [P(200.1, 1.01), P(400.2, 0.2)])
        self.assertEqual(out["state"], "ASSESSED")
        self.assertAlmostEqual(out["abs_dt"][0], 0.1, places=9)
        self.assertAlmostEqual(out["rel_da"][0], 0.01, places=9)
        self.assertIsNone(out["abs_dt"][1])
        self.assertIsNone(out["rel_da"][1])
        self.assertAlmostEqual(out["abs_dt"][2], 0.2, places=9)
        self.assertEqual((out["packets_unknown"], out["packet_structure_changed"]), ([1], True))

    def test_an_estimate_undefined_in_the_search_span_is_not_assessed(self):
        same = [P(200.0, 1.0), P(300.0, 0.5), P(400.0, 0.2)]
        ie = np.full_like(self.T, 1e-9)
        ie[self.T < 50.0] = np.nan                                   # before the search span: never read
        self.assertEqual(self.run_(ie, same)["state"], "ASSESSED")
        ie[np.argmin(abs(self.T - 250.0))] = np.nan                  # inside it: the term is not known
        self.assertEqual(self.run_(ie, same)["state"], evidence.NOT_ASSESSED)
        self.assertEqual(self.run_(np.full_like(self.T, 1e-9), same, floor=False)["state"], "FLOOR_UNKNOWN")


class LoopDelayInterp(unittest.TestCase):
    def test_an_unknown_term_is_never_zero_and_a_known_one_enters_u(self):
        sp = tls.spacing(tls.flat(100.2, 1e-6))
        row = signatures._loop_delay_row(sp, tls.TAU, tls.S_TAU, 0.1, None)
        self.assertEqual((row["status"], row["status_refinement_method_only"]), ("NOT_RUN", "PASS"))
        ci = rules.LOOP_TEST_MAX_REL_TOL * tls.TAU
        row = signatures._loop_delay_row(sp, tls.TAU, tls.S_TAU, 0.1, ci)
        self.assertEqual((row["status"], row["sigma_interp"]), ("UNINFORMATIVE", ci))

    def test_the_test_needs_the_term_of_both_packets(self):
        entry = NS(model="QH")
        sps = [tls.spacing(tls.conv(100.2, 0.4), meth=0.05), tls.spacing(tls.conv(100.1, 0.4), meth=0.05)]

        def sig(itp):
            return {"pulses": {"search_state": "COMPLETED", "n_separated": 3, "dominant_omega_L": 0.3,
                               "spacings": sps, "interpolation": itp,
                               "controls": {"state": "ASSESSED", "sum_abs_dt": [0.02, 0.03, 0.01]}},
                    "qh_loop": {"identity_check": {"loop_weighted_tau": tls.TAU, "loop_tau_dispersion": tls.S_TAU}}}
        out = signatures._loop_delay_test(entry, sig({"state": "ASSESSED", "abs_dt": [0.0, 0.0, 0.0]}))
        self.assertEqual(out["status"], "PASS")
        out = signatures._loop_delay_test(entry, sig({"state": "NOT_ASSESSED", "reason": "none"}))
        self.assertEqual((out["status"], out["interp_state"]), ("NOT_RUN", "NOT_ASSESSED"))
        self.assertEqual([r["status_refinement_method_only"] for r in out["rows"]], ["PASS", "PASS"])
        out = signatures._loop_delay_test(entry, sig({"state": "ASSESSED", "abs_dt": [0.0, None, 0.0]}))
        self.assertEqual([r["status"] for r in out["rows"]], ["NOT_RUN", "NOT_RUN"])     # packet 2 is in both


class PacketAmplitudeInterp(unittest.TestCase):
    def pu(self, itp):
        p = {"t": 300.0, "amplitude_over_A_ref": 1e-3, "sigma_method_amplitude_over_A_ref": 1e-9,
             "a_levels": {"state": "CONVERGED", "sigma_num": 1e-9, "levels": [1e-3] * 3, "p_obs": 2.0}}
        out = {"search_state": "COMPLETED", "pulses": [p], "controls": {"state": "ASSESSED", "sum_rel_da": [1e-6]}}
        if itp is not None:
            out["interpolation"] = itp
        return out

    def test_atlas_amplitude_sigma(self):
        u, basis = atlas._amp_sigma({"pulses": self.pu({"state": "ASSESSED", "rel_da": [0.01]})}, 0)
        self.assertEqual(basis, "COMPLETE")
        self.assertAlmostEqual(u, 1e-9 + 1e-9 + 1e-6 * 1e-3 + 0.01 * 1e-3, delta=1e-18)
        for itp in (None, {"state": "NOT_ASSESSED"}):
            self.assertEqual(atlas._amp_sigma({"pulses": self.pu(itp)}, 0)[1], "REFINEMENT_ONLY")
        self.assertEqual(atlas._amp_sigma({"pulses": self.pu({"state": "ASSESSED", "rel_da": [None]})}, 0),
                         (None, "UNQUANTIFIED"))

    def test_weak_amplitude_decision_needs_the_term(self):
        def packet_state(itp):
            sig = {"amplitudes": {"A_res_L": {"value": 1e-3}}, "onset": {"t_c": {"8": 150.0}}, "pulses": self.pu(itp)}
            return classify._late_amplitude_terms(sig)[-1][2]["state"]
        self.assertEqual(packet_state({"state": "ASSESSED", "rel_da": [0.0]}), classify.BELOW)
        for itp in (None, {"state": "NOT_ASSESSED"}, {"state": "ASSESSED", "rel_da": [None]}):
            self.assertIsNone(packet_state(itp), itp)


if __name__ == "__main__":
    unittest.main()
