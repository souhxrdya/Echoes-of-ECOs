"""evidence.decide: a NON_ASYMPTOTIC level spread is descriptive, never an uncertainty.  A decision on a quantity
computed from such a ladder is made on the three refinement levels with the other terms only; every ladder CONVERGED
uses the Richardson-type estimates; an UNQUANTIFIED ladder or an unknown other term decides nothing."""
import math
import unittest

from eco_signatures import evidence as ev
from eco_signatures import rules

K = rules.K_SIG
CONV = {"state": "CONVERGED", "sigma_num": 1e-6, "levels": [1.0 + 3e-6, 1.0 + 4e-7, 1.0]}
NONA = {"state": "NON_ASYMPTOTIC", "sigma_num": 1e-2, "levels": [1.0 + 2e-5, 1.0 - 1e-5, 1.0],
        "sigma_kind": "DESCRIPTIVE_SPREAD"}
UNQ = {"state": "UNQUANTIFIED", "sigma_num": None, "levels": [1.0, 1.0, 1.0]}


class DecisionSigma(unittest.TestCase):
    def test_only_a_converged_estimate_is_an_uncertainty(self):
        self.assertEqual(ev.decision_sigma(CONV), 1e-6)
        self.assertIsNone(ev.decision_sigma(NONA))         # descriptive spread: kept in the record, not used
        self.assertIsNone(ev.decision_sigma(UNQ))
        self.assertIsNone(ev.decision_sigma(None))
        self.assertIsNone(ev.decision_sigma({"state": "CONVERGED", "sigma_num": math.nan}))

    def test_modes(self):
        self.assertEqual(ev.refinement_mode(CONV, CONV), ev.ESTIMATE)
        self.assertEqual(ev.refinement_mode(CONV, NONA), ev.LEVELS)
        self.assertIsNone(ev.refinement_mode(NONA, UNQ))
        self.assertIsNone(ev.refinement_mode(NONA, None))
        self.assertIsNone(ev.refinement_mode({**NONA, "levels": [1.0, math.nan, 1.0]}))
        self.assertEqual(ev.refinement_mode(), ev.ESTIMATE)        # nothing refined


class Decide(unittest.TestCase):
    within = staticmethod(ev.within_rule())

    def test_estimate_mode_adds_the_converged_estimates(self):
        r = ev.decide(self.within, 3.2e-6, 1e-7, [CONV])
        self.assertEqual((r["state"], r["refinement_mode"]), (ev.WITHIN, ev.ESTIMATE))
        self.assertAlmostEqual(r["uncertainty"], 1.1e-6)
        self.assertEqual(ev.decide(self.within, 3.4e-6, 1e-7, [CONV])["state"], ev.BEYOND)

    def test_an_inflated_descriptive_spread_never_makes_values_agree(self):
        # with the descriptive spread (1e-2) as an uncertainty, 1e-3 would agree; on the levels it does not
        q = 1e-3
        lv = [x - 1.0 + q for x in NONA["levels"]]
        r = ev.decide(self.within, q, 1e-6, [NONA], lv)
        self.assertEqual((r["state"], r["refinement_mode"]), (ev.BEYOND, ev.LEVELS))
        self.assertEqual(r["uncertainty"], 1e-6)                 # the other terms alone
        self.assertEqual(r["level_states"], [ev.BEYOND] * 3)

    def test_agreement_on_every_level_is_kept(self):
        lv = [x - 1.0 for x in NONA["levels"]]                   # 2e-5, -1e-5, 0
        r = ev.decide(self.within, 0.0, 1e-5, [NONA], lv)
        self.assertEqual(r["state"], ev.WITHIN)

    def test_a_decision_that_changes_with_resolution_decides_nothing(self):
        lv = [x - 1.0 for x in NONA["levels"]]                   # |2e-5| > 3 x 4e-6, the others within
        r = ev.decide(self.within, 0.0, 4e-6, [NONA], lv)
        self.assertEqual(r["state"], ev.LEVEL_DEPENDENT)
        self.assertEqual(r["level_states"], [ev.BEYOND, ev.WITHIN, ev.WITHIN])

    def test_unknown_terms_decide_nothing(self):
        self.assertIsNone(ev.decide(self.within, 0.0, 1e-5, [UNQ], [0.0] * 3)["state"])
        self.assertIsNone(ev.decide(self.within, 0.0, None, [CONV])["state"])           # unknown other term
        self.assertIsNone(ev.decide(self.within, 0.0, 1e-5, [NONA])["state"])           # levels not supplied
        self.assertIsNone(ev.decide(self.within, 0.0, 1e-5, [NONA], [0.0, math.nan, 0.0])["state"])
        self.assertIsNone(ev.decide(self.within, math.nan, 1e-5, [CONV])["state"])

    def test_tuple_and_complex_inputs(self):
        rule = lambda q, u: "OK" if abs(q[0]) <= q[1] and K * u <= q[1] else "NO"
        r = ev.decide(rule, (1e-9 + 1e-9j, 1e-5), 1e-7, [NONA, NONA], [(1e-9j, 1e-5)] * 3)
        self.assertEqual((r["state"], r["refinement_mode"]), ("OK", ev.LEVELS))
        self.assertEqual(ev.decide(self.within, 1e-8 + 1e-8j, 1e-7, [])["state"], ev.WITHIN)


if __name__ == "__main__":
    unittest.main()
