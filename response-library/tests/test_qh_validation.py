"""The quantum-horizon validation tests of the block analysis (eco_library.offfiducial; docs/VALIDATION.md section 6).

The original independent-PDE test compares the production response (full real-axis kernel) with the wall PDE (kernel
truncated at the wall); the redesigned like-for-like test compares the frequency-domain response built with the PDE's
own truncated kernel with the same PDE.  Synthetic records check the decomposition and the gates; the real kernel
checks the labelling of the FFT negative-lag fraction against its wrap-around floor.
"""
import math
import unittest

import numpy as np

from eco_library import catalogue, offfiducial as off
from eco_library.convergence import WINDOWS
from eco_library.quantum_horizon import _runtime


def records(edge=.05, mismatch=.002, pde_error=1e-3, broken=None, screen=2.5e-3):
    t = np.arange(0., 520.25, .05)
    wall = np.exp(-((t-250)/40)**2)*np.sin(.4*t)                        # response with the truncated wall kernel
    truncated = wall+mismatch*np.exp(-((t-260)/50)**2)*np.sin(.37*t)
    production = truncated+edge*np.exp(-((t-230)/30)**2)*np.cos(.3*t)    # plus the leading edge
    payloads = {"QH_fine": {"kind": "qh", "t": t, "result": {"response": {"correction": production}},
                            "checks": {"finite": {"passed": True}}}}
    for h in off.PDE_LEVELS:
        checks = {"finite": {"passed": broken != "finite"},
                  "negative_lag_screen": {"passed": screen < off.POLICY["qh_negative_lag_screen"]}}
        payloads[f"QH_PDE_{h:g}"] = {
            "kind": "qh_pde", "t": t, "psi": wall+pde_error*(h/.05)**2*np.cos(.21*t)*np.exp(-((t-300)/80)**2),
            "metadata": {"negative_lag_kernel_L2_fraction": screen,
                         "negative_lag_kernel_fraction_evidence": {"value": screen, "value_state": "MEASURED"}},
            "checks": checks}
        payloads[f"QH_CAUSAL_{h:g}"] = {"kind": "qh_causal", "t": t, "psi": truncated,
                                        "result": {"analytic_OWA_correction": production},
                                        "checks": {"finite": {"passed": True}, "kernel_matches_pde": {"passed": True}}}
    labels = [f"QH_PDE_{h:g}" for h in off.PDE_LEVELS]
    windows = {w: list(v) for w, v in WINDOWS.items()}
    sequences = {"QH": {"windows_M": windows},
                 "QH_PDE": {"state": "CHECKS_FAILED", "labels": labels, "field": "psi", "actual_h": list(off.PDE_LEVELS),
                            "expected_order": 2, "windows_M": windows,
                            "refinement": {w: {"state": "UNQUANTIFIED", "reason": "RECORD_CHECKS_FAILED"}
                                           for w in WINDOWS}}}
    if screen < off.POLICY["qh_negative_lag_screen"] and broken is None:      # no failed check: assessed sequence
        sequences["QH_PDE"].update(state="NUMERICALLY_ASSESSED",
                                   refinement=off._pde_refinement_for_like_for_like(payloads, sequences))
    return payloads, sequences


class DecompositionTests(unittest.TestCase):
    def test_original_test_fails_and_the_like_for_like_test_passes(self):
        out = off.qh_independent_evidence(*records())
        self.assertFalse(out["gate"]["passed"])
        self.assertEqual(out["gate"]["test"], "ORIGINAL")
        same = out["like_for_like"]
        self.assertTrue(same["passed"])
        self.assertEqual(same["pde_late_state"], "OBSERVED_ORDER_CONSISTENT")
        self.assertAlmostEqual(same["pde_refinement"]["late"]["p_observed"], 2., places=6)
        self.assertLess(same["late_relative_L2_finest"], same["gate"])

    def test_the_original_statistic_is_the_leading_edge_within_the_like_for_like_difference(self):
        out = off.qh_independent_evidence(*records())
        late = out["leading_edge"]["finest"]["late"]
        self.assertEqual(late["original_relative"], out["gate"]["late_relative_L2_finest"])
        self.assertEqual(late["like_for_like_relative"], out["like_for_like"]["late_relative_L2_finest"])
        self.assertLessEqual(late["decomposition_residual"], late["like_for_like_relative"])
        self.assertGreater(late["leading_edge_relative_to_production"], out["gate"]["gate"])

    def test_like_for_like_gate_fails_on_a_kernel_independent_mismatch(self):
        self.assertFalse(off.qh_independent_evidence(*records(mismatch=.05))["like_for_like"]["passed"])

    def test_only_the_negative_lag_screen_is_exempt(self):
        out = off.qh_independent_evidence(*records(broken="finite"))
        self.assertFalse(out["like_for_like"]["passed"])
        self.assertEqual(out["like_for_like"]["pde_late_state"], "UNQUANTIFIED")
        self.assertEqual(off.POLICY["qh_like_for_like_exempt_checks"], ["negative_lag_screen"])

    def test_catalogue_assessment_separates_the_test_from_the_model(self):
        out = off.qh_independent_evidence(*records())
        gate, same = out["gate"], out["like_for_like"]
        entry = {"independent_method": {"state": "PASS" if gate["passed"] else "FAIL", "gate_relative_late": gate["gate"]},
                 "like_for_like_validation": {"state": "PASS" if same["passed"] else "FAIL",
                                              "late_relative_L2_finest": same["late_relative_L2_finest"]},
                 "leading_edge": {"finest_level": out["leading_edge"]["finest"]}}
        verdict = catalogue.qh_assessment(entry)
        self.assertEqual(verdict["classification"], "ORIGINAL_TEST_FAILED_BY_DESIGN")
        self.assertTrue(verdict["leading_edge_exceeds_original_gate"])
        self.assertIn("not a failed physical model", verdict["explanation"])
        both = off.qh_independent_evidence(*records(edge=1e-4, screen=1e-5))
        self.assertTrue(both["gate"]["passed"] and both["like_for_like"]["passed"])
        entry["independent_method"]["state"] = "PASS"
        entry["leading_edge"]["finest_level"] = both["leading_edge"]["finest"]
        self.assertEqual(catalogue.qh_assessment(entry)["classification"], "BOTH_TESTS_PASS")

    @staticmethod
    def synthetic(original="FAIL", same="PASS", edge=.002, value_state="MEASURED", like=.0099):
        """An entry from numbers alone: original and like-for-like gates 0.01 on the PDE norm."""
        return {"independent_method": {"state": original, "gate_relative_late": .01},
                "like_for_like_validation": {"state": same, "late_relative_L2_finest": like},
                "leading_edge": {"finest_level": {"late": {
                    "leading_edge_relative_to_pde": edge, "leading_edge_relative_to_production": edge,
                    "decomposition_residual": abs(.011-edge), "value_state": value_state}}}}

    def test_a_failed_original_test_is_by_design_only_if_the_edge_alone_exceeds_its_gate(self):
        """The decomposition residual is at most the like-for-like difference for any numbers (triangle
        inequality), so it cannot decide; the edge has to exceed the original gate by itself."""
        inside = self.synthetic(edge=.002)                 # original 0.011 fails, edge 0.002 inside the gate
        self.assertLessEqual(inside["leading_edge"]["finest_level"]["late"]["decomposition_residual"], .0099)
        verdict = catalogue.qh_assessment(inside)
        self.assertEqual(verdict["classification"], "UNEXPLAINED")
        self.assertFalse(verdict["leading_edge_exceeds_original_gate"])
        self.assertEqual(catalogue.qh_assessment(self.synthetic(edge=.0105))["classification"],
                         "ORIGINAL_TEST_FAILED_BY_DESIGN")
        floor = self.synthetic(edge=.05, value_state="UPPER_LIMIT_NUMERICAL_FLOOR")     # not resolved
        self.assertEqual(catalogue.qh_assessment(floor)["classification"], "UNEXPLAINED")
        self.assertEqual(catalogue.qh_assessment(self.synthetic(same="FAIL", edge=.05))["classification"],
                         "LIKE_FOR_LIKE_FAILED")


class LeadingEdgeLabelTests(unittest.TestCase):
    """The leading edge takes the resolution label of its kernel's negative-lag fraction (LEADING_EDGE_VALUE_RULE)."""

    def edge(self, evidence):
        payloads, sequences = records()
        for h in off.PDE_LEVELS:
            if evidence is None:
                payloads[f"QH_PDE_{h:g}"]["metadata"].pop("negative_lag_kernel_fraction_evidence")
            else:
                payloads[f"QH_PDE_{h:g}"]["metadata"]["negative_lag_kernel_fraction_evidence"] = evidence
        return off.qh_independent_evidence(payloads, sequences)["leading_edge"]

    def test_measured_kernel_fraction_gives_a_measured_edge(self):
        edge = self.edge({"value": 2.5e-3, "value_state": "MEASURED"})
        self.assertEqual(edge["finest"]["leading_edge_value_state"], "MEASURED")
        self.assertEqual({edge["finest"][w]["value_state"] for w in WINDOWS}, {"MEASURED"})
        self.assertIn("UPPER_LIMIT_NUMERICAL_FLOOR", edge["value_state_rule"])

    def test_floor_limited_kernel_fraction_makes_the_edge_an_upper_limit(self):
        edge = self.edge({"value": 3.5e-5, "value_state": "UPPER_LIMIT_NUMERICAL_FLOOR"})
        late = edge["finest"]["late"]
        self.assertEqual(late["value_state"], "UPPER_LIMIT_NUMERICAL_FLOOR")
        self.assertEqual(late["state"], "MEASURED")          # computed; its resolution is the value_state
        entry = {"independent_method": {"state": "FAIL", "gate_relative_late": off.POLICY["qh_independent_late_gate"]},
                 "like_for_like_validation": {"state": "PASS", "late_relative_L2_finest": late["like_for_like_relative"]},
                 "leading_edge": {"finest_level": edge["finest"]}}
        verdict = catalogue.qh_assessment(entry)
        self.assertEqual(verdict["leading_edge_late_value_state"], "UPPER_LIMIT_NUMERICAL_FLOOR")
        self.assertEqual(verdict["classification"], "UNEXPLAINED")       # an unresolved edge explains nothing

    def test_missing_evidence_is_not_assessed_rather_than_measured(self):
        self.assertEqual(self.edge(None)["finest"]["late"]["value_state"], "NOT_ASSESSED")


class KernelFloorTests(unittest.TestCase):
    """The FFT negative-lag fraction is measured at E_Pl M = 1e6 and a floor-set upper limit at 1e12."""

    @staticmethod
    def fraction(EplM, h=.05, surface=-40.):
        rt = _runtime()
        nt = int(np.ceil(off.PDE_T_END/h))+1
        nfft = 1 << (max(32*nt, 32768)-1).bit_length()
        w = 2*np.pi*np.fft.rfftfreq(nfft, h)
        kernel = np.fft.irfft(np.conj(rt["quantum_local_reflection"](w, surface, kappa=.25, EplM=EplM, gamma=1.)), nfft)
        value = float(np.linalg.norm(kernel[nfft//2+1:])/np.linalg.norm(kernel))
        return off.kernel_fraction_evidence(rt, h, nfft, nt, surface, {"EplM": EplM, "gamma": 1.}, value)

    def test_labels(self):
        low, high = self.fraction(1e6), self.fraction(1e12)
        self.assertEqual(low["value_state"], "MEASURED")
        self.assertEqual(high["value_state"], "UPPER_LIMIT_NUMERICAL_FLOOR")
        analytic = math.pi*math.sqrt(2)*math.exp(.5)/64*math.exp(40/4)/1e6     # residue at i kappa/2
        self.assertLess(abs(low["value"]/analytic-1), .01)
        self.assertGreater(high["value"], 100*math.pi*math.sqrt(2)*math.exp(.5)/64*math.exp(40/4)/1e12)
        self.assertEqual(high["fft"]["window"], "none")
        self.assertGreaterEqual(high["fft"]["zero_padding_factor"], 32)


if __name__ == "__main__":
    unittest.main()
