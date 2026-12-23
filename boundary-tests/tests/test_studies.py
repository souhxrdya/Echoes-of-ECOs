"""Fits, the hiding filter, and the statements of RESULTS.md against the stored results."""
import json
import subprocess
import unittest

import numpy as np

from eco_boundary import RESULTS, ROOT, fits as Q, moments as M
from eco_boundary.study_b import PILOT, three_copies
from eco_boundary.study_c import load, poles


class Fits(unittest.TestCase):
    def test_known_gain_and_delay(self):
        t = np.arange(0., 200., .1)
        f = lambda u: np.exp(-.03*np.abs(u - 60))*np.cos(.37*(u - 60))
        x, y = Q.spline(t, f(t)), Q.spline(t, .4*f(t - 2.2))
        best = Q.fit(y, [x], Q.window(80., 140.))[0]
        self.assertAlmostEqual(best["d"], 2.2, places=5)
        self.assertAlmostEqual(best["k"][0], .4, places=6)
        self.assertLess(Q.predict(y, [x], Q.window(70., 78.), best["d"], best["k"]), 1e-9)
        self.assertEqual(len(Q.window(0., 1.4)), 20)                          # half-open


class Filter(unittest.TestCase):
    def test_zeros(self):
        z = poles(("WH", 2.005))
        delays, weights = three_copies(z[0], z[1])
        self.assertLess(np.abs(M.factor(z[:2], delays, weights)).max(), 1e-12)
        self.assertTrue(np.allclose(delays, PILOT[0], atol=1e-8) and np.allclose(weights, PILOT[1], atol=1e-9))


class Stored(unittest.TestCase):
    def test_study_a(self):
        pair, places = load("a_pair"), load("a_locus")
        self.assertLess(pair["mismatch_common"], 1e-14)
        self.assertEqual(sum("coincidence" in q for v in places.values() for q in v["against"]), 3)
        outcome = {k: v["outcome"] for k, v in load("a_matrix")["decision"].items()}
        self.assertEqual(outcome["BH by GS, E0"], "exceeds every control")
        self.assertEqual(outcome["BH by GS, bump"], "within the controls")
        for key in ("BH by GS, E0", "GS by BH, E0"):                          # with either bound on the delay
            self.assertEqual({load("a_matrix")[q][key]["outcome"] for q in ("decision", "decision_delay_15")}, {"exceeds every control"})
        demo = load("a_demo")
        self.assertLess(demo["direct_evolution_error"]["all"], .002)
        self.assertGreater(demo["locked"]["E_early"], 3)
        self.assertLess(demo["energy"], 2)
        self.assertLess(max(v["E_early"] for v in load("a_checks")["null"].values()), 1e-5)

    def test_study_b(self):
        rows = load("b_evolution")
        for data in ("E0", "near"):                                           # predicted and evolved amplitudes, three lasting modes
            for case in ("single", "designed", "equal"):
                self.assertLess(max(rows[f"{data} {case}"]["difference_over_unfiltered"][:3]), 6e-3)
        moved = load("b_withheld")
        self.assertLess(moved["E0 redesigned"]["one_mode_error_measured"], 2e-5)
        self.assertGreater(moved["E0 transferred"]["one_mode_error_measured"], .03)
        whole = load("b_whole")
        self.assertGreater(whole["designed"]["whole"]["E"], whole["single"]["whole"]["E"])

    def test_study_c(self):
        rows = load("c_moments")
        self.assertEqual(len(rows), 32)
        self.assertEqual({v["M0_verdict"] for v in rows.values()} | {v["M1_verdict"] for v in rows.values()}, {"agreement"})
        self.assertLess(max(abs(v["M0_difference"]) for v in rows.values()), 1e-4)
        self.assertLess(max(abs(v["M1_difference"]) for v in rows.values()), .02)
        for v in load("c_stars").values():
            self.assertLess(abs(v["M1"] - v["predicted_M1"]), .01)
            self.assertLess(abs(v["M0"]/v["predicted_M0"] - 1), 1e-5)

    def test_result_files_are_strict_json(self):
        def refuse(constant):
            raise ValueError(constant)
        for path in RESULTS.glob("*.json"):
            json.loads(path.read_text(encoding="utf-8"), parse_constant=refuse)

    def test_earlier_stages_untouched(self):
        git = lambda *a: subprocess.run(["git", "-C", str(ROOT), *a], capture_output=True, text=True)
        base = "757c752a31475ac7a29dec24e3bb3f8434bbcb26"
        if git("cat-file", "-e", base).returncode:
            self.skipTest("the base commit is not in this checkout")
        self.assertEqual(git("diff", "--name-only", base, "--", ".", ":(exclude)boundary-tests").stdout.strip(), "")


if __name__ == "__main__":
    unittest.main()
