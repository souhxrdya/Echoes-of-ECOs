"""Moments, tails and verdicts: synthetic fields with known answers, and the stored results against their own rule."""
import json
import subprocess
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from radiation import cases, measure
from radiation.moments import Universal, integrate, origin, transform

RESULTS = Path(__file__).parents[1]/"results"
STAGES = [(1600, .25), (400, .5), (400, 1.), (400, 2.)]


def load(name):
    return json.loads((RESULTS/f"{name}.json").read_text())


class Synthetic(unittest.TestCase):
    def test_integrals(self):
        t = np.concatenate([[0], np.cumsum(np.concatenate([np.full(n, dt) for n, dt in STAGES]))])
        y = np.exp(-t/40)*np.cos(.3*t)
        m = integrate(t, y, STAGES, (0, 1, 2), [500., 1700.])
        for i, end in enumerate((500., 1700.)):
            for k in (0, 1, 2):
                z = 1/40 - .3j
                exact = quad(lambda x: x**k*np.exp(-x/40)*np.cos(.3*x), 0, end, limit=2000, epsabs=1e-10)[0]
                self.assertLess(abs(m[i, k] - exact), 1e-6*abs(1/z**(k + 1)))
        s = np.array([.01, .05])
        z = s + 1/40
        self.assertLess(np.max(np.abs(transform(t, y, STAGES, s, t[-1]) - z/(z*z + .09))), 1e-9)

    def test_missing_part_of_a_moment_is_the_integral_of_the_tail(self):
        for l in (2, 3):
            un, q0, q1 = Universal(l), 1.7, -.4
            for k in (l, l + 1):
                change = np.subtract(un.truncated(q0, q1, 900.), un.truncated(q0, q1, 300.))[k - l]
                tail = quad(lambda u: u**k*un.tail(q0, q1, u), 300, 900, epsabs=1e-14)[0]
                self.assertLess(abs(change - tail), 1e-9*abs(q0) + 1e-6*abs(tail), (l, k))
            self.assertLess(np.max(np.abs(un.coefficients(*un.truncated(q0, q1, 700.), 700.) - np.array([q0, q1]))), 1e-10)

    def test_constants_for_the_quadrupole(self):
        un = Universal(2)
        self.assertAlmostEqual(un.first, 2/15)
        self.assertAlmostEqual(un.next, -2/5)
        self.assertAlmostEqual(un.late, 16/5)
        self.assertAlmostEqual(un.nu2, -107/210)
        self.assertAlmostEqual(un.e, 1/6)
        self.assertAlmostEqual(2*(un.b - np.log(4)), 10/3 - 2*np.euler_gamma - 4*np.log(2))
        u = 1e3                                                             # (3) of DERIVATION.md
        self.assertAlmostEqual(un.tail(1., 0., u)*u**4, -6*2/15 + 3.2/u*2*(np.log(u/4) - 5/12 - 107/210))

    def test_origin(self):
        s = measure.nodes()
        self.assertLess(np.max(np.abs(np.subtract(origin(s, 3 - 2*s + 40*s**2 - 9*s**5), (3, -2)))), 1e-9)


class Stored(unittest.TestCase):
    NAMES = ("withheld", "withheld_more", "withheld_transform", "withheld_more_transform", "withheld_second", "withheld_third")

    def test_verdicts_follow_the_rule(self):
        for name in self.NAMES + ("development",):
            for part in load(name).values():
                for rows in part.values():
                    for r in rows.values():
                        if "verdict" in r:
                            self.assertEqual(r["verdict"], measure.verdict(r["measured"], r["uncertainty"], r["predicted"], r["target"]))

    def test_predictions_are_the_committed_ones(self):
        first, second, third = (load(f"predictions{k}") for k in ("", "_second", "_third"))
        for name in self.NAMES:
            for part, table in load(name).items():
                base = ", ".join(part.split(", ")[:2])                      # without the reading and the choice of time steps
                source = third if name == "withheld_third" else second if name == "withheld_second" and base.endswith("l=3") else first
                for case, rows in table.items():
                    p = source[base][case]
                    self.assertEqual(rows["q0"]["predicted"], p["q0"])
                    self.assertEqual(rows["q1"]["predicted"], p["q1"])

    def test_predictions_can_be_recomputed(self):
        p = load("predictions")["object minus hole, l=2"]
        for case in ("GS 0.4273 | kick", "WH 2.337 | in", "wall -4.6 zeta=0.37 | out", "imitation r=3 | kick"):
            name, pulse = case.split(" | ")
            c = cases.coefficients(cases.WITHHELD[name], cases.PULSES[pulse].integrals())
            for q in ("q0", "q1", "B", "alpha"):
                self.assertLess(abs(c[q] - p[case][q]), 1e-12*max(1, abs(p[case][q])), (case, q))

    def test_predictions_never_changed(self):
        """Every prediction file is still the version of the commit that added it."""
        root = RESULTS.parent
        for path in ("results/predictions.json", "results/predictions_second.json", "results/predictions_third.json"):
            log = subprocess.run(["git", "log", "--format=%h", "--", path], cwd=root, capture_output=True, text=True)
            if log.returncode or not log.stdout.strip():
                self.skipTest("no history")
            self.assertEqual(len(log.stdout.split()), 1, path)
            self.assertEqual(subprocess.run(["git", "diff", "--quiet", "HEAD", "--", path], cwd=root).returncode, 0, path)


if __name__ == "__main__":
    unittest.main()
