"""The matched pairs, and the stored records.  python -m unittest tests.test_pairs"""
import hashlib
import json
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

import store                                                                 # noqa: E402, F401  before numpy
import numpy as np                                                           # noqa: E402

from bodies import PAIRS, matched, statics                                   # noqa: E402
from damping import sums                                                     # noqa: E402
from fluid import MATTER, Fluid, find, poles                                 # noqa: E402
from multipoles import responses                                             # noqa: E402
from scale import direct, inertia                                            # noqa: E402
from shoot import lam                                                        # noqa: E402
from store import load                                                       # noqa: E402


class Pairs(unittest.TestCase):
    def test_equal_statics_one_and_two_resonances(self):
        for name in PAIRS:
            smooth, two = matched(name)
            self.assertLess(np.abs(statics(smooth) - statics(two)).max(), 1e-7)
            self.assertLess(abs(smooth.mass - two.mass)/smooth.mass if name != "polytrope" else 0., 1e-9)
            count = []
            for s, tau in ((smooth, np.inf), (two, np.inf), (two, 0)):
                w, b = poles(Fluid(s, 2, 12, tau=tau), 2.2*s.c, .02*s.c**1.5)
                count.append(int(np.sum(b/w**2 > .1*np.sum(b/w**2))))
            self.assertEqual(count, [1, 2, 1], name)

    def test_second_equation_in_physical_units(self):
        star = matched("heavy")[1]
        M, _, B = direct(star, 1.)
        own = responses(star, (2, 3, 4))[0]*M**np.array([5, 7, 9])
        self.assertLess(np.abs(B/own - 1).max(), 1e-7)

    def test_moment_of_inertia(self):
        star = find(MATTER["uniform"], .001, low=5e-4)
        self.assertLess(abs(inertia(star)*star.c**2/.4 - 1 - 6*star.c/7), 2e-6)                                            # uniform density, first correction in M/R
        a, b = (inertia(s) for s in matched("heavy"))
        self.assertLess(abs(b/a - 1), 5e-5)

    def test_second_method_for_the_dynamical_response(self):
        star = matched("polytrope")[1]
        for rapid in (False, True):
            t = -.7*star.c**3
            self.assertLess(abs(lam(star, t, 2, rapid)/float(Fluid(star, 2, 20, tau=0 if rapid else np.inf)(t).real) - 1), 1e-7)


class Damping(unittest.TestCase):
    def test_sum_over_all_lines(self):
        r = sums(matched("polytrope")[1], np.inf)
        self.assertLess(abs(r["total"] - 1), 1e-5)
        self.assertGreater(min(r["parts"][:2]), .3)
        self.assertGreater(min(r["parts"] + [r["outside_lines"]]), 0.)


class Records(unittest.TestCase):
    def test_predictions_are_those_of_the_commit(self):
        """results/foresee_prediction.json as committed in 8ac93ff, before the check."""
        text = (HERE/"results/foresee_prediction.json").read_bytes().replace(b"\r\n", b"\n")
        self.assertEqual(hashlib.sha256(text).hexdigest(), "b2aa4e464900f5984e7e845eb12434163e1922ee1cbcd2a181dcb394ac324b43")
        kept = load("foresee_check")
        self.assertEqual(sum(r["within"]["frequency of the single line at rapid conversion"] for r in kept), 10)
        self.assertEqual(sum(r["within"].get("frequency of the hidden line", False) for r in kept), 0)

    def test_stored_pairs(self):
        d = json.loads((HERE/"results/scale.json").read_text(encoding="utf-8"))
        for name in PAIRS:
            a, b = (np.array(r["B_direct"]) for r in d if r["pair"] == name)
            self.assertLess(np.abs(a/b - 1).max(), 1e-7)


if __name__ == "__main__":
    unittest.main()
