"""A short evolution against the static prediction, and the stored results against their own rules."""
import json
import subprocess
import unittest
from pathlib import Path

import numpy as np

from encounter.evolve import Body, Evolution
from encounter.objects import decaying, response
from encounter.orbit import Orbit
from radiation import measure
from radiation.evolve import radius
from radiation.moments import integrate

RESULTS = Path(__file__).parents[1]/"results"


def load(name):
    return json.loads((RESULTS/f"{name}.json").read_text(encoding="utf-8"))


class Evolved(unittest.TestCase):
    def test_time_integral_at_a_fixed_place(self):
        """int R dt = D B J/5 and int t R dt = -D (alpha J - B J1)/5 for a passing body, short record and coarse grid."""
        obj, body, x = ("WALL", -5., 2.), Body(Orbit.unbound(5., .3), 2, 2), 12.
        stages = [(500, .5), (150, 2.)]
        runs = []
        for q in (obj, ("BH",)):
            problem = Evolution(q, "polar", record=(x,), degree=16)
            t, _, near, _ = problem.drive([body], .5, stages)
            runs.append(near[:, 0, 0])
        t, r = t + problem.scri, runs[0] - runs[1]
        n = len(t) - 1 - sum(k for k, _ in stages)
        stages = [(n, 2*body.end/n)] + stages
        b, a = response(obj, 2, "polar")
        j, j1 = body.windowed(None, static=lambda r: decaying(2, r, "polar"))
        d = decaying(2, radius(np.array([x]))[0], "polar")[0][0]
        q0, q1 = b*j, (64 - a)/5*j - b*j1
        size = d/5*(abs(j) + abs(b*j1) + abs(b*j))
        for part in (np.real, np.imag):
            m0, m1 = integrate(t, part(r), stages, (0, 1), [t[-1]])[0]
            self.assertLess(abs(m0 - part(q0)*d/5), 1e-5*size)
            self.assertLess(abs(m1 + part(q1)*d/5), 1e-4*size)


class Stored(unittest.TestCase):
    def test_predictions_were_never_changed(self):
        log = subprocess.run(["git", "log", "--format=%H", "--", "results/predictions.json"], cwd=RESULTS.parent, capture_output=True, text=True)
        if log.returncode:
            self.skipTest("no git history")
        self.assertEqual(len(log.stdout.split()), 1)

    def test_verdicts_follow_the_rule(self):
        """The counts leave out the imaginary parts for m = 0, which vanish by symmetry."""
        count = {}
        for part in ("development", "withheld"):
            predictions = load("development_predictions" if part == "development" else "predictions")
            tally = count.setdefault(part, {})
            for parity in ("axial", "polar"):
                for key, row in load(f"{part}_{parity}").items():
                    for name, z in row["numbers"].items():
                        for c in (0, 1):
                            p, t = predictions[key]["numbers"][name][c], predictions[key]["target"][name]
                            self.assertEqual(z["verdict"][c], measure.verdict(z["measured"][c], z["uncertainty"][c], p, t))
                            if key.endswith("|0") and c:
                                self.assertEqual((z["measured"][c], p), (0, 0))
                            else:
                                tally[z["verdict"][c]] = tally.get(z["verdict"][c], 0) + 1
        self.assertEqual(count["withheld"], {"agreement": 312, "inconclusive": 46, "disagreement": 2})
        self.assertEqual(count["development"], {"agreement": 72, "inconclusive": 7, "disagreement": 1})

    def test_the_exact_late_field_accounts_for_every_reading(self):
        rows = [q for q in load("checks")["late"].values() if isinstance(q, list) and len(q) == 6 and isinstance(q[0], float)]
        self.assertEqual(len(rows), 90)
        for measured, rule, uncertainty, *_ in rows:
            self.assertLess(abs(measured - rule), uncertainty)

    def test_complete_transforms(self):
        worst = max(max(row["transform error"]) for parity in ("axial", "polar") for row in load(f"withheld_{parity}").values())
        self.assertLess(worst, 1e-7)


if __name__ == "__main__":
    unittest.main()
