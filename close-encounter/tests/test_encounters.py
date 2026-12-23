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
        for name in ("predictions", "sphere_predictions"):
            log = subprocess.run(["git", "log", "--format=%H", "--", f"results/{name}.json"], cwd=RESULTS.parent, capture_output=True, text=True)
            if log.returncode:
                self.skipTest("no git history")
            self.assertEqual(len(log.stdout.split()), 1, name)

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

    def test_verdicts_on_the_equivalent_sphere(self):
        """The intervals are those of the committed file and follow from its own estimates; every case is counted."""
        predicted, found, tally = load("sphere_predictions"), load("sphere_withheld"), {}
        self.assertEqual({k: set(q["orbits"]) for k, q in predicted.items()}, {k: set(q["orbits"]) for k, q in found["cases"].items()})
        for name, q in predicted.items():
            for key, c in q["orbits"].items():
                self.assertNotIn("difference", c)
                e, limits, result = c["estimated difference"], c["predicted difference"], found["cases"][name]["orbits"][key]
                claimed = q["no growing mode"] and q["r_B"] >= 2.05 and e <= .05
                self.assertEqual(limits, [k*e for k in ((0., 2.) if c["periastron"] < 10 else (.75, 1.25))] if claimed else None)
                verdict = "no prediction" if limits is None else "within" if limits[0] <= result["difference"] <= limits[1] else "outside"
                self.assertEqual((result["verdict"], result["predicted difference"]), (verdict, limits))
                tally[verdict] = tally.get(verdict, 0) + 1
        self.assertEqual(tally, {"within": 65, "outside": 2, "no prediction": 17})

    def test_the_second_static_number(self):
        """Where the law claims to hold and B < 0, the sphere with B and N is better than the sphere with B alone, and good to 0.6 per cent."""
        cases = [(q, c) for rows in (load("sphere_scan"), load("sphere_withheld")["cases"]) for q in rows.values() for c in q["orbits"].values()
                 if q["B"] < 0 and q["r_B"] >= 2.05 and c.get("estimated difference", 1) <= .05]
        self.assertEqual(len(cases), 150)
        for _, c in cases:
            self.assertLess(c["difference"], .043)
            self.assertLess(c["difference with two numbers"], min(.0055, c["difference"]))

    def test_objects_and_their_spheres_in_time(self):
        """The evolutions give the same difference between object and sphere as the frequency domain, also where the predictions failed."""
        rows = load("sphere_evolved")
        self.assertEqual(len(rows), 12)
        for name, q in rows.items():
            self.assertLess(q["transform error"], 1e-6, name)
            for w, a, b in zip(q["frequencies"], q["difference in time"], q["difference"]):
                if w >= .3:
                    self.assertLess(abs(a/b - 1), 1e-3, (name, w))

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
