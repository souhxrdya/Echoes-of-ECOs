"""Sections 2 to 4 of DERIVATION.md.  python -m unittest tests.test_boundary"""
import hashlib
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

import store                                                                 # noqa: E402  before numpy
import numpy as np                                                           # noqa: E402

import kinetics                                                              # noqa: E402
from bodies import matched                                                   # noqa: E402
from fluid import Fluid, poles                                               # noqa: E402
from front import linear, steady, swing                                      # noqa: E402
from kinetics import HBARC, LIGHT                                            # noqa: E402
from layers import Layers, relations                                         # noqa: E402
from reacting import Reacting, answer, diffusing, relaxing                   # noqa: E402
from ringing import DIFFUSION, N, RELAXATION, Levels, impedance, newton, numbers, radiated, strongest                 # noqa: E402


class Front(unittest.TestCase):
    def test_heat_of_a_steady_front(self):
        for gamma, a0 in ((1e-6, .01), (1e-3, .3), (.1, .1)):
            v, heat = steady(a0, gamma)
            self.assertLess(abs(heat/(a0 - a0*a0/2) - 1), 1e-7)              # (16)
        v, heat = steady(.1, 1e-3, .75)                                      # the way back: a converted baryon lacks .75 units
        self.assertLess(abs(heat/(.075 - .005) - 1), 1e-7)

    def test_oscillating_front(self):
        """Solved in time: the correct condition conserves energy and agrees with (12) and (14); the published one makes more heat than it is given."""
        w, gamma, L = 1e-2, 1e-2, 150.
        c, given, heat = swing((1e-3, w, gamma, L, "correct", 60, 2))
        self.assertLess(abs(c/linear(w, gamma, L) - 1), .04)
        self.assertLess(abs(heat/given - 1), .01)
        c, given, heat = swing((1e-3, w, gamma, L, "published", 60, 2))
        self.assertGreater(heat/given, 50)
        self.assertGreater(abs(c), .8)


class Boundary(unittest.TestCase):
    b = {r["name"]: r for r in store.load("kinetics_boundaries")}["crust"]

    def test_shortest_time(self):
        """(13) in closed form."""
        pf = HBARC*(3*np.pi**2*self.b["n"])**(1/3)
        self.assertLess(abs(kinetics.natural(self.b)/(4/3*pf/self.b["mu"]*LIGHT/self.b["g"]/(1 - self.b["ratio"])) - 1), 1e-6)

    def test_strong_oscillation_of_a_blocked_boundary(self):
        for A, E0 in ((10., 100.), (30., 300.)):
            self.assertLess(abs(kinetics.blocked_swing(A, E0, 1.)/(1j*A**2/(4*E0**2)) - 1), .01)                      # (15)
        T = 1.
        part = float(kinetics.blocked(T, 0., 100.))
        self.assertLess(abs(kinetics.blocked_swing(.01, 100., 1., T)/(1/(1 - 1j/part)) - 1), .02)                     # weak oscillation: (12)


class Lines(unittest.TestCase):
    def test_two_layers(self):
        for a, ratio, l in ((.5, 2.2, 2), (.7, 1.9, 2), (.6, 3., 3)):
            r = relations(a, ratio, l)
            self.assertLess(abs(r["W_times_shares"] - 1), 1e-5)              # (20)
            self.assertLess(r["impedance_error"], 1e-4)                      # (21)
            self.assertLess(abs(r["rapid_from_three_numbers"]/r["rapid"][0] - 1), 1e-6)
            self.assertTrue(r["lines"][0] < r["rapid"][0] < r["lines"][1] < r["rapid"][1])                            # they alternate
            self.assertTrue(np.all(r["W_over_w"] < 0))

    def test_growing_fields_never_find_a_line(self):
        """-1/(s F(s)) is positive for growing fields: no conversion time makes a stable star unstable."""
        p, star = Layers(.6, 2.5), Reacting(matched("polytrope")[1], 2, N)
        for s in (.1, 1., 10.):
            self.assertLess(p.impedance(1j*s).real, 0)
            self.assertLess(impedance(star, 1j*s*star.R**-1.5).real, 0)

    def test_every_kinetics_from_one_function(self):
        star = matched("polytrope")[1]
        z, share = strongest(star, np.inf)
        p = Reacting(star, 2, N)
        for law in (relaxing(3/z[1].real), relaxing(300/z[1].real), diffusing(100/z[1].real)):
            y = newton(Reacting(star, 2, N, law=law), z[1])
            c = law(-1j*y)
            self.assertLess(abs(impedance(p, y)*(1 - c)/c - 1), 1e-7)        # (17)

    def test_three_numbers(self):
        """The largest damping of the surviving line, from the slowly converting star; the waves are added."""
        star = matched("polytrope")[1]
        z, share, W, wg2 = numbers(star)
        level = Levels(z, W, wg2)
        times = np.geomspace(1e3, .1, 400)/z[1].real
        path = level.path(1, RELAXATION, times)
        i = int(np.argmax(-path.imag/path.real))
        y = newton(Reacting(star, 2, N, law=relaxing(times[i])), path[i])
        self.assertLess(abs((y - path[i])/y.imag), .03)
        self.assertLess(abs(y.imag/y.real + .0289), 1e-4)
        self.assertLess(np.max(np.abs(DIFFUSION(2., 3.) - 6**.5)), 1e-12)

    def test_which_line_survives(self):
        """(22) and (23) for two poles, 1/F = W1/(z - w1) + W2/(z - w2), and the record of eleven stars."""
        rng = np.random.default_rng(5)
        for _ in range(20):
            (a, b), theta = -rng.uniform(.02, 1, 2), rng.choice([90., 45.])*np.pi/180
            z = np.array([0j, 1 + 0j])
            for x in np.exp(-1j*theta)*np.geomspace(1e6, 1e-6, 2000):        # x (z - w1)(z - w2) = W1 (z - w2) + W2 (z - w1), w1 = 0, w2 = 1
                r = np.roots([x, -x - a - b, a])
                z = r if abs(r[0] - z[0]) + abs(r[1] - z[1]) < abs(r[1] - z[0]) + abs(r[0] - z[1]) else r[::-1]
            if abs(a/b/np.tan(theta/2)**2 - 1) > .05:
                self.assertEqual(abs(z[0] - a/(a + b)) < 1e-3, a/b < np.tan(theta/2)**2)
            q = np.geomspace(1e-3, 1e3, 4001)                                # a line alone, from its slow place 0 to its rapid place 1 or -1
            for way in (1, -1):
                path = way/(1 - way*q*np.exp(-1j*theta))
                self.assertAlmostEqual(-path.imag.min(), np.tan(theta/2)**-way/2, 5)
        cases = [q for r in store.load("ringing_fates") for q in r["rows"]]
        self.assertEqual(len(cases), 44)
        self.assertTrue(all(q["survives"] == q["foretold"] for q in cases))
        self.assertTrue(all(.99 < q["largest"]/q["law"] < 1.62 for q in cases if q["survives"]))

    def test_radiated_part(self):
        star = matched("crust")[1]
        z, _ = strongest(star, np.inf)
        self.assertLess(abs(radiated(Reacting(star, 2, N, law=lambda s: 0.), z[0]) - 1), 1e-9)
        p = Reacting(star, 2, N, law=relaxing(1e3/z[0].real))
        y = newton(p, z[0])
        self.assertLess(abs(radiated(p, y)*y.imag/z[0].imag - 1), 1e-3)

    def test_what_a_slow_tide_loses(self):
        """Slow, rapid and one more law give the response for all of them, and a line that is passed takes what its strength says, however fast the boundary converts, as long as the line is narrow."""
        star = matched("polytrope")[1]
        (w1, *_), (b1, *_) = poles(Fluid(star, 2, N), .2)
        slow, rapid, half = (Reacting(star, 2, N, law=lambda s, c=c: c) for c in (0., 1., .5))
        x, g = np.polynomial.legendre.leggauss(24)
        t, h = np.pi*(x + 1)/2, .48*w1
        z, dz = .1*w1 + h*(1 - np.cos(t)) + .5j*h*np.sin(t), (h*np.sin(t) + .5j*h*np.cos(t))*np.pi*g/2                # an arc above the lines
        B = np.array([[answer(p, y) for p in (slow, rapid, half)] for y in z])
        q = (B[:, 0] - B[:, 1])/(B[:, 2] - B[:, 1]) - 1
        self.assertLess(abs(np.sum(B[:, 0]/z*dz).imag/(np.pi/2*b1/w1**2) - 1), 1e-5)
        for wt, part in ((3000, .01), (300, .06)):
            all_ = B[:, 1] + (B[:, 0] - B[:, 1])/(1 + q/(-1j*z*wt/w1))
            self.assertLess(abs(all_[7]/answer(Reacting(star, 2, N, law=relaxing(wt/w1)), z[7]) - 1), 1e-10)
            self.assertLess(abs(np.sum(all_/z*dz).imag/(np.pi/2*b1/w1**2) - 1), part)


class Record(unittest.TestCase):
    def test_prediction_is_the_committed_one(self):
        text = (HERE/"results"/"foresee_prediction.json").read_bytes().replace(b"\r\n", b"\n")
        self.assertEqual(hashlib.sha256(text).hexdigest(), "042c464a5c921d603e4ddb467dedf65b11c74d38aa8861c3358a4c4e11b6b699")
        said, found = store.load("foresee_prediction")["stars"], store.load("foresee_outcome")["stars"]
        self.assertEqual([r["name"] for r in said], [r["name"] for r in found])
        for a, b in zip(said, found):
            self.assertAlmostEqual(b["errors"]["rapid_line"], a["rapid_line"]/b["rapid_line"] - 1, 12)


if __name__ == "__main__":
    unittest.main()
