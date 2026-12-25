"""Section 1 of DERIVATION.md.  python -m unittest tests.test_tide"""
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

import store                                                                 # noqa: E402, F401  before numpy
import numpy as np                                                           # noqa: E402
from numpy.polynomial.legendre import Legendre                               # noqa: E402
from scipy.linalg import eigh                                                # noqa: E402

import ritz                                                                  # noqa: E402
from bodies import matched                                                   # noqa: E402
from flows import Flows, Layers, change_of_time, one_loss                    # noqa: E402
from fluid import MATTER, Fluid, Star                                        # noqa: E402
from layers import Several, two_boundaries                                   # noqa: E402
from layers import Layers as Two                                             # noqa: E402
from reacting import Reacting, answer, diffusing, relaxing                   # noqa: E402
from tide import PHASE, at_rest, kappa, random_law, verdict                  # noqa: E402


class Newtonian(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.q = q = ritz.Ritz()
        cls.f = f = q.flows()
        cls.kappa, cls.cap, cls.mean = f["Ks"] - f["Kb"], f["Ks"] - f["B"]**2/f["S1"], f["S1"]/f["B"]

    def z(self, w, more):
        return (self.q.B(-1j*w, more) - self.q.B(-1j*w))/w**2/self.kappa

    def test_static_response_and_flow_in_closed_form(self):
        self.assertAlmostEqual(self.f["B"], 12*(15 - np.pi**2)/(2*np.pi**2), 9)
        for profile in (ritz.polytrope, ritz.parabola):
            self.assertAlmostEqual(ritz.Ritz(profile).flows()["Ks"]/ritz.volume_preserving(profile), 1, 7)

    def test_moments_do_not_know_the_reaction(self):
        q, f = self.q, self.f
        for more in (.03*q.ce2, 2*q.ce2*np.exp(-(q.r/.4)**2)):               # frozen composition: all loss sits in modes
            lam, X = eigh(q.C + q.form(more*q.rho, q.div), q.M)
            b, up = q.N*(q.p @ q.M @ X)**2, lam > 1e-9
            self.assertAlmostEqual(np.sum(b[up]), f["S1"], 8)
            self.assertAlmostEqual(np.sum(b[up]/lam[up]), f["B"], 8)
            self.assertAlmostEqual(np.sum(b[up]/lam[up]**2)/f["Ks"], 1, 5)
            for w in (.2, .4, .6):                                           # (5)
                low = up & (lam < w*w)
                self.assertLess(np.sum(b[low]/lam[low]**2), self.cap/(1 - 2*w*w/self.mean))

    def test_disc(self):
        rng, w = np.random.default_rng(3), 1e-2
        for i in range(60):
            law, Y = random_law(rng, w, i % 3)
            z = self.z(w, law(-1j*w, self.q.r, self.q.ce2))
            self.assertLess(verdict(z, 0. if Y is None else Y(self.q.r))[0], 1 + 1e-3)
            self.assertGreater(z.imag, 0)

    def test_largest_friction_is_reached(self):
        """zeta = w rho^3 (U - (rV)')/(rho'^2 U) gives z = (1 + i)/2."""
        q, w = self.q, 3e-3
        x = q.solve(1e-4, np.ones(len(q.r))) - q.solve(1e-4)
        U, V = q.U @ x, q.V @ x
        slope = Legendre.fit(q.r, q.r*V, 45, domain=[0, 1]).deriv()(q.r)
        rho, drho, _, _ = ritz.polytrope(q.r)
        ratio = (U - slope)/U
        self.assertGreater(ratio[q.r > .02].min(), 0)                        # it vanishes at the centre
        zeta = w*rho**3/drho**2*np.maximum(ratio, 0)
        self.assertLess(abs(self.z(w, -1j*w*zeta/rho) - (1 + 1j)/2), 2e-4)

    def test_whole_friction(self):
        """2/pi int Im B dw/w^3 = N K_s = -dB/ds^2 at rest, for viscosity."""
        q, s = self.q, 1e-5
        y = q.solve(s, s*q.ce2)
        self.assertAlmostEqual(q.N*(y @ q.M @ y + y @ q.form(q.ce2*q.rho, q.div) @ y/s)/self.f["Ks"], 1, 4)


class TwoBoundaries(unittest.TestCase):
    def test_limit_at_any_frequency(self):
        """The exact form of (7) for bodies with two boundaries of different resistance; the code for many layers against the one for two."""
        a, ratio = .6, 2.5
        one = Two(a, ratio)
        many = Several([a, 1.], [one.r2, one.r1])
        factor = [many.B(-1j*z, R)[0]/one.B(z, c) for z in (.3, 2 + .1j) for R, c in ((None, 0.), ((0.,), 1.))]
        self.assertLess(np.ptp(np.real(factor))/abs(factor[0]), 1e-12)
        r = two_boundaries(5, seed=9)
        self.assertLess(max(r["largest_ratio"].values()), 1 + 1e-7)
        self.assertGreater(r["largest_imaginary_part"], .45)


class Relativistic(unittest.TestCase):
    def test_weak_gravity(self):
        """The two codes have nothing in common but the physics: the friction of a relaxing polytrope for M/R -> 0."""
        q, w = ritz.Ritz(), .3
        T = 2.
        want = q.B(-1j*w, .5*q.ce2*(-1j*w*T)/(1 - 1j*w*T)).imag
        got = []
        for h in (.005, .01):
            star = Star(MATTER["n=1"], h, 1e-12)
            w0 = star.c**1.5
            p = Reacting(star, 2, 26, extra=lambda s, p: .5*np.where(np.isfinite(p.cs2), p.cs2, 0)*(s*T/w0)/(1 + s*T/w0))                # noqa: B023
            got.append((star.c, answer(p, w*w0).imag*star.c**5))
        (a, x), (b, y) = got
        self.assertLess(abs((x - (y - x)/(b - a)*a)/want - 1), 1e-3)

    def test_limits_of_the_solver(self):
        star = matched("heavy")[1]
        for c, tau in ((0., np.inf), (1., 0)):
            z = .8*star.c**1.5
            self.assertLess(abs(Reacting(star, 2, 14, law=lambda s: c).at(z)/Fluid(star, 2, 14, tau=tau).at(z) - 1), 1e-9)               # noqa: B023

    def test_disc(self):
        star = Star(MATTER["n=1"], .2, 1e-12)
        B, k, w0, _ = kappa(star)
        w, rng = 1e-2*w0, np.random.default_rng(8)
        e = answer(Reacting(star, 2, 28), w)
        for i in range(12):
            law, Y = random_law(rng, w, i % 3, .5, .7)
            p = Reacting(star, 2, 28, extra=lambda s, p: law(s*p.lapse[0]/p.lapse, p.r/p.R, np.where(np.isfinite(p.cs2), p.cs2, 0.)))    # noqa: B023
            z = (answer(p, w) - e)/w**2/k
            y = 0. if Y is None else Y(p.r/p.R)*float(np.max(p.lapse[0]/p.lapse))
            self.assertLess(verdict(z, y)[0], 1.005)

    def test_inertia_of_circulating_matter(self):
        """The kinetic form (9a), with the frames that are dragged along, gives the kappa that the solver finds from two fields."""
        star = Star(MATTER["n=1"], .2, 1e-12)
        B, k, w0, _ = kappa(star)
        q = Layers(star)
        f = Flows(q)
        self.assertLess(abs(f.kappa()/(k*w0**2) - 1), 2e-6)
        self.assertGreater(abs(Flows(q, drag=False).kappa()/(k*w0**2) - 1), .02)
        self.assertGreater(f.least(), 0)
        star = matched("polytrope")[1]
        k, w = Flows(Layers(star)).jump()
        stored = {r["star"]: r for r in store.load("tide_jump")}["polytrope"]
        self.assertLess(abs(k/stored["kappa_jump"]/stored["B"] - 1), 1e-4)
        self.assertLess(abs(w/stored["wg"] - 1), 1e-3)

    def test_loss_from_the_flows(self):
        """Equation (6) in general relativity: the whole complex z of a slow tide with bulk viscosity, without the solver."""
        r = one_loss(("n=1", .2, .01))
        self.assertGreater(max(v["full"].imag for v in r["rows"]), .4)
        self.assertLess(max(abs(v["full"] - v["flows"]) for v in r["rows"]), 3e-4)

    def test_boundary_at_any_frequency(self):
        """With both limits taken at the same frequency (7) is exact for a boundary; a constant resistance puts z on the circle."""
        star = matched("polytrope")[1]
        fast, slow = Reacting(star, law=lambda s: 1.), Reacting(star)
        for x in (.2, .7):
            w = x*star.c**1.5
            a, b = answer(fast, w), answer(slow, w)
            for T in (.1, 1., 10.):
                z = (answer(Reacting(star, law=relaxing(T/w)), w) - a)/(b - a)
                self.assertLess(abs(abs(2*z - 1) - 1), 1e-6)
                z = (answer(Reacting(star, law=diffusing(T/w)), w) - a)/(b - a)
                self.assertLess(abs(abs(z)**2/(z.real + z.imag) - 1), 1e-6)

    def test_change_of_time(self):
        """Another time coordinate moves the shift, but has no kinetic energy: the step on which the positivity of (9a) rests."""
        for name, h in (("n=1", .5), ("uniform", .4)):
            matter, gravity = change_of_time(Layers(Star(MATTER[name], h, 1e-12)), 5)
            self.assertGreater(matter, 0)
            self.assertLess(abs(gravity/matter + 1), 1e-10)

    def test_diffusion_at_a_boundary(self):
        """Y = 1: Im z at most 1.207 in a slow tide."""
        star = matched("polytrope")[1]
        fast, slow = Reacting(star, law=lambda s: 1.), Reacting(star)
        w0 = star.c**1.5
        k = at_rest([(answer(fast, 1j*x*w0) - answer(slow, 1j*x*w0)).real/(x*w0)**2 for x in (.01, .02, .03)], (.01, .02, .03))
        w = .02*w0
        z = [(answer(Reacting(star, law=diffusing(T)), w) - answer(fast, w))/w**2/k for T in np.geomspace(1e-7, 1e-1, 25)/w0]
        self.assertLess(max(verdict(v, 1.)[0] for v in z), 1.005)
        self.assertTrue(1.1 < max(v.imag for v in z) < 1.215)

    def test_phase(self):
        """(10) for equal masses and a constant delay is -(225/4096)(1/eta) Xi u^3 ln u: its slope in ln w is a third of the factor."""
        self.assertAlmostEqual(2*PHASE*.5*18, 225/4096*4/3, 14)


if __name__ == "__main__":
    unittest.main()
