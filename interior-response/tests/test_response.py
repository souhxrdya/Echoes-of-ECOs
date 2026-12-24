"""Response of stars: published numbers, exact limits, positivity.  Less than a minute."""
import unittest

import numpy as np
from scipy.special import spherical_jn

import order
import radii
import stars
from interior.matter import MATTER, Hybrid, Pieces, Polytrope, Star, find
from interior.star import Axial, Polar
from interior.waves import OneLevel, quadrupole, tail
from ladder import Body, speed
from transition import layers, newton


class Choice(unittest.TestCase):
    def test_two_strong_modes(self):
        """A star with a sharp transition whose static response is divided between two modes, one part to two: the stronger one is taken, although the weaker one lies below it and its level is weak."""
        centre = .11570914526553042
        star = Star(Hybrid(MATTER["causal"], .4300510379002712*centre, 2.6009963596728816, 1.), centre)
        q = Body("two phases", star.c, star=star)
        parts = [m[1] for m in q.polar.modes]
        np.testing.assert_allclose(parts[:2], (.3207, .6793), atol=2e-3)
        np.testing.assert_allclose((q.polar.modes[0][0].real, q.z.real, -q.z.imag), (.03517075, .04064095, 6.123e-6), rtol=1e-4)
        self.assertLess(q.polar.g[0]/q.polar.w[0]**2, .02*q.polar.g[1]/q.polar.w[1]**2)


class Stars(unittest.TestCase):
    def test_published_star(self):
        """Love number, slope, frequency and damping of a polytrope and of a star of layered matter against McLoughlin and Solon, table II."""
        R = 1/.15
        u, _, d, _ = stars.static(2, R, "polar")
        for name, rtol in (("n=1", 1e-5), ("SLy", 6e-5)):
            row = stars.study((name, .15, 2))
            mine = row["B"]/R**5/12, row["slope_R"]*R*(u + row["B"]*d)**2/5/R**7, row["mode"][0]*R, 1e5*row["mode"][1]*R
            np.testing.assert_allclose(mine, stars.PUBLISHED[name, .15], rtol=rtol)
            self.assertAlmostEqual(row["damping"][0], 1, delta=.012)          # damping from the static response, the frequency and the axial response
            self.assertAlmostEqual(row["from_static"][0], 1, delta=.004)      # frequency from static numbers

    def test_layers(self):
        """Neighbouring layers of nuclear matter meet without a jump, and few nodes suffice: the first p mode, the most sensitive number, changes by less than 1e-4 in its width."""
        for name in Pieces.TABLE:
            for i, h in enumerate(MATTER[name].h):
                np.testing.assert_allclose(MATTER[name].layer(i, h)[:2], MATTER[name].layer(i + 1, h)[:2], rtol=1e-11)
        few, many = (Body("SLy", .15, nodes=n).lines()[1] for n in (14, 18))
        np.testing.assert_allclose(few, many, rtol=1e-4)

    def test_first_order(self):
        """Polar minus axial response for small compactness against the closed formula, l = 2 and 3."""
        for l in (2, 3):
            row = stars.weak(("n=0.5", l))
            self.assertAlmostEqual(row["limit"], row["formula"], delta=1e-3)

    def test_closed_formula(self):
        """(8b) against (8) at low frequency: equal for w -> 0, first correction 2 beta w^2 log(1/w) with the running of the multipoles, 214/105 for l = 2 and 26/21 for l = 3."""
        for l, beta, w0, delta in ((2, 214/105, .01, .05), (3, 26/21, .04, .12)):
            u, du, d, dd = stars.static(l, 4., "polar")
            B, still = 3*4.**(2*l + 1), -.2*4.**(2*l + 1)
            rho, lam0 = ((du + b*dd)/(u + b*d) for b in (still, B))
            off = []
            for w in (w0, w0/2):
                formula = quadrupole(B - still, w, l)*tail(w, l)
                off.append((OneLevel(lam0, w, 4., lambda t: rho + 0*t, l, guess=formula/w).gamma/formula - 1)/w**2)
            self.assertLess(off[1]*(w0/2)**2, 3e-3)
            self.assertAlmostEqual((off[1] - off[0])/np.log(2), 2*beta, delta=delta)

    def test_reference(self):
        """M/R and the static response determine the polytrope."""
        star = find(Polytrope(.8), .2)
        p = Polar(star, 2, 24)
        self.assertAlmostEqual(stars.reference(.2, stars.static_response(float(p(0.).real), 2, p.R))[0], .8, delta=1e-4)

    def test_two_layers(self):
        """A density jump: both modes of an incompressible star, extrapolated to M/R = 0, against Newtonian theory."""
        (one, strengths), (two, _) = (layers(.5, .6, c) for c in (.001, .002))
        np.testing.assert_allclose(2*np.array(one) - two, newton(2, .6, .5), rtol=2e-5)
        self.assertTrue(np.all(strengths > 0))

    def test_positive(self):
        """Im lambda/Im t > 0 at complex t, and positive strengths, for a polytrope and for a star with a phase transition."""
        low = MATTER["n=0.5"]
        hybrid = Star(Hybrid(low, .10, .6, .8), .16)
        for star in (find(low, .20), hybrid):
            p = Polar(star, 2, 20)
            rng = np.random.default_rng(1)
            for size, angle in zip(10**rng.uniform(-3, 1.5, 20), rng.uniform(.02, np.pi - .02, 20)):
                t = size/p.R**2*np.exp(1j*angle)
                self.assertGreater((p(t)/t.imag).imag, 0)
            t, g = p.levels((6/p.R)**2)
            self.assertGreater(len(g), 2)
            self.assertTrue(np.all(np.abs(t.imag) < 1e-6*np.abs(t.real)) and np.all(g.real > 0))

    def test_sum_over_levels(self):
        """The slope at t = 0 is the sum of g/w^4: no linear term.  What is missing after many levels falls like one over the last frequency."""
        p = Polar(find(MATTER["uniform"], .15), 2, 40)
        slope = float((p(1e-5/p.R**2) - p(-1e-5/p.R**2)).real/2e-5*p.R**2)
        t, g = p.levels((40/p.R)**2)
        missing = 1 - np.cumsum(g.real/t.real**2)/slope
        k = np.searchsorted(-t.real, (20/p.R)**2)
        self.assertLess(missing[-1], .02)
        self.assertAlmostEqual(missing[-1]/missing[k], .5, delta=.08)

    def test_effective_radii(self):
        """R_2 <= R_3 <= R_4 <= R for fluids.  Layers against the exact Love numbers of the polytrope n = 1; random layered bodies; a relativistic star; the gravastar with the same quadrupole response has it the other way round."""
        r = np.linspace(0, 1, 2001)[1:]
        rho = np.sinc(r - r[0]/2)
        for l, x in zip(radii.L, radii.newton(r[None], rho[None])[0]):
            y = np.pi*spherical_jn(l, np.pi, True)/spherical_jn(l, np.pi)
            self.assertAlmostEqual(3/(4*(l - 1))*x**(2*l + 1), (l - y)/(2*(l + 1 + y)), delta=2e-6)
        self.assertGreater(radii.random_bodies(500)[0].min(), 1 - 1e-12)
        star, uniform = (stars.with_response((m, 5321., 2)) for m in ("n=1", "uniform"))
        B3 = [Body(x["matter"], x["c"], 3).B for x in (star, uniform)]
        shell = radii.hollow(("GS", .2449, speed(5321., .2449)))
        self.assertAlmostEqual(shell[0], 5321., delta=1e-3)
        self.assertGreater(B3[0], 1.2*B3[1])
        self.assertLess(shell[1], .5*B3[1])

    def test_string(self):
        """One equation for the static fields of all multipoles (18): closed form of the uniform star; a polytrope and a star with density jumps against the spectral code; every step of the proof of the order (20)."""
        for c in (.05, .3):
            for l, B in zip(radii.L, radii.static_responses(find(MATTER["uniform"], c))):
                self.assertAlmostEqual(order.uniform_response(l, 1/c)/B, 1, delta=1e-11)
        self.assertAlmostEqual(order.lowest_response(2), 1296/5/(308 - 81*np.log(3)), delta=1e-13)      # Damour and Nagar (2009), equation (114)
        for body in (("n=1", .2), ("layers", .6, ((.02, 100., np.inf), (.3, 5., np.inf), (.6, 10., 1.)))):
            row = order.check(body)
            star = radii.layered(*body[1:]) if body[0] == "layers" else find(MATTER[body[0]], body[1])
            np.testing.assert_allclose(row["B"][:3], radii.static_responses(star), rtol=1e-8)
            self.assertLess(row["steps"].max(), 1e-10)
            self.assertGreater(np.diff(np.append(row["radii"], 1/row["c"])).min(), 0)

    def test_axial_frequency(self):
        """Axial levels do not involve the matter: a uniform star at small compactness has those of flat space, zeros of j_2."""
        p = Polar(find(MATTER["uniform"], .002, low=.0005), 2, 24)
        t, _ = Axial(p).levels((10/p.R)**2)
        np.testing.assert_allclose(np.sqrt(-t.real)*p.R, [5.7634592, 9.0950113], rtol=5e-3)


if __name__ == "__main__":
    unittest.main()
