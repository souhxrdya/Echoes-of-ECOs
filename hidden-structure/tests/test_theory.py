"""The statements of DERIVATION.md.  python -m unittest tests.test_theory"""
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

import store                                                                 # noqa: E402, F401  before numpy
import numpy as np                                                           # noqa: E402
from scipy.integrate import solve_ivp                                        # noqa: E402

from bodies import matched                                                   # noqa: E402
from bounds import cores, curve, farthest, innermost, least_size, local, meeting, outwards, slope_outside, through      # noqa: E402
from fluid import MATTER, Fluid, find, moments, poles, static_response       # noqa: E402
from inspiral import advance                                                 # noqa: E402
from multipoles import responses                                             # noqa: E402
from newton import excess, fourth_moment, largest_mean, log_radii, rate, solid, three_moments, threshold, two_layers, weak      # noqa: E402


class ReactionLaw(unittest.TestCase):
    def test_static_response_of_any_multipole(self):
        star = matched("polytrope")[1]
        for l in (2, 3, 5):
            a, b = (float(Fluid(star, l, 18, tau=tau)(0.).real) for tau in (np.inf, 0))
            self.assertLess(abs(a/b - 1), 1e-10)
        for star, factor in ((find(MATTER["n=1"], .1), 3), (find(MATTER["SLy"], .1766), 4)):                               # the crust of the second has slow oscillations that the nodes do not resolve
            a, b = (static_response(Fluid(star, 2, 24, frozen=law).static(), 2, star.radius/star.mass) for law in (None, lambda c2, x: factor*c2))          # noqa: B023
            self.assertLess(abs(a/b - 1), 1e-6)

    def test_window(self):
        star = matched("crust")[1]
        for tau in (np.inf, 0):
            w, b = poles(Fluid(star, 2, 14, tau=tau), 2.4*star.c, .02*star.c**1.5)
            S, mean, spread = moments(w, b)
            share = b/w**2/S[0]
            self.assertLess(np.max((w**2/mean - 1)**2*share/(1 - share))/spread, 1 + 1e-9)


class Inspiral(unittest.TestCase):
    def test_phase_of_a_constant_response(self):
        for q in (.4, 1., 3.):                                               # -(39/2) (3/(128 eta)) Lambda~ x^(5/2) in the phase of the Fourier transform, that is d^2/dW^2 of it = 2/(dW/dt)
            m, W, Lambda = 1 + q, 1e-3, 400.
            known = -39/(128*q/m**2)*16/13*(1 + 12*q)*Lambda/m**5*(m*W)**(5/3)
            self.assertAlmostEqual(advance(W, np.array([1e6]), np.array([0.]), 18*Lambda, q)/known, 1., places=12)


class Radius(unittest.TestCase):
    def test_least_radius_from_two_outer_fields(self):
        """(18g) becomes (18b) in weak gravity, lies below the radius, and its equation gives the slopes of the outer fields."""
        ells = np.array([2, 3])
        for c, near in ((.005, 4e-4), (.1, .01)):
            star = find(MATTER["n=1"], c, low=1e-3)
            B, R = responses(star, ells)
            r = meeting(ells, B, 1/star.c)*star.c
            self.assertLess(abs(r - R[0]*star.c*np.exp(least_size(np.log(R[1]/R[0])))), near)
            self.assertGreater(r, R[0]*star.c)
            self.assertLess(r, 1.)
            self.assertGreater(farthest(2, B[0], 1/star.c)*star.c, 1.)
        want = [(slope_outside(int(l), b, 12.) - l + 1)/3 for l, b in zip(ells, B)]                                       # (18a) through the star and on to r = 12 M
        self.assertLess(np.abs(through(star, 12., ells)[1] - want).max(), 1e-8)


class Depth(unittest.TestCase):
    def test_how_far_a_change_inside_is_seen(self):
        """(21a): two cores with the same mass inside 0.5 R, uniform and dense, under the same outer layers; (21b) and the range of B_l."""
        star, l = find(MATTER["n=1"], .1766), 3                              # no kinks in the matter: one integration from r_c to R
        a, y = innermost(star)
        rc, law = .5*star.radius, star.law(.5*star.radius)

        def both(t, y):
            z = local(np.exp(t), y[0], y[1], law)[1]
            return np.append(outwards(t, y[:5], law, np.array([l, l])), (2*l - 2 + 3*(y[3] + y[4]))/z)
        y = solve_ivp(outwards, (np.log(a), np.log(rc)), y, args=(law, np.array([], int)), rtol=1e-11, atol=1e-13, method="DOP853").y[:, -1]
        W = local(rc, y[0], y[1], law)[2]**2*np.exp(y[0])/rc
        end = solve_ivp(both, (np.log(rc), np.log(star.radius)), [*y, 0., 1., 0.], rtol=1e-11, atol=1e-13, method="DOP853").y[:, -1]
        W /= local(star.radius, 0., end[1], None)[2]**2/star.radius
        self.assertLess(abs((end[4] - end[3])/(W*np.exp(-end[5])) - 1), 1e-8)
        _, B, change, most = cores(star, .5)
        for (uniform, dense), a, b in zip(B, change, most):
            self.assertTrue(dense < 1 < uniform and 0 < a < b)


class Newton(unittest.TestCase):
    def test_moments_of_the_uniform_star(self):
        a, step = np.array([1.]), np.array([1.])
        for l in (2, 3, 4):
            w2 = 2*l*(l - 1)/(2*l + 1)
            S = np.append(three_moments(a, step, l), fourth_moment(a, step, l))
            np.testing.assert_allclose(S/S[0], w2**np.arange(4), rtol=1e-12)
        self.assertAlmostEqual(three_moments(a, step)[0], 9., places=12)

    def test_equation_of_the_radii_and_their_order(self):
        rng, k = np.random.default_rng(1), 2*np.arange(2, 7) + 1.
        for _ in range(30):
            x = np.append(np.sort(rng.random(4)), 1.)
            step = 10**rng.uniform(-2, 1, 5)
            y = log_radii(x, step, np.arange(2, 7))
            self.assertGreater(np.diff(y).min(), -1e-13)
            self.assertLessEqual(y[-1], 1e-13)
            d = 1e-6                                                         # a thin shell of the density at the surface on top
            more = log_radii(np.append(x[:-1], 1 + d), step, np.arange(2, 7)) + np.log(1 + d)
            m = np.sum(step*x**3)
            np.testing.assert_allclose((more - y)/np.log(1 + step[-1]*((1 + d)**3 - 1)/m), rate(-y, k), rtol=1e-4)
        s = np.linspace(1e-3, 3, 200)
        self.assertGreater(min(np.diff([rate(s, q) for q in k], axis=0).min(), np.diff(rate(s, 5.)).min()), 0)

    def test_bound_of_the_mean_and_of_three_multipoles(self):
        self.assertAlmostEqual(largest_mean(2), ((35/39)**.5*8575/8112)**.4, places=10)                                    # the constant of Ragazzo 2020
        self.assertAlmostEqual(largest_mean(3), 1., places=9)
        rng = np.random.default_rng(3)
        for _ in range(300):
            v = log_radii(np.append(np.sort(rng.random(3)), 1.), 10**rng.uniform(-3, 3, 4))
            if v[1] - v[0] > 1e-5:
                self.assertGreater((v[2] - v[1])/curve(v[1] - v[0]), 1 - 1e-7)

    def test_excess_mass_that_a_multipole_sees(self):
        v = excess(np.random.default_rng(5), 600, 20)
        self.assertEqual(v["algebra"], ["0"]*5)
        self.assertGreater(v["least_above_moment"], -1e-12)
        self.assertLess(max(v["largest_mean"]), largest_mean(2) + 1e-12)
        self.assertGreater(v["least_curvature"], 2 - 1e-12)                  # exactly 2 where ln(R/R^) = 0
        self.assertLess(v["equation"], 1e-4)
        self.assertGreater(v["smallest_step_of_the_seen_mass"], -1e-12)
        self.assertGreater(min(v["further_over_bound"], v["radius_over_bound"]), 1 - 1e-7)
        self.assertLess(max(q["over_bound"] for q in v["rising"]), .9)       # the bound needs a density that does not rise outwards

    def test_jump_that_an_avoided_crossing_needs(self):
        self.assertAlmostEqual(threshold(2), (3 + 321**.5)/12, places=12)
        self.assertAlmostEqual(threshold(3), 2., places=12)
        for l in (2, 3):
            for off, part in ((-.01, .12), (.01, .45)):                      # just below the threshold the second mode stays weak, just above it reaches one half
                second = max(two_layers(a, threshold(l) - 1 + off, l)[1].min() for a in np.linspace(.01, .99, 3000))
                self.assertTrue(second < part if off < 0 else second > part, (l, off, second))
        w2, part = two_layers(.6, 2., 2)
        S = three_moments(np.array([.6, 1.]), np.array([2., 1.]))            # closed forms of the moments
        mean = np.dot(part, w2)
        self.assertAlmostEqual(np.dot(part, w2**2)/mean**2, S[0]*S[2]/S[1]**2, places=12)
        self.assertAlmostEqual(3*mean/(1 + 2*.6**3), S[1]/S[0], places=12)

    def test_small_jump(self):
        for l in (2, 3):
            for field in (0, 1):
                w2, part = two_layers(.6, 1e-4, l, field)
                self.assertLess(abs(np.sqrt(part[0]*w2[0]/(1/3 - field/(2*l + 1)))/1e-8/weak(.6, l, field) - 1), 3e-4)
        a = np.linspace(.6, .85, 2501)                                       # with the field held fixed: frequency and largest coupling as in Counsell et al. (2025)
        self.assertLess(abs(a[np.argmax(weak(a, 2, 0))] - .726), 1e-3)
        self.assertLess(abs(two_layers(.6, 1e-4, 2, 0)[0][0]/(1e-4/3*6/5*(1 - .6**5)) - 1), 3e-4)

    def test_solid_sphere(self):
        for l in (2, 3, 4):
            for mu in (.01, 1.):
                self.assertAlmostEqual(solid(l, 1e-4, mu)*(1 + (2*l*l + 4*l + 3)/l*mu), 1., places=9)


if __name__ == "__main__":
    unittest.main()
