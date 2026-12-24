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
from bounds import cores, curve, farthest, innermost, layered, least_size, local, meeting, outer_radius, outwards, overtaking, slope_outside, thirds, through, vacuum      # noqa: E402
from fluid import MATTER, Fluid, find, moments, poles, static_response       # noqa: E402
from inspiral import advance                                                 # noqa: E402
from multipoles import responses                                             # noqa: E402
from order import dips                                                       # noqa: E402  interior-response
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

    def test_condition_in_a_star_with_a_crust(self):
        """The excess mass falls in the crust only, where (18f) says; there the least mu that (18f) allows lies between mu and mu_l up to l = 9, no multipole overtakes the excess, and the slopes are in order."""
        star = find(MATTER["SLy"], .1766)
        v, curves = overtaking(star, np.arange(2, 13)), through(star, 0.)[0]
        self.assertLess(abs(curves["r"][int(np.argmax(curves["excess"]))]*star.c - v["from"]), .004)
        self.assertTrue(v["excess"] > .05 and v["room"][0] > .4 and v["room"][1] > .25 and v["room"][7] > 0 and min(v["below"]) > -1e-9 and np.all(np.diff(v["mu"]) > 0))
        ells = np.array([2, 3, 4])
        low, far, common = thirds(ells, responses(star, ells, 1e-11)[0], 1/star.c)                                                                                      # (18h), (18g)
        self.assertTrue(v["vacuum"] > -1e-12 and .05 < low[0] < .12 and .85 < far[0]*star.c < .88 and .14 < common < .15)

    def test_order_of_the_radii_that_the_outer_field_defines(self):
        """(18i): in a star of nuclear matter, and in stars whose density rises outwards somewhere but stays below the mean density inside; the first of them also in weak gravity, where A_l = R_l."""
        ells = np.arange(2, 8)
        for s in [find(MATTER["SLy"], .1766)] + [layered(*body[1:]) for body in dips(6)]:
            A = np.array([outer_radius(l, b) for l, b in zip(ells, responses(s, ells, 1e-11)[0])])*s.c
            self.assertTrue(np.all(np.diff(A) > 0) and A[-1] < 1)
        s = find(MATTER["n=1"], .002, low=1e-4)
        B, R = responses(s, ells)
        self.assertLess(np.abs([outer_radius(l, b)/r - 1 for l, b, r in zip(ells, B, R)]).max(), .003)

    def test_vacuum_with_the_same_acceleration(self):
        """The vacuum that the proof of (18h) puts around the inner part of a star, sinh(sigma) = 1/X: against it mu is smaller in matter and sigma grows more slowly.  Random z, X, density with p >= 0 and rho <= mean density inside."""
        rng = np.random.default_rng(1)
        X = 10**rng.uniform(-3, 1, 4000)
        root = np.sqrt(1 + X**2)
        zv = root - X                                                        # tanh(sigma/2)
        z = zv + (1 - zv)*rng.uniform(0, 1, 4000)                            # p >= 0
        y, yv = (1 - z**2)/2, (1 - zv**2)/2
        a, b = 3*y*rng.uniform(0, 1, 4000), z*X - y                          # 4 pi r^2 rho and 4 pi r^2 p
        excess, slow = (1 + z + X)/2 - (b + a/3)/X, (a + 2*b + yv - y)/(X*root)
        self.assertLess(np.abs((1 + root)/2 - excess - (z - zv)*((1 + z*zv)/(1 - zv**2) - .5) - a/(3*X)).max(), 1e-10)
        self.assertLess(np.abs(1 - slow + (2*z*X - X**2 - 3*y + a)/(X*root)).max(), 1e-10)                                                                      # X' of (19) IR
        self.assertTrue(min(b.min(), slow.min(), ((1 + root)/2 - excess).min()) > -1e-12)

    def test_a_layer_of_matter_changes_the_multipoles_by_convex_amounts(self):
        """Step (a) of the proof of (18h): the change of mu_l where all of them were equal, from the formula and from two vacua; it is concave in l."""
        l, meet, low, high, step = np.arange(2., 9.), .4, .7, 1.1, 3e-7      # sigma from low, where the slopes meet, to high, where the layer is added
        lam = (l - 1)*(l + 2)

        def along(x, v):                                                     # u_l, ln f_l, and the integral of W f f'/(2 sinh^2) with W = 1/sinh^3
            return np.concatenate([lam - v[:7]**2 + 3/np.tanh(x)*v[:7], v[:7], np.exp(2*v[7:14])*v[:7]/(2*np.sinh(x)**5)])
        go = lambda span, u: solve_ivp(along, span, np.concatenate([u, np.zeros(14)]), rtol=1e-13, atol=1e-15, method="DOP853").y[:, -1]                          # noqa: E731
        u, f, part = np.split(go((low, high), l - 1 + 3*meet), 3)
        X, z = 1/np.sinh(high), .8                                           # the layer: z larger than in a vacuum, density half the mean density inside
        zv, y = np.tanh(high/2), (1 - z*z)/2
        a, b = 1.5*y, z*X - y
        lag, slow = (1 + 1/np.tanh(high))/2 - (1 + z + X)/2 + (b + a/3)/X, (a + 2*b + (1 - zv**2)/2 - y)/(X*np.sqrt(1 + X**2))
        self.assertTrue(b > 0 and lag > 0 and slow > 0)
        new = [go((high - slow*h, low - slow*h), u*(1 - 6*lag*h))[:7] for h in (step, -step)]
        change, want = (new[0] - new[1])/(6*step), -2*np.sinh(low)**3*(lag*np.exp(2*f)*u/np.sinh(high)**3 + slow*part)
        self.assertLess(np.abs(change/want - 1).max(), 1e-6)
        self.assertTrue(np.all(np.diff(want) < 0) and np.all(np.diff(want, 2) < 0))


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

    def test_where_two_stars_begin_to_differ(self):
        """(21c) for two Newtonian bodies of layers with the same mass, equal outside 0.7 R, with 60 digits."""
        from mpmath import log, lu_solve, matrix, mp, mpf, pi

        def response(radii, density, l):
            n, a, d = len(radii), [mpf(x) for x in radii], [mpf(x) for x in density] + [mpf(0)]
            jump, k, A, b = [d[i] - d[i + 1] for i in range(n)], 4*pi/(2*l + 1), matrix(n, n), matrix(n, 1)
            for i in range(n):
                gravity = 4*pi/3*sum(jump[j]*a[j]**3 if j < i else d[i]*a[i]**3 for j in range(i + 1))/a[i]**2             # mass inside a_i: the jumps below it and a ball of the density there
                for j in range(n):
                    A[i, j] = (i == j) - k*jump[j]*a[j]**2*min(a[i], a[j])**l/max(a[i], a[j])**(l + 1)/gravity
                b[i] = a[i]**l/gravity
            x = lu_solve(A, b)                                               # displacements of the surfaces in a tide r^l
            return sum(k*jump[j]*a[j]**(l + 2)*x[j] for j in range(n))
        with mp.workdps(60):
            core, rc = mpf("0.4"), mpf("0.7")
            dense = (3*rc**3 - mpf("2.5")*(rc**3 - core**3))/core**3
            a, b = (log(abs(response((rc, "0.85", 1), (3, 2, 1), l)/response((core, rc, "0.85", 1), (dense, "2.5", 2, 1), l) - 1)) for l in (64, 128))
            self.assertLess(abs((b - a)/128/log(rc) - 1), 1e-3)              # rate per 2l + 1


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
