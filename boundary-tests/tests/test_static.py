"""Static solutions and the coefficient B: closed forms, an independent interior solution, published limits."""
import math
import unittest

import mpmath as mp
import numpy as np

from eco_boundary import frequency as F, static as S


class Static(unittest.TestCase):
    def test_two_solutions(self):
        r = np.array([2.0001, 2.5, 3.3, 4., 40.])
        self.assertTrue(np.allclose(S.dU(r)*S.D(r) - S.U(r)*S.dD(r), 5, rtol=1e-11))
        self.assertAlmostEqual(float(S.D(400.))*400**2, 1 + 5/6*2/400, places=4)

    def test_wormhole_and_mirror_with_forty_digits(self):
        mp.mp.dps = 40
        d = lambda r: 5*r**3*mp.quad(lambda u: 1/(u**5*(u - 2)), [r, 2*r, 20*r, mp.inf])
        for r0 in (2.0005, 2.05, 3.):
            r = mp.mpf(r0)
            v = d(r)
            slope = 3*(1 - 2/r)/r*v - 5/r**3
            outside = -2*(r - 2)/r**2 - slope/v
            b = (3*r**2*(1 - 2/r) - outside*r**3)/(outside*v - slope)
            self.assertLess(abs(float(b/S.response(("WH", r0))[0] - 1)), 1e-11)
            self.assertLess(abs(float(-r**3/v/S.response(("WALL", float(S.x_of_r(r0)), None))[0] - 1)), 1e-10)

    def test_gravastar_interior(self):
        for c in (.4, .47):                                                   # low-frequency limit of the dynamical interior solution
            _, u, du = F.inner_start(("GS", c), 1e-4)
            self.assertLess(abs((du/u)[0].real/S.gravastar_log_derivative(c) - 1), 1e-6)

    def test_published_love_numbers(self):
        """arXiv:1701.01116, Table I, for objects close to the horizon; k = B/12."""
        published = {"mirror": lambda q: 32/(5*(25 + 12*q)), "gravastar": lambda q: 32/(5*(43 - 12*math.log(2) + 18*q)),
                     "wormhole": lambda q: 16/(5*(31 + 12*q)), "wormhole with its shell": lambda q: 16/(5*(25 + 12*q))}
        gap = []
        for xi in (1e-5, 1e-7):                                               # the formulas hold for xi -> 0
            r0, q = 2*(1 + xi), math.log(xi)
            shell = S.shell_states(r0)
            found = {"mirror": S.response(("WALL", float(S.x_of_r(r0)), None))[0], "gravastar": S.response(("GS", 1/r0))[0],
                     "wormhole": shell["no shell term"], "wormhole with its shell": S.response(("WH", r0))[0]}
            gap.append({k: abs(v/12/published[k](q) - 1) for k, v in found.items()})
            self.assertAlmostEqual(shell["irrotational"]/S.response(("WH", r0))[0], 1, places=6)
            self.assertAlmostEqual(shell["at rest"]/12/(16/15*xi), 1, places=3)
        for k in published:
            self.assertLess(gap[1][k], 2e-5, k)
            self.assertLess(gap[1][k], gap[0][k]/30, k)

if __name__ == "__main__":
    unittest.main()
