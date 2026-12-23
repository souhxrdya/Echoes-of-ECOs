"""The reflecting sphere with the static response of an object."""
import unittest

import numpy as np

import study                                                                # noqa: F401  (first: another stage on the path has a study.py too)
from encounter.objects import edge, response, static, transfer
from encounter.radial import Waves, tortoise
from encounter.sphere import radius, same_response, second_order, with_norm


class Sphere(unittest.TestCase):
    def test_a_wall_is_its_own_sphere(self):
        for parity in ("axial", "polar"):
            for r in (2.1, 2.5, 4.):
                hard, soft = ("WALL", float(tortoise(r)), None), ("ROBIN", float(tortoise(r)), 0., np.inf)
                self.assertLess(response(hard, 2, parity)[0], 0)
                self.assertGreater(response(soft, 2, parity)[0], 0)
                for wall in (hard, soft):
                    self.assertAlmostEqual(radius(response(wall, 2, parity)[0], 2, parity), r, places=9)

    def test_large_spheres(self):
        """Far from the hole U = r^3 and D = r^-2: |B| = r^5 for Psi = 0 and 3 r^5/2 for Psi' = 0."""
        for parity in ("axial", "polar"):
            self.assertAlmostEqual(radius(-1e20, 2, parity)/1e4, 1, places=3)
            self.assertAlmostEqual(radius(1.5e20, 2, parity)/1e4, 1, places=3)

    def test_second_order(self):
        """At low frequency the wave of the object is that of the sphere times 1 + delta w^2, for both signs of B."""
        for obj, l, parity in ((("GS", .30, .9), 2, "polar"), (("GS", .40, .9), 2, "polar"), (("STAR", .30), 2, "axial"), (("GS", .35), 3, "axial")):
            delta, sphere = second_order(obj, l, parity)[2], same_response(obj, l, parity)
            ratio = []
            for w in (.01, .02):
                wave = Waves(l, w)
                ratio.append((transfer(obj, wave, parity)/transfer(sphere, wave, parity) - 1)/w**2)
            limit = (4*ratio[0] - ratio[1])/3                               # the next order is w^4
            self.assertLess(abs(limit/delta - 1), 2e-2, (obj, limit, delta))

    def test_order_of_the_error(self):
        """The error grows as w^2 if the sphere has only B of the object and as w^4 if it has B and N, for both signs of B."""
        for obj, parity in ((("GS", .30, 1.5), "polar"), (("GS", .30, .5), "polar"), (("STAR", .30), "axial")):
            error = []
            for w in (.02, .04):
                wave = Waves(2, w)
                exact = transfer(obj, wave, parity)
                error.append([abs(b/exact - 1) for b in (transfer(same_response(obj, 2, parity), wave, parity), with_norm(obj, wave, parity))])
            for order, small, large in zip((2, 4), *error):
                self.assertLess(abs(np.log2(large/small) - order), .02, (obj, order))

    def test_norms_of_fields_that_start_at_zero(self):
        """Axial waves: k int Psi^2 dx/Psi_e^2 lies between 1/3 and 1/2, inside the object and between sphere and edge."""
        for obj in (("GS", .20), ("GS", .35), ("GS", .45), ("STAR", .10), ("STAR", .30)):
            b, (norm, inside, _) = response(obj)[0], second_order(obj)
            u, du, d, dd = static(2, edge(obj))
            unit = (u + b*d)**3/(du + b*dd)
            for q in (norm, inside):
                self.assertTrue(1/3 < q/unit < 1/2, (obj, q/unit))


if __name__ == "__main__":
    unittest.main()
