"""The time-domain code against exact flat waves, energy balance and the high-precision frequency-domain solver."""
import unittest

import numpy as np
from mpmath import mp, mpf

from radiation import cases, exact, measure
from radiation.evolve import Problem
from radiation.moments import Universal, integrate, transform

SHORT = [(1200, .25), (300, .5)]


def gaussian(q, c, w):
    """exp(-(q-c)^2/2w^2) and its first three derivatives."""
    z = (q - c)/w
    e = np.exp(-z*z/2)
    return e, -z*e/w, (z*z - 1)*e/w**2, -(z**3 - 3*z)*e/w**3


class Flat(unittest.TestCase):
    def test_exact_waves(self):
        """F'' + 3F'/r + 3F/r^2 with F(t - r), alone and combined with the ingoing wave that passes through the centre."""
        sign = {-20.: (lambda a, b, r, k: a[k+2] + 3*a[k+1]/r + 3*a[k]/r**2),
                20.: (lambda a, b, r, k: a[k+2] + 3*a[k+1]/r + 3*a[k]/r**2 - (b[k+2] - 3*b[k+1]/r + 3*b[k]/r**2))}
        for c, wave in sign.items():
            p = Problem(("NONE",), 40., degree=18, far=1e3, mass=0)
            data = tuple(lambda r, k=k: wave(gaussian(-r, c, 1.5), gaussian(r, c, 1.5), np.where(r == 0, 1, r), k) for k in (0, 1))
            tau, field, _, _, _ = p.run([data], [(480, .25)])
            self.assertLess(np.max(np.abs(field[:, 0] - gaussian(tau, c, 1.5)[2])), 3e-12)


class Curved(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pulses = [cases.PULSES[p] for p in ("in", "kick")]
        cls.objects = {"hole": ("BH",), "star": ("GS", .4273), "wall": ("WALL", -4.6, .37)}
        cls.runs = {k: measure.record(o, cls.pulses, stages=SHORT) for k, o in cls.objects.items()}

    def test_energy(self):
        for obj in (("BH",), ("WALL", -4.6, .37), ("WH", 2.337)):
            _, _, _, flux, energy = Problem(obj, 40., degree=18, far=1e5).run([self.pulses[0].functions()], SHORT)
            lost = sum(np.sum(np.trapz(flux[a:b+1, :, 0], dx=dt, axis=0)) for a, b, dt in ((0, 1200, .25), (1200, 1500, .5)))
            self.assertLess(abs(lost + energy[-1, 0] - energy[0, 0]), 2e-7*energy[0, 0])

    def test_two_discretisations_of_the_hole(self):
        a = self.runs["hole"]
        b = measure.record(("BH",), self.pulses, stages=SHORT, x_in=1.2, degree=22, size=1.6)
        self.assertLess(np.max(np.abs(a[1] - b[1])), 1e-11)

    S = np.array([.05, .1, .2, .4])

    def residual(self, name):
        """Transform of the residual from u = 0 on, and its rounding error: before u = 0 no wave can have reached the object and come
        back, so what the record shows there is the difference in rounding between two grids."""
        u, field, _, _, _ = measure.subtract(self.runs[name], self.runs["hole"])
        i = int(np.searchsorted(u, 0.))
        noise = np.max(np.abs(field[:i]), axis=0)
        self.assertLess(np.max(noise), 5e-12)
        values = [transform(u[i:], field[i:, j], [(SHORT[0][0] - i, .25), SHORT[1]], self.S, u[-1]) for j in (0, 1)]
        return np.array(values), 5*noise[:, None]/self.S

    def test_against_frequency_domain(self):
        """The transform at positive s needs no moments and no small s; nothing is shared between the two codes."""
        mp.dps = 25
        for name in ("star", "wall"):
            found, error = self.residual(name)
            for j, pulse in enumerate(self.pulses):
                data = pulse.sampled()
                expected = np.array([float(exact.radiated(self.objects[name], data, 2, mpf(k))) for k in self.S])
                self.assertTrue(np.all(np.abs(found[j] - expected) < error[j]), name)
                self.assertLess(np.max(np.abs(found[j]/expected - 1)[1:]), 1e-5)

    def test_residuals_of_two_objects_factorise(self):
        """R_1^/R_2^ does not depend on the data, at any frequency (rank one)."""
        (a, da), (b, db) = self.residual("star"), self.residual("wall")
        ratio, error = a/b, np.abs(da/a) + np.abs(db/b)
        self.assertTrue(np.all(np.abs(ratio[0]/ratio[1] - 1) < error[0] + error[1]))
        self.assertLess(np.max(np.abs(ratio[0]/ratio[1] - 1)[1:]), 1e-5)
        self.assertGreater(np.ptp(ratio[0]), .1)

    def test_new_origin_of_time(self):
        """With the clock set forward by d the second moment stays, and q1 becomes q1 - d q0."""
        u, field, _, _, _ = measure.subtract(self.runs["star"], self.runs["hole"])
        q = [Universal(2).coefficients(*integrate(u + d, field[:, 1], SHORT, (2, 3), [360. + d])[0], 360. + d) for d in (0., 7.)]
        self.assertLess(abs(q[1][0]/q[0][0] - 1), 1e-4)
        self.assertLess(abs((q[0][1] - q[1][1])/q[0][0] - 7), 1e-2)

    def test_slices_must_be_spacelike(self):
        with self.assertRaises(ValueError):
            Problem(("WALL", -8., 1.), -6.)
        u, field, _, _, _ = Problem(("WH", 2.013), 40., degree=14).run([self.pulses[0].functions()], [(800, .25)])
        self.assertLess(np.max(np.abs(field)), 3.)


if __name__ == "__main__":
    unittest.main()
