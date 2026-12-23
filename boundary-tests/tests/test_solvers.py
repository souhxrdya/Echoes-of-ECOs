"""The two solvers against each other, conservation of flux, and a tabulated frequency."""
import unittest

import numpy as np

from eco_boundary import evolve as E, frequency as F


class Solvers(unittest.TestCase):
    def test_flux(self):
        w = np.array([.15, .3, .374, .6])
        self.assertTrue(np.allclose(np.abs(F.reflection(("GS", .44), w)), 1, atol=1e-10))
        self.assertTrue(np.allclose(np.abs(F.reflection(("WALL", -10., None), w)), 1, atol=1e-10))
        x0, u, du = F.inner_start(("BH",), w)                                 # exp(-i w x) at the horizon with unit amplitude
        u, du = F.carry(w, u, du, x0, 12.)
        v, dv = F.outgoing(w, 12.)
        cross = np.conj(v)*dv - v*np.conj(dv)
        out, back = (np.conj(v)*du - np.conj(dv)*u)/cross, -(v*du - dv*u)/cross
        self.assertTrue(np.allclose(np.abs(back)**2 - np.abs(out)**2, 1, rtol=1e-8))
        self.assertTrue(np.allclose(np.abs(out/back), np.abs(F.reflection(("BH",), w)), rtol=1e-9))

    def test_poles(self):
        hole = F.pole(("BH",), .37 - .09j)[0]
        self.assertLess(abs(hole - (.3736716844180418 - .0889623156889357j)), 1e-11)
        star = F.pole(("GS", .4037309679540525), .4503 - .1072j)[0]           # shares the frequency after rescaling the mass
        self.assertLess(abs(star/1.2051853512236657 - hole), 1e-10)

    def test_time_against_frequency_domain(self):
        t = np.arange(100., 220., 1.)
        for obj in (("GS", .44), ("WH", 2.02)):
            source, x_o = F.bump(40., 10.), 60.
            reference = F.signal(obj, source, x_o, t, w_max=6., period=1500.)
            errors = []
            for h0 in (.2, .1):
                h = E.nested_step(obj, h0)
                tt, y = E.evolve(obj, source, x_o, h, 225.)
                errors.append(np.abs(np.interp(t, tt, y) - reference).max())
            self.assertLess(errors[1], .01)
            self.assertGreater(errors[0]/errors[1], 3.3)                      # second order

    def test_residual_equals_difference(self):
        obj, source = ("GS", .44), F.bump(30., 10.)
        h = E.nested_step(obj, .2)
        _, r, hole = E.evolve_residual(obj, source, 50., h, 150.)
        _, y = E.evolve(obj, source, 50., h, 150.)
        self.assertLess(np.abs(y - hole - r).max(), 1e-11)


if __name__ == "__main__":
    unittest.main()
