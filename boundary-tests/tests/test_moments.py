"""Time integrals of evolved residuals against the static calculation, and the error formulas."""
import unittest

import numpy as np

from eco_boundary import evolve as E, frequency as F, moments as M, static as S


class Moments(unittest.TestCase):
    def both(self, obj):
        source, x_o = F.bump(30., 10.), 50.
        n, c = M.data_integrals(source, x_o)
        rows = []
        for h0 in (.2, .1):
            h = E.nested_step(obj, h0)
            end = np.rint(600/h)*h
            d, w = M.kaiser_weights(h, end - np.rint(400/h)*h, end, 20.)
            t, y, _ = E.evolve_residual(obj, source, x_o, h, end + 2*h)
            m0, m1 = M.averaged_integrals(t, y, end, d, w, c)
            rows.append((m0/n, -m1/n, E.static_limit(obj, source, x_o, h)/n))
        rows = np.array(rows)
        return rows, (4*rows[1] - rows[0])/3

    def test_objects(self):
        for obj in (("GS", .44), ("WALL", -8., 2.)):
            rows, best = self.both(obj)
            b, absorbed = S.response(obj)
            self.assertLess(abs(best[0] - b), 2e-3*max(1, abs(b)), obj)
            self.assertLess(abs(best[1] - (64 - absorbed)/5), .02, obj)
            self.assertLess(np.abs(rows[:, 0] - rows[:, 2]).max(), 1e-5*max(1, abs(b)), obj)   # no time-step error

    def test_bias_of_a_mode(self):
        z, amplitude, end = .12 - 2e-3j, .7 - .2j, 400.
        d, w = M.kaiser_weights(.05, 200., end, 10.)
        t = np.arange(0., 4000., .05)
        y = 2*np.real(amplitude*np.exp(-1j*z*t))
        total = (2*np.real(amplitude/(1j*z)), 2*np.real(amplitude/(1j*z)*(3. + 1/(1j*z))))
        found = M.averaged_integrals(t, y, end, d, w, 3.)
        for k in (0, 1):
            self.assertLess(abs(found[k] - total[k] - M.mode_bias(z, amplitude, end, d, w, 3.)[k]), 2e-3)

    def test_mixtures(self):
        z = np.array([.17807 - 7.5e-6j, .30905 - 1.346e-3j])
        d, w = M.smooth_mixture(z, 30.)
        self.assertTrue(np.all(w >= 0) and abs(w.sum() - 1) < 1e-12)
        self.assertLess(np.abs(M.factor(z, d, w)).max(), 1e-11)
        self.assertAlmostEqual(M.minimum_span(z), 25.8, places=6)
        d, w = M.kaiser_weights(.01, 100., 160., 12.)
        direct = np.sum(w*np.exp(-1j*z[0]*(160. - d)))
        self.assertLess(abs(direct - M.kaiser_factor(z[0], 100., 160., 12.)), 2e-4)


if __name__ == "__main__":
    unittest.main()
