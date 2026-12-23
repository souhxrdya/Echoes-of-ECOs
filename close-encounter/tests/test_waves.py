"""Waves, orbits and objects at real frequency against published numbers and exact relations."""
import unittest

import numpy as np

import checks
from encounter.objects import decaying, inner, response, shell, stable, static, transfer
from encounter.orbit import Orbit, amplitudes, flux
from encounter.radial import Waves


class Orbits(unittest.TestCase):
    def test_flux_of_a_circular_orbit(self):
        """r = 7.9456, the usual reference values (Martel 2004)."""
        o = Orbit(7.9456, 0.)
        for l, m, published in ((2, 1, 8.1633e-7), (2, 2, 1.7063e-4), (3, 2, 2.5199e-7), (3, 3, 2.5471e-5)):
            w = m*7.9456**-1.5
            wave = Waves(l, w)
            z = amplitudes(wave, o, m)[1]/(wave.wronskian()*2*o.time)
            self.assertLess(abs(2*flux(l)*w*w*abs(z)**2/published - 1), 1e-4, (l, m))

    def test_unbound_orbits(self):
        for rp, v in ((4.4, .1), (5., .3), (3.6, .6)):
            o = Orbit.unbound(rp, v)
            self.assertAlmostEqual(o.periastron, rp, 12)
            self.assertAlmostEqual(o.energy, 1/np.sqrt(1 - v*v), 12)
        self.assertRaises(ValueError, Orbit.unbound, 3.99, 0.)

    def test_net_tidal_kick_is_nearly_axisymmetric(self):
        for rp in (5., 100.):
            o = Orbit.unbound(rp, 0.)
            two, none = (checks._tidal(o, 2, m, "polar")[0] for m in (2, 0))
            self.assertLess(abs(two/none), .004)


class Formulas(unittest.TestCase):
    def test_quadrupole_formula_on_a_parabola(self):
        """85 pi/(12 2^(1/2)) r_p^(-7/2)."""
        third = checks._parabola(2, 2, 3)/2 + checks._parabola(2, 0, 3)/6
        self.assertAlmostEqual(float(third)*np.pi*2**.5/5, 85*np.pi/(12*2**.5), 11)

    def test_tidal_loss_at_small_velocity(self):
        """The published functions against the expansion given in the same paper."""
        v = .02
        polar, axial = checks._published_loss(1/np.sqrt(1 - v*v))
        self.assertLess(abs(polar/(288*v**3 + 2143/7*v**5 + 14542/21*v**7) - 1), 1e-8)
        self.assertLess(abs(axial/(-98*v**5 + 585/4*v**7) - 1), 1e-6)


class Objects(unittest.TestCase):
    def test_energy_is_conserved(self):
        for obj, parity in ((("GS", .40), "axial"), (("GS", .40, .9), "polar"), (("WALL", -20., None), "polar"), (("STAR", .2), "axial")):
            wave = Waves(2, .27)
            a_out = wave.a_out*((2 + .27j)/(2 - .27j) if parity == "polar" else 1)
            self.assertLess(abs(abs(transfer(obj, wave, parity) + a_out)**2/abs(wave.a_in)**2 - 1), 1e-9, obj)
        self.assertLess(abs(abs(wave.a_in)**2 - abs(wave.a_out)**2 - 1), 1e-10)

    def test_static_solutions(self):
        for parity in ("axial", "polar"):
            for r in (2.6, 5., 20.):
                u, du, d, dd = static(2, r, parity)
                self.assertLess(abs(du*d - u*dd - 5), 1e-9)
                q, dq = decaying(2, np.array([r]), parity)
                self.assertLess(abs(q[0]/d - 1) + abs(dq[0]/dd - 1), 1e-11)

    def test_low_frequency_response(self):
        """b(w) c^2 5/W -> B - i w (64 - A)/5."""
        for obj, parity in ((("GS", .35), "axial"), (("WALL", -5.1, 2.2), "polar")):
            b, a = response(obj, 2, parity)
            wave = Waves(2, 1e-3)
            u, du, _, _ = static(2, 6., parity)
            v, dv = wave.out(np.array([6.]), parity)
            c = ((du*v - u*dv)/5)[0]
            self.assertLess(abs(5*transfer(obj, wave, parity)*c*c/wave.wronskian() - (b - 1e-3j*(64 - a)/5)), 2e-3*max(1, abs(b)))


class Shell(unittest.TestCase):
    def test_oscillator_is_the_published_matching(self):
        c, v2, s = .37, .6, .2 - .4j
        a, u = 1/c, checks._scale(c, 2, s)
        inside = checks._published(a, s, v2, True, u, u*inner(("GS", c), 2, s))
        one, two = checks._published(a, s, v2, False, 1., 0.), checks._published(a, s, v2, False, 0., 1.)
        q, p = np.linalg.solve(np.array([[one[0], two[0]], [one[1], two[1]]]), inside)
        self.assertLess(abs(inner(("GS", c, v2), 2, s, "polar")/(p/q) - 1), 1e-9)

    def test_stability_and_growth(self):
        low, high = checks.lowest_speed(.40)
        for v2, expected in ((low - .001, False), (low + .001, True), (high - .01, True), (high + 2, False), (np.inf, False)):   # rate -> infinity at the upper edge
            self.assertEqual(stable(("GS", .40, v2)), expected, v2)
            self.assertEqual(len(checks.growth_rate(("GS", .40, v2))), 0 if expected else 1, v2)
        self.assertAlmostEqual(checks.growth_rate(("GS", .40, .1))[0], .276133, 6)

    def test_vibration_without_radiation(self):
        c = checks.silent(1.3149)
        z = checks.mode(("GS", c, 1.3149), float(np.sqrt(shell(("GS", c, 1.3149))[3])))
        self.assertLess(abs(z.imag), 1e-12)
        beside = checks.mode(("GS", c + .01, 1.3149), float(np.sqrt(shell(("GS", c + .01, 1.3149))[3])))
        self.assertLess(beside.imag, -1e-4)


if __name__ == "__main__":
    unittest.main()
