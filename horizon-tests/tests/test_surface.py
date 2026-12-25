"""Sections 1, 2 and 6 to 9 of DERIVATION.md.  python -m unittest tests.test_surface"""
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

import store                                                                 # noqa: E402,F401  before numpy
import numpy as np                                                           # noqa: E402
from scipy.integrate import solve_ivp                                        # noqa: E402

from circular import Harmonic, place                                         # noqa: E402
from heating import mean                                                     # noqa: E402
from kerr import Mode                                                        # noqa: E402
from surfaces import partial, static_response, thermal, tide                 # noqa: E402
from tides import HEAT, rubbed, shelled, turning                             # noqa: E402


class Loss(unittest.TestCase):
    def test_work_against_fluxes(self):
        """(3) and (4)."""
        for r, l, m, k in ((6.3, 2, 2, 1.), (8., 2, 1, .7*np.exp(1j)), (7., 3, 3, -.999), (9., 3, 2, .2j)):
            h = Harmonic(r, l, m)
            away, into = h.fluxes(k)
            self.assertLess(abs(h.change(k) - (away + into - h.far - h.hole)), 1e-7*h.hole*max(1, 2/abs(1 - h.rho*k)))
            self.assertLess(abs(h.through*h.far/h.hole/abs(1 - np.conj(h.rho)*h.zeta)**2 - 1), 1e-6)

    def test_high_harmonics(self):
        """Thick barriers, T^2 down to 1e-42, where the Wronskian of the outgoing solution must not be taken from differences: against the Teukolsky equation without rotation."""
        for r, l, m in ((12., 8, 2), (14., 7, 1), (7., 8, 1), (12., 5, 2)):
            a, b = Harmonic(r, l, m), Mode(0., r, l, m)
            for x, y in ((a.far, b.far), (a.hole, b.hole), (a.through, b.through)):
                self.assertLess(abs(x/y - 1), 1e-9)

    def test_average(self):
        """(6): the Lorentzian average of Re W is its value at w + i width; here for g = 0.9 exp(2 i w d)."""
        w = np.concatenate([np.geomspace(2e-3, .02, 60, endpoint=False), np.arange(.02, 1.6, 5e-4)])
        for centre, width, d in ((.3, .004, 60.), (.3, .01, 60.), (.25, .002, 100.)):
            found = mean(partial(-d, .9), w, np.ones(len(w), complex), np.zeros(len(w)), centre, width)
            g = .9*np.exp(2j*(centre + 1j*width)*d)
            self.assertLess(abs(found - ((1 + g)/(1 - g)).real), 5e-3)


class Tide(unittest.TestCase):
    def test_depth(self):
        """(18) and (20), axial and polar; published values of the wall and the gravastar."""
        for l, x in ((2, -13/6), (3, -137/30), (4, -5.9)):
            self.assertLess(abs(turning(l) - x), 1e-9)
        for l in (2, 3):                                                    # polar: static Zerilli equation, from far away to the horizon in y = ln(r/2 - 1)
            n = (l - 1)*(l + 2)/2

            def rhs(y, s):
                r = 2 + 2*np.exp(y)
                return [r*s[1], (2 - 4/r)*(n*n*(n + 1)*r**3 + 3*n*n*r*r + 9*n*r + 9)/(r*(n*r + 3))**2*s[0]]
            end = solve_ivp(rhs, (np.log(5e4), -28.), [1., -l/1e5], method="DOP853", rtol=1e-11, atol=1e-300).y[:, -1]
            self.assertLess(abs(-54 - end[0]/end[1] - turning(l, True)), 1e-7)
        eps, log = 1e-9, np.log(1e-9)
        self.assertLess(abs(static_response(("hard", eps))/12/(32/(5*(25 + 12*log))) - 1), 1e-7)
        self.assertLess(abs(static_response(("GS", eps))/12/(32/(5*(43 - 12*np.log(2) + 18*log))) - 1), 1e-7)
        self.assertLess(abs(static_response(("WH", eps))/12/(16/(5*(25 + 12*log))) - 1), 1e-6)

    def test_shell(self):
        """(21): the shell keeps its angular momentum, or is at rest (Chen, Tian and Zhang, arXiv:2611.07341), or is ignored (Cardoso et al., arXiv:1701.01116)."""
        x = 1e-4
        for name in ("GS", "WH"):
            self.assertLess(abs(shelled(name, 2, x, 0)/static_response((name, x)) - 1), 1e-9)
        self.assertLess(abs(shelled("WH", 2, x, 1)/12/(16/15*x - 32/45*(11 + 6*np.log(x))*x*x) - 1), 2e-5)
        self.assertLess(abs(shelled("GS", 2, x, 1)/12/(64/45*x + 32/405*(-55 + 12*np.log(2) - 54*np.log(x))*x*x) - 1), 2e-5)
        self.assertLess(abs(shelled("WH", 2, 1e-9, 0, True)/12/(16/(5*(31 + 12*np.log(1e-9)))) - 1), 1e-7)

    def test_friction(self):
        """(19) and (22)."""
        for name in ("GS", "WH"):
            depth = -HEAT/(static_response((name, 1e-8))/12)
            for loss in (1e-3, .01, .1):
                for y in (1e-3, .01, .03):
                    k, love = rubbed(name, 1e-8, loss, y/depth)
                    self.assertLess(abs(abs(k) - (1 - loss)/(1 + loss)), 1e-4)
                    self.assertLess(abs(love*(loss - 1j*y)/(HEAT*1j*y/depth) - 1), 3e-3)
            self.assertLess(abs(rubbed(name, 1e-4, 1., 1e-10)[1].real/(shelled(name, 2, 1e-4, 1)/12) - 1), 1e-5)      # strictly static: at rest


class Causality(unittest.TestCase):
    def test_budget(self):
        """(23) for a wall on a spring s with friction c < 1:  K = -(s - (1 - c) p)/(s + (1 + c) p), p = -i w: depth 1/s, stored (1 - c)/s, lost c/s."""
        s, c = .3, .2
        y = np.linspace(-16, 16, 20001)
        w = np.exp(y)
        lost = np.trapz(np.log(np.abs((s - 1j*(1 + c)*w)/(s + 1j*(1 - c)*w)))/w, y)/np.pi
        self.assertLess(abs(lost - c/s), 1e-5)

    def test_thermal(self):
        """(25): smallest phase 8 w ln(w_c/w) with w_c = exp(-1/2) E for slow waves."""
        size, w = 1e20, 1e-3
        fine = np.geomspace(1e-7, w, 20000)
        phase = np.unwrap(np.angle(thermal(size)(fine)))[-1]
        self.assertLess(abs(w*np.exp(phase/(8*w))/size*np.exp(.5) - 1), 1e-3)
        self.assertLess(abs(abs(thermal(size)(.1)) - np.exp(-.4*np.pi)), 1e-12)

    def test_tide_functions(self):
        for l in (2, 3, 4):
            u, du, d, dd = tide(l, .7)
            self.assertLess(abs(du*d - u*dd - (2*l + 1)), 1e-10)
        self.assertLess(abs(place(1e-10) - (2*(1 + 1e-10) + 2*np.log(1e-10))), 1e-9)


if __name__ == "__main__":
    unittest.main()
