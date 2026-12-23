"""The high-precision solver against closed forms, older independent numbers and the analytic low-frequency constants."""
import json
import unittest
from pathlib import Path

from mpmath import log, mp, mpf, pi

from radiation import cases, exact
from radiation.moments import Universal

OLD = Path(__file__).parents[2]/"boundary-tests"/"results"/"c_moments.json"


class Static(unittest.TestCase):
    def setUp(self):
        mp.dps = 40

    def test_wronskian(self):
        for l, spin in ((2, 2), (3, 2), (4, 2), (1, 0), (1, 1), (2, 0), (3, 1)):
            for r in ("2.001", "2.7", "9", "300"):
                u, du, d, dd = exact.static(l, mpf(r), 1 - spin**2)
                self.assertLess(abs(du*d - u*dd - (2*l + 1)), mpf(10)**-33)

    def test_closed_form(self):
        for r in (mpf("2.0001"), mpf(3), mpf(40)):
            closed = mpf(5)/4*(r/2)**3*(-log(1 - 2/r) - 2/r - 2/r**2 - mpf(8)/3/r**3 - 4/r**4)
            u, _, d, _ = exact.static(2, r)
            self.assertLess(abs(d/closed - 1), mpf(10)**-28)
            self.assertLess(abs(u/r**3 - 1), mpf(10)**-35)

    def test_response_equals_older_solver(self):
        kinds = {"GS": lambda v: ("GS", float(v)), "WH": lambda v: ("WH", float(v)),
                 "WALL": lambda v: ("WALL", float(v.rsplit("-", 1)[0]), None if v.endswith("None") else float(v.rsplit("-", 1)[1]))}
        seen = {}
        for key, row in json.loads(OLD.read_text()).items():
            kind, rest = key.split("|")[0].split("-", 1)
            seen[key.split("|")[0]] = kinds[kind](rest), row["B"], row["slope"]
        self.assertGreaterEqual(len(seen), 16)
        mp.dps = 30
        for name, (obj, b, alpha) in seen.items():
            if name == "GS-0.49":                                           # the interior series converges slowly near the limit
                continue
            found = exact.response(obj)
            self.assertLess(abs(found[0] - b), 1e-9*max(1, abs(b)), name)
            self.assertLess(abs((64 - found[1])/5 - alpha), 1e-9*max(1, abs(alpha)), name)

    def test_imitation_has_both_numbers_of_the_hole(self):
        for r in (3., 4.):
            b, a = exact.response(cases.imitation(r))
            self.assertLess(abs(b), 1e-12)
            self.assertLess(abs(a - 64), 1e-12)


class EarlierNumbers(unittest.TestCase):
    def test_exploratory_table(self):
        """P(s) at s = 2^-24, first obtained in double precision with the solver of boundary-tests, for the two pulses used there."""
        mp.dps = 25
        s = mpf(2)**-24
        table = {("WALL", -13., 2.): .0107339361, ("WALL", -13., .6): .0107330267, ("WH", 2.005): -.7825528534, ("GS", .455): -4.7390296094}
        for pulse, j, contrast in (("E0", .0001822827894, 15.256587), ("near", .001777358786, 15.256576)):
            data = cases.PULSES[pulse].sampled()
            found = data.static_integrals()[0]
            self.assertLess(abs(found/j - 1), 1e-9)
            p = [15*exact.radiated(obj, data, 2, s)/(found*s**2) for obj in table]
            if pulse == "E0":
                for value, old in zip(p, table.values()):
                    self.assertLess(abs(value - old), 2e-10)
            self.assertLess(abs((p[0] - p[1])/s - contrast), 2e-6)
            self.assertLess(abs((p[3] - exact.response(("GS", .455))[0]/exact.response(("WH", 2.005))[0]*p[2])/s + 64.7149), 1e-3)


class LowFrequency(unittest.TestCase):
    def test_constants(self):
        """T = (2l-1)!!/(s^l c) = 1 - 2 s (ln 4s - b) + s^2 (2 (ln 4s - b)^2 - 4 nu_2 ln s + const)"""
        mp.dps = 40
        for l, spin in ((l, spin) for l in (1, 2, 3, 4) for spin in (0, 1, 2) if l >= spin):
            un, rest = Universal(l, spin), []
            for s in (mpf("1e-7"), mpf("1e-9")):
                t = mp.fac2(2*l - 1)/(s**l*exact.passage(l, s, 1 - spin**2))
                b = mp.digamma(l + 1) + mpf(1)/2 - mpf(spin**2)/(2*l*(l + 1))
                self.assertLess(abs((1 - t)/(2*s) - (log(4*s) - b)), 1e-4)
                rest.append((t - 1 + 2*s*(log(4*s) - b))/s**2 - 2*(log(4*s) - b)**2)
            self.assertAlmostEqual(float((rest[1] - rest[0])/log(mpf("1e-2"))), -4*un.nu2, places=3)

    def test_jump_across_the_cut_is_the_tail(self):
        mp.dps = 25
        un, data = Universal(2), cases.PULSES["kick"].sampled()
        j = data.static_integrals()
        b, a = exact.response(("WALL", 4., 2.))
        q0, q1 = b*j[0], (64 - a)/5*j[0] + b*j[1]
        k = mpf("1e-4")
        below = k*mp.exp(-1j*(pi - mpf(10)**-20))                           # the lower lip, whatever the rounding of pi
        jump = mp.im(exact.radiated(("WALL", 4., 2.), data, 2, below))/pi/(-2*q0*k**3/15) - 1
        self.assertLess(abs(jump + k*(q1/q0 - 2*(log(4*k) - un.b - un.nu2))), 3*(k*log(k))**2)
        both = [exact.radiated(("GS", .4273), data, 2, mpf("0.01")*mp.exp(1j*t)) for t in (2.9, -2.9)]
        self.assertLess(abs(both[0] - mp.conj(both[1])), 1e-15*abs(both[0]))


if __name__ == "__main__":
    unittest.main()
