"""Sections 3 to 5 and 10 of DERIVATION.md, and the prediction.  python -m unittest tests.test_orbit"""
import hashlib
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))

import store                                                                 # noqa: E402  before numpy
import numpy as np                                                           # noqa: E402

from circular import Harmonic, Pair                                          # noqa: E402
from field import sweep                                                      # noqa: E402
from heating import passage_run, threshold                                   # noqa: E402
from inspiral import LAST, _loop, entrance, gravastar_lines, isco, loudest   # noqa: E402
from kerr import Mode                                                        # noqa: E402
from lines import Lines, Orbits, follow                                      # noqa: E402
from surfaces import gravastar, mirror, wormhole                              # noqa: E402


class Lines_(unittest.TestCase):
    def test_packets(self):
        """(10): every line gives F_H D/w', whatever its width; the whole is a sum over the lines passed."""
        o = Orbits(10., 6.1, [(2, 2)])
        lines = Lines(o, 0, mirror(-200.))
        n = lines.inside
        rate = 2*(o.om[-1] - o.om[0])/1e6
        w = 2*o.om
        d = follow(o, {0: lines}, time=1e6, step=20.)
        packets = np.interp(lines.w[n], w, o.hole[0])*lines.spacing[n]/rate
        between = (lines.w[n][:-1] + lines.w[n][1:])/2
        taken = np.interp((between - w[0])/rate, d[:, 0], d[:, 3])
        self.assertGreater(n.sum(), 3)
        self.assertLess(np.max(np.abs(np.diff(taken)/packets[1:-1] - 1)), .05)

    def test_against_time(self):
        """Solved in time without frequency-domain formulas: the hole's share and the energy taken by a mirror."""
        o = Orbits(10., 6.1, [(2, 2)])
        lines = Lines(o, 0, mirror(-60.))
        model, wave = follow(o, {0: lines}, time=4e4, step=5.), sweep(("hard", -60.), 2, 2, 10., 6.1, 4e4, h=.25)
        hole = np.trapz(o.hole[0], o.om)/(o.om[-1] - o.om[0])*4e4
        self.assertLess(abs(wave[-1, 2]/hole - 1), .01)
        self.assertLess(abs(wave[-1, 3] - model[-1, 3])/hole, .04)

    def test_reaction(self):
        """(12) to (14): a weak line delivers everything, a broad one follows the steady state, and the published threshold for capture 2 pi 0.1686 (arXiv:2403.03147)."""
        self.assertLess(abs(passage_run(1e-3, 0., 100., .004, 1e9)[0]/1e-3 - 1), 2e-3)
        self.assertLess(abs(threshold(0.)/(2*np.pi) - .1686), 1e-4)
        self.assertLess(abs(threshold(2.)/(2*np.pi) - 1), 1e-3)


class Library(unittest.TestCase):
    def test_exact_surfaces(self):
        """The formulas for surfaces near the horizon against the exact matching at finite distance, and which objects of response-library have a line in the band of a circular inspiral."""
        for obj, k, bound in ((("WH", 2.0005), wormhole(2.5e-4), .02), (("WH", 2.005), wormhole(2.5e-3), .12), (("GS", .49), gravastar(1/.98 - 1), .13)):
            for w in (.05, .1, LAST):
                ratio = _loop(obj, Pair(2, w, 12., 2.009), "axial")/(Pair(2, w).barrier()[0]*k(w))
                self.assertLess(abs(np.angle(ratio)), bound)
                self.assertLess(abs(abs(ratio) - 1), 1e-5)
        for r0, inside in ((2.0005, True), (2.005, False)):
            w = np.linspace(.01, LAST, 26)
            turns = np.unwrap([np.angle(_loop(("WH", r0), Pair(2, v, 12., 2.009), "axial")) for v in w])
            self.assertEqual(bool(turns[-1] > 2*np.pi), inside)
        self.assertTrue(2.5e-4 < entrance()["wormhole"] < 2.5e-3)

    def test_published_modes(self):
        """Polar modes of gravastars next to the horizon: Pani et al., arXiv:1001.3031, table I, four decimals."""
        rows, far = gravastar_lines()
        self.assertEqual(len(rows), 8)
        self.assertLess(max(abs(r["here"] - r["published"]) for r in rows), 6e-5)
        self.assertLess(abs(2*rows[2]["here"] - .235932), 4e-6)
        self.assertLess(abs(far[-1]["line"]*(-3*np.log(2e-48) - .614 - 3 - 8/3)/np.pi - 1), 1e-3)             # w L = pi


class Rotating(unittest.TestCase):
    def test_without_rotation(self):
        for r, l, m in ((8., 2, 2), (7., 3, 2)):
            a, b = Mode(0., r, l, m), Harmonic(r, l, m)
            for x, y in ((a.far, b.far), (a.hole, b.hole), (a.through, b.through)):
                self.assertLess(abs(x/y - 1), 1e-7)

    def test_published_losses(self):
        """Finn and Thorne, arXiv:gr-qc/0007074, tables II and IV: whole loss, hole included, and harmonic m = 2, at twice the last stable radius."""
        for a, whole, two in ((-.9, .9862, .9092), (.9, .8171, .6382)):
            r = 2*isco(a)
            unit = 32/5*(1/(r**1.5 + a))**(10/3)
            q = {(l, m): Mode(a, r, l, m) for l in range(2, 9) for m in range(max(1, l - 3), l + 1)}
            self.assertLess(abs(sum(v.far + v.hole for v in q.values())/unit - whole), 8e-4)
            self.assertLess(abs(sum(v.far for (l, m), v in q.items() if m == 2)/unit - two), 8e-4)

    def test_stability(self):
        """Absorption that keeps a rotating reflecting object stable: 0.3 and 6 per cent (arXiv:1807.08840)."""
        self.assertLess(abs(loudest(.7) - .003), 5e-4)
        self.assertLess(abs(loudest(.9) - .06), 6e-3)


class Prediction(unittest.TestCase):
    def test_records(self):
        for name, code in (("foresee_prediction", "50b587fa39e3af2930b10f80ebaf4d56669bc4b85fb9b098e434fee1af892547"),
                           ("foresee_outcome_first", "32609e7d513ed0cd140413de06f6c98774e58b3f10de5357990d5424666c5b07")):
            self.assertEqual(hashlib.sha256((HERE/f"results/{name}.json").read_bytes().replace(b"\r\n", b"\n")).hexdigest(), code)

    def test_outcome(self):
        """The stored check against the stored prediction and its tolerances: held or passed right in all runs, 19 of 21 within every tolerance."""
        told, found = store.load("foresee_prediction"), store.load("foresee_outcome")
        t, inside = told["tolerance"], []
        for r in found:
            held, end, last, energy = r["predicted"]
            self.assertTrue(any(p["held"] == held and p["time at the end"] == end and p["frequency at the end"] == last for p in told["rows"]))
            self.assertEqual(r["held"], held)
            inside.append((held or abs(r["time at the end"] - end) < t["time at the end"]) and (not held or abs(r["frequency at the end"] - last) < t["frequency at which it is held"])
                          and (r["mu"] != 0 or abs(r["energy taken over that of the hole on the same steady sweep"] - energy) < t["energy, orbit without reaction"]))
        self.assertEqual((len(found), sum(inside)), (21, 19))
        self.assertEqual(inside, [r["within the tolerance"] for r in found])


if __name__ == "__main__":
    unittest.main()
