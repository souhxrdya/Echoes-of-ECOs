"""Synthetic and adversarial controls of the analysis methods (no library data needed except where stated)."""
import math
import types
import unittest

import numpy as np

from eco_signatures import cavity, evidence, pulses, ringing, rules, spectral
from eco_signatures import warnings_ as warn

T = 0.07 * np.arange(7429)


def fake_entry(levels, eco=None, bh=None, model="GS", order=2, x_int=-3.0, modes=()):
    """A minimal stand-in for adapter.EntryRecord built on synthetic arrays (coarse, medium, fine)."""
    res = np.array(levels)
    bh = np.zeros_like(res) if bh is None else np.array(bh)
    eco = res + bh if eco is None else np.array(eco)
    ow = {w: {"non_subdominant_controls_L2": 0.0} for w in ("prompt", "ringdown", "late", "full")}
    return types.SimpleNamespace(t=T, res=res, eco=eco, bh=bh, model=model, x_interface=x_int, modes=list(modes),
                                 declared_order={"eco": order, "bh": 4, "residual": order},
                                 residual_source="ECO_MINUS_MATCHED_BH", reflectivity=None,
                                 library_windows={"observable_resolution": ow},
                                 experiment={"source_global_rstar": 55.0, "observer_global_rstar": 95.0, "sigma": 4.0})


def damped(w, t0=150.0, amp=0.1):
    x = np.where(T >= t0, amp * np.exp(-1j * w * (T - t0)).real, 0.0)
    return x * (1 - np.exp(-np.maximum(T - t0, 0) ** 2 / 20.0))


class Ladder(unittest.TestCase):
    def test_order_and_estimate(self):
        base = np.sin(T)
        lv = [base + (h ** 2) * np.cos(3 * T) for h in (0.2, 0.1, 0.05)]
        lad = evidence.ladder(lv, 2)
        self.assertEqual(lad.state, evidence.CONVERGED)
        self.assertAlmostEqual(lad.p_obs, 2.0, places=10)
        true = float(np.sqrt(np.mean((lv[2] - base) ** 2)))
        self.assertAlmostEqual(lad.estimate / true, 1.25, places=6)

    def test_refusals(self):
        x = np.sin(T)
        self.assertEqual(evidence.ladder([x, x, x], 4).state, evidence.UNQUANTIFIED)          # identical levels
        self.assertEqual(evidence.ladder([x, x * (1 + 1e-14), x], 4).state, evidence.UNQUANTIFIED)
        y = x.copy(); y[5] = np.nan
        self.assertEqual(evidence.ladder([x, y, x], 4).reason, "NON_FINITE_LEVEL_DATA")
        self.assertEqual(evidence.ladder([x, x + 1e-3, x + 2e-3], 4).state, evidence.NON_ASYMPTOTIC)   # growing
        lad = evidence.ladder([x + 1e-2, x + 1e-3, x], 4)                                        # p ~ 3.3, outside 4 +- 0.5
        self.assertEqual(lad.state, evidence.NON_ASYMPTOTIC)
        self.assertAlmostEqual(lad.estimate, 9e-3, places=12)                                    # max(d_cm, d_mf)
        with self.assertRaises(ValueError):
            evidence.Ladder(evidence.CONVERGED, 0.0)

    def test_scalar(self):
        ev = evidence.scalar_uncertainty([1.0 + 16e-6, 1.0 + 1e-6, 1.0 + 1e-6 / 16], 4)
        self.assertEqual(ev.state, evidence.CONVERGED)
        self.assertGreater(ev.sigma, 1e-6 / 16 * 0.9)
        self.assertEqual(evidence.scalar_uncertainty([1.0, None, 1.0], 4).state, evidence.UNQUANTIFIED)
        self.assertEqual(evidence.scalar_uncertainty([2.0, 2.0, 2.0], 4).state, evidence.UNQUANTIFIED)

    def test_residual_composition_never_credits_cancellation(self):
        # ECO and BH carry equal errors that cancel in the residual: the floor must still be e_ECO + e_BH
        bh = [np.exp(-((T - 150) / 10) ** 2) * (1 + (h ** 4) * 1e3) for h in (0.2, 0.1, 0.05)]
        res = [1e-3 * np.sin(0.4 * T) * (T > 120)] * 3
        e = fake_entry(res, eco=[b + r for b, r in zip(bh, res)], bh=bh, order=4)
        w = evidence.window_evidence(e, "R")
        self.assertIsNotNone(w.e_members)
        self.assertGreaterEqual(w.e_rms, w.e_members)


class MatrixPencil(unittest.TestCase):
    def test_two_modes_exact(self):
        w1, w2 = 0.3 - 0.01j, 0.45 - 0.05j
        t = np.arange(400) * 0.7
        y = (0.7 * np.exp(-1j * w1 * t) + 0.4j * np.exp(-1j * w2 * t)).real
        comps, rel = ringing.matrix_pencil(y, 0.7, 0.0)
        got = sorted([c.omega for c in comps if abs(c.amp) > 1e-6], key=lambda w: w.real)
        self.assertLess(abs(got[0] - w1), 1e-9)
        self.assertLess(abs(got[1] - w2), 1e-9)
        self.assertLess(rel, 1e-9)

    def test_extract_stable_and_compare(self):
        w = 0.4 - 0.02j
        mode = types.SimpleNamespace(omega=w, sigma_num=1e-12, branch_id="m", family="x")
        far = types.SimpleNamespace(omega=0.6 - 0.02j, sigma_num=1e-12, branch_id="f", family="x")
        # levels whose frequency converges at order 4 to the true pole
        lv = [damped(w + (h ** 4) * (1e-3 - 1e-3j)) for h in (0.2, 0.1, 0.05)]
        rr = ringing.extract(fake_entry(lv, order=4), 1e-12, 1.0)
        self.assertEqual(rr.status, "OK")
        cmp = {c["branch_id"]: c["state"] for c in ringing.compare_with_modes(rr.stable, [mode, far])}
        self.assertEqual(cmp, {"m": "CONSISTENT", "f": "NOT_SEEN"})
        # adversarial: levels that differ only in amplitude give identical frequencies -> no uncertainty can be
        # inferred, and the comparison must say so instead of claiming consistency with a zero error
        lv = [damped(w) * (1 + h ** 2 * 1e-3) for h in (0.2, 0.1, 0.05)]
        rr = ringing.extract(fake_entry(lv), 1e-12, 1.0)
        cmp = {c["branch_id"]: c["state"] for c in ringing.compare_with_modes(rr.stable, [mode])}
        self.assertEqual(cmp, {"m": "SEEN_UNQUANTIFIED"})

    def test_unstable_component_dropped(self):
        # a component present on one level only is not reported as stable
        w = 0.4 - 0.02j
        lv = [damped(w), damped(w), damped(w) + damped(0.7 - 0.01j, amp=0.02)]
        rr = ringing.extract(fake_entry(lv), 1e-12, 1.0)
        self.assertFalse(any(abs(complex(*c["omega"]) - (0.7 - 0.01j)) < 1e-3 for c in rr.stable))


class Spectra(unittest.TestCase):
    def test_own_width(self):
        n, dt = 4430, 0.07
        Tw = n * dt
        self.assertAlmostEqual(spectral.own_fwhm("rect", n, dt) / (2 * math.pi / Tw), 0.886, delta=0.01)
        self.assertAlmostEqual(spectral.own_fwhm("hann", n, dt) / (2 * math.pi / Tw), 1.44, delta=0.02)

    def test_linewidth_resolved_and_window_limited(self):
        for gamma, state in ((0.05, "RESOLVED"), (0.0005, "WINDOW_LIMITED")):
            y = damped(0.4 - 1j * gamma, t0=150.0)
            res = spectral.analyse_window(T, [y, y, y], 190.0, 500.0, "rect", ())
            pk = max(res.peaks, key=lambda p: p.rel_power)
            # exact spectrum of the one-sided damped cosine starting at 190 (both Lorentzians)
            wg = np.linspace(0.2, 0.6, 400001)
            F = 0.5 * (1 / (gamma - 1j * (wg - 0.4)) + 1 / (gamma - 1j * (wg + 0.4)))
            P = np.abs(F) ** 2
            w_peak = wg[np.argmax(P)]
            above = wg[P >= P.max() / 2]
            self.assertAlmostEqual(pk.omega, w_peak, delta=5e-4)
            self.assertEqual(pk.width_state, state)
            if state == "RESOLVED":
                self.assertAlmostEqual(pk.fwhm / (above[-1] - above[0]), 1.0, delta=0.03)

    def test_blended(self):
        y = damped(0.40 - 0.0005j) + damped(0.405 - 0.0005j)
        res = spectral.analyse_window(T, [y, y, y], 190.0, 500.0, "tukey0.25", ())
        self.assertTrue(all(p.blended for p in res.peaks if p.rel_power > 0.5) or len([p for p in res.peaks if p.rel_power > 0.5]) == 1)


def packet(t0, amp=1.0, w=0.4, width=6.0):
    return amp * np.exp(-((T - t0) / width) ** 2) * np.cos(w * (T - t0))


class Pulses(unittest.TestCase):
    def run_pulses(self, y, carrier=2 * math.pi / 0.4):
        e = fake_entry([y * (1 + 1e-6), y * (1 + 1e-7), y])
        return pulses.analyse(e, carrier, 120.0, t_from=100.0)

    def test_three_packet_train(self):
        pa = self.run_pulses(packet(200) + packet(280, 0.5) + packet(360, 0.25))
        self.assertEqual(pa.n_separated, 3)
        self.assertTrue(pa.pulse_like())
        self.assertLess(pa.scatter(), 0.01)
        self.assertTrue(all(abs(s - 80) < 0.5 for s in pa.fine.spacings))

    def test_single_and_double(self):
        self.assertEqual(self.run_pulses(packet(250)).n_separated, 1)
        self.assertEqual(self.run_pulses(packet(250) + packet(400, 0.01)).n_separated, 2)

    def test_close_packets_merge(self):
        self.assertEqual(self.run_pulses(packet(250) + packet(250 + 1.5 * 2 * math.pi / 0.4)).n_separated, 1)

    def test_two_mode_beat_is_not_pulse_like(self):
        y = np.where(T > 150, 0.1 * (np.cos(0.30 * T) + np.cos(0.36 * T)), 0.0)
        pa = self.run_pulses(y, 2 * math.pi / 0.33)
        self.assertFalse(pa.n_separated >= 3 and pa.pulse_like())

    def test_no_spurious_pulse_before_a_sharp_onset(self):
        y = np.where(T > 200, 0.1 * np.sin(0.4 * (T - 200)) * np.exp(-(T - 200) / 300), 0.0)
        pa = self.run_pulses(y)
        self.assertTrue(all(p.t >= 195 for p in pa.fine.pulses))

    def test_below_floor(self):
        y = packet(250, 1e-9)
        e = fake_entry([y + 1e-9 * np.sin(3 * T), y - 1e-9 * np.sin(3 * T), y])
        self.assertEqual(pulses.analyse(e, 2 * math.pi / 0.4, 120.0, t_from=100.0).n_separated, 0)


class Cavity(unittest.TestCase):
    def test_constant_modulus_loop(self):
        w = 0.01 + 0.0025 * np.arange(597)
        Tl, r = 30.0, 0.9
        ok = np.full(w.shape, "RESOLVED")
        arr = lambda R, tau: types.SimpleNamespace(R=R, tau=tau, resolved=ok == "RESOLVED")
        refl = types.SimpleNamespace(omega=w, interface=arr(np.exp(1j * w * Tl / 2), np.full(w.shape, Tl / 2)),
                                     barrier=arr(r * np.exp(1j * w * Tl / 2), np.full(w.shape, Tl / 2)))
        lp = cavity.loop(refl)
        wr = 2 * math.pi * 5 / Tl                          # arg L = w Tl = 2 pi k
        c = cavity.compare(lp, complex(wr, math.log(r) / Tl))
        self.assertAlmostEqual(c["tau_loop"], Tl, places=10)
        self.assertAlmostEqual(c["im_ratio_pred_over_actual"], 1.0, places=6)
        self.assertLess(abs(c["phase_residual"]), 1e-3)


class BHDeficit(unittest.TestCase):
    def test_removal_and_delayed_copy(self):
        bh = np.where(T > 140, np.exp(-0.089 * (T - 140)) * np.cos(0.3737 * (T - 140)), 0.0) + \
            np.exp(-((T - 145) / 4) ** 2)
        eco = 0.02 * bh
        e = fake_entry([eco - bh] * 3, eco=[eco] * 3, bh=[bh] * 3)
        d = warn.bh_deficit(e, "L")
        self.assertEqual(d["state"], "CONFIRMED")             # pure removal of BH ringing (the degenerate case)
        delayed = np.roll(np.where((T > 100) & (T < 190), bh, 0.0), int(150 / 0.07))
        e2 = fake_entry([delayed - 0.3 * bh] * 3, eco=[0.7 * bh + delayed] * 3, bh=[bh] * 3)
        d2 = warn.bh_deficit(e2, "L")
        self.assertIn(d2["state"], ("CLEARED", "NOT_RAISED"))


if __name__ == "__main__":
    unittest.main()
