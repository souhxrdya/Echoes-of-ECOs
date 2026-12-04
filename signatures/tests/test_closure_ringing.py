"""Closure-pass adversarial tests of ringing.py (synthetic signals, no library data).

Each test states the mutation that used to slip through and checks that it now gives the right state."""
import math
import types
import unittest
from unittest import mock

import numpy as np
from scipy.signal import hilbert

from eco_signatures import numerics, ringing, rules

T = 0.07 * np.arange(7429)
WIDTH = int(round(ringing.CARRIER / 0.07))


def entry(levels, order=4, declared=None, modes=()):
    """A minimal EntryRecord stand-in: the residual is graded on its own levels, controls NOT_ASSESSED."""
    lv = np.array(levels, float)
    return types.SimpleNamespace(t=T, res=lv, eco=lv, bh=lv, model="GS", modes=list(modes), ratio=2.0,
                                 declared_order=declared or {"eco": order, "bh": order, "residual": order},
                                 residual_source="STORED_CORRECTION", native={},
                                 controls_override=numerics.ControlSet("NOT_ASSESSED", "synthetic entry"))


def damped(w, amp, phase=0.0, t_on=150.0):
    """Re[amp e^{i phase} e^{-i w (t - 190)}], switched on smoothly at t_on."""
    x = np.where(T >= t_on, (amp * np.exp(1j * phase) * np.exp(-1j * w * (T - 190.0))).real, 0.0)
    return x * (1 - np.exp(-np.maximum(T - t_on, 0) ** 2 / 20.0))


def converging(parts, dw=1e-7, p=4):
    """Three levels (coarse, medium, fine) of a sum of modes whose frequencies converge at order p."""
    return [sum(damped(w + (h ** p) * dw * (1 - 1j), a, ph) for w, a, ph in parts) for h in (4.0, 2.0, 1.0)]


def with_error(y, delta, p=4):
    """Three levels of y with an additive smooth error converging at order p (floor ~ delta)."""
    err = np.exp(-0.005 * np.maximum(T - 190, 0)) * np.cos(1.1 * T) * (T > 140)
    return [y + (h ** p) * delta * err for h in (4.0, 2.0, 1.0)]


def near(stable, w, rel=1e-4):
    return [c for c in stable if abs(complex(*c["omega"]) - w) < rel * abs(w)]


def comp(w, s_re=1e-6, s_im=1e-6, meth=(1e-7, 1e-7), ctl=None, ctl_state=None):
    """A stable-component dict as ringing.extract (and signatures._ringing for the control fields) writes it: a known
    refinement sigma is the estimate of a CONVERGED ladder, an unknown one an UNQUANTIFIED ladder (every ladder carries
    its state and levels, here the fine value repeated)."""
    lad = lambda s, x: {"state": "CONVERGED" if s is not None else "UNQUANTIFIED", "sigma_num": s, "levels": [x] * 3}
    c = {"omega": [w.real, w.imag], "re": lad(s_re, w.real), "im": lad(s_im, w.imag),
         "sigma_method_re": meth[0], "sigma_method_im": meth[1], "tail_like": w.real < rules.TAIL_RE_MAX}
    if ctl_state is not None:
        c.update(controls_state=ctl_state, sigma_controls_re=None if ctl is None else ctl[0],
                 sigma_controls_im=None if ctl is None else ctl[1],
                 interp_state="ASSESSED", sigma_interp_re=0.0, sigma_interp_im=0.0)
    return c


def mode(w, sigma=1e-8, bid="m"):
    return types.SimpleNamespace(omega=w, sigma_num=sigma, branch_id=bid, family="x")


class FitEnd(unittest.TestCase):
    def signal(self, bump=True):
        prompt = np.where(T >= 100, np.exp(-((T - 110) / 8) ** 2) * np.cos(0.5 * (T - 110)), 0.0)
        ring = np.where(T >= 140, 0.3 * np.exp(-0.1 * (T - 140)) * np.cos(0.4 * (T - 140)), 0.0)
        late = 1e-6 * np.exp(-((T - 450) / 10) ** 2) * np.cos(0.4 * T) if bump else 0.0
        return prompt + ring + late

    def test_local_crest_first_drop_not_hilbert_last_crossing(self):
        # GS 0.44 failure: a non-local circular Hilbert envelope (last crossing) ended the fit at the hard end
        # (499.94 M) where the local crest was ~1e-3 of the threshold.  Reproduce the old rule, then the new one.
        y, floor = self.signal(), np.full(T.shape, 1e-9)
        m = T >= 100.0
        env, tt = np.abs(hilbert(y[m])), T[m]
        ok = (env >= rules.MP_FLOOR_FACTOR * 1e-9) & (tt >= 190.0) & (tt <= 500.0)
        old = float(tt[ok][-1])
        self.assertGreater(old, 499.0)                                   # the old failure, reproduced
        old_nobump = float(tt[(np.abs(hilbert(self.signal(False)[m])) >= 1e-7) & (tt >= 190) & (tt <= 500)][-1])
        self.assertGreater(old_nobump, 499.0)                            # wrap leakage alone reaches the hard end
        d = ringing.end_detail(T, y, floor, 190.0, 500.0, WIDTH)
        # local crest 0.3 e^{-0.1 (t - 140)} reaches 100 x 1e-9 near 289 M (+ half a carrier period of crest)
        self.assertEqual(d["reason"], "BELOW_THRESHOLD")
        self.assertTrue(285.0 < d["end"] < 305.0, d)                     # first drop; the 450 M bump does not extend it
        self.assertGreaterEqual(d["margin_at_end"], 1.0)
        self.assertLess(d["crest_over_floor_after_end"], rules.MP_FLOOR_FACTOR)
        k = np.searchsorted(T, d["end"])
        self.assertLess(ringing.crest(y, WIDTH)[k + 1], rules.MP_FLOOR_FACTOR * 1e-9)
        rr = ringing.extract(entry([y, y, y]), 1.0, floor=floor, variants=False)
        self.assertEqual(rr.window[1], d["end"])
        self.assertEqual(rr.as_dict()["window_end"]["reason"], "BELOW_THRESHOLD")

    def test_unknown_floor_sample_is_not_passed(self):
        y = self.signal(False)
        for bad in (0.0, np.nan):
            floor = np.full(T.shape, 1e-9)
            floor[(T >= 250) & (T < 251)] = bad                          # unknown floor: never "above floor"
            d = ringing.end_detail(T, y, floor, 190.0, 500.0, WIDTH)
            self.assertEqual(d["reason"], "FLOOR_UNKNOWN_SAMPLE")
            self.assertTrue(249.0 < d["end"] < 250.0)
        floor = np.full(T.shape, 1e-9)
        floor[T < 200] = 0.0
        d = ringing.end_detail(T, y, floor, 190.0, 500.0, WIDTH)
        self.assertEqual((d["reason"], d["end"]), ("FLOOR_UNKNOWN_AT_START", 190.0))
        # a window cut by an unknown floor is a failed search (FLOOR_UNKNOWN), not an empty one: it used to read
        # NO_SIGNAL ("signal above its floor only until 190 M") although the floor there is unknown
        rr = ringing.extract(entry([y, y, y]), 1.0, floor=floor)
        self.assertEqual(rr.status, "FLOOR_UNKNOWN")
        self.assertIn("FLOOR_UNKNOWN_AT_START", rr.note)


class Candidates(unittest.TestCase):
    def test_faster_decaying_weak_pole_survives_late_starts(self):
        # WH 2.02 odd-3 / WH 2.05 even-2: found in every run but removed from the late-start runs by the per-run
        # cut at 1e-3 of each run's dominant component, then rejected everywhere.  Selection is now once, vs floor.
        w1, w2 = 0.37 - 0.01j, 0.53 - 0.14j
        rr = ringing.extract(entry(converging([(w1, 0.1, 0.0), (w2, 0.008, 1.0)])), 1.0, variants=False)
        self.assertEqual(rr.status, "OK")
        self.assertEqual(len(near(rr.stable, w2)), 1)
        r240 = next(r for r in rr.runs if r["level"] == 2 and r["start"] == 240.0)
        big = max(abs(c.at(240.0)) for c in r240["components"])
        old_cut = 1e-3                    # the retired per-run cut (rules.MP_MIN_AMPLITUDE, no longer used by ringing)
        old_kept = [c for c in r240["components"] if abs(c.at(240.0)) >= old_cut * big]
        self.assertFalse(any(abs(c.omega - w2) < 1e-3 for c in old_kept))   # the old cut would have dropped it

    def test_component_below_candidate_floor_is_not_reported(self):
        w1, w2 = 0.37 - 0.01j, 0.30 - 0.002j
        y = damped(w1, 0.1) + damped(w2, 2e-7)
        rr = ringing.extract(entry([y, y, y]), 1.0, floor=np.full(T.shape, 1e-7), variants=False)
        self.assertEqual(near(rr.stable, w2), [])
        rej = [r for r in rr.rejected if abs(complex(*r["omega"]) - w2) < 1e-4]
        self.assertEqual([r["reason"] for r in rej], ["BELOW_CANDIDATE_FLOOR"])
        self.assertLess(rej[0]["local_snr_max"], rules.MP_CANDIDATE_SNR)


class Stability(unittest.TestCase):
    w1, w2 = 0.400 - 0.020j, 0.405 - 0.022j          # near-degenerate doublet (inside each other's gate)

    def test_doublet_resolved_one_to_one(self):
        y = damped(self.w1, 0.1) + damped(self.w2, 0.03, 2.0)
        rr = ringing.extract(entry([y, y, y]), 1.0, floor=np.full(T.shape, 1e-12), variants=False)
        a, b = near(rr.stable, self.w1), near(rr.stable, self.w2)
        self.assertEqual((len(a), len(b)), (1, 1))
        self.assertAlmostEqual(complex(*b[0]["a190_over_A_ref"]), 0.03 * np.exp(2j), delta=1e-8)

    def test_doublet_member_missing_on_one_level(self):
        # the weaker member is absent on the coarse level: nearest matching (not one-to-one, no amplitude test)
        # let it match the stronger member's component there and called it stable
        full = damped(self.w1, 0.1) + damped(self.w2, 0.03, 2.0)
        rr = ringing.extract(entry([damped(self.w1, 0.1), full, full]), 1.0, floor=np.full(T.shape, 1e-12),
                             variants=False)
        old = all(ringing._close(min(r["components"], key=lambda d: abs(d.omega - self.w2)).omega, self.w2)
                  for r in rr.runs)
        self.assertTrue(old)                                              # the old rule would report it
        self.assertEqual(near(rr.stable, self.w2), [])
        self.assertEqual(len(near(rr.stable, self.w1)), 1)
        rej = [r for r in rr.rejected if abs(complex(*r["omega"]) - self.w2) < 1e-4]
        self.assertIn(rej[0]["reason"], ("SHARED_MATCH", "AMPLITUDE_INCONSISTENT"))
        self.assertEqual(rej[0]["first_failed_run"]["level"], 0)

    def test_amplitude_inconsistent_component_rejected(self):
        # same frequency on every level but its amplitude differs by 2x on the coarse level: not stable
        w1, w2 = 0.37 - 0.01j, 0.55 - 0.03j
        lv = [damped(w1, 0.1) + damped(w2, a) for a in (0.02, 0.01, 0.01)]
        rr = ringing.extract(entry(lv), 1.0, floor=np.full(T.shape, 1e-12), variants=False)
        self.assertEqual(near(rr.stable, w2), [])
        rej = [r for r in rr.rejected if abs(complex(*r["omega"]) - w2) < 1e-4]
        self.assertEqual(rej[0]["reason"], "AMPLITUDE_INCONSISTENT")


class Tail(unittest.TestCase):
    def test_power_law_tail_flagged_and_remainder_reported(self):
        w = 0.44 - 0.0636j
        tail = np.where(T > 150, 2e-4 * (90.0 / np.maximum(T - 100, 1.0)) ** 6 * (1 - np.exp(-(T - 150) ** 2 / 20)), 0)
        y = damped(w, 0.1) + tail
        rr = ringing.extract(entry([y, y, y]), 1.0, floor=np.full(T.shape, 1e-12), variants=False)
        self.assertEqual(len(near(rr.stable, w, 1e-6)), 1)
        for c in rr.stable:                                               # never a pole below TAIL_RE_MAX
            self.assertEqual(c["tail_like"], c["omega"][0] < rules.TAIL_RE_MAX)
        osc = [c for c in rr.stable if not c["tail_like"]]
        self.assertEqual(len(osc), 1)
        rem = rr.remainder                                                # what the poles leave: the tail
        self.assertGreater(rem["max_crest_over_floor"], 1e3)
        self.assertFalse(rem["oscillatory"])
        cmp = ringing.compare_with_modes(rr.stable, [mode(w)])
        self.assertEqual(rr.stable[cmp[0]["component_index"]]["omega"], osc[0]["omega"])
        # a tail-like component is never matched to a mode, BH-like or found
        tl = comp(0.005 - 0.02j)
        self.assertEqual(ringing.compare_with_modes([tl], [mode(0.0051 - 0.02j)])[0]["state"], "NOT_SEEN")
        self.assertIsNone(ringing.find([tl], 0.005 - 0.02j))
        self.assertIsNone(ringing.bh_like([tl]))


class Uncertainty(unittest.TestCase):
    def test_each_signal_graded_with_its_declared_order(self):
        # the BH reference used to be graded with the residual's order (p = 2): NON_ASYMPTOTIC instead of CONVERGED
        lv = converging([(ringing.BH_QNM, 0.03, 0.3)], dw=1e-8, p=4)
        e = entry(lv, declared={"eco": 2, "bh": 4, "residual": 2})
        bh = near(ringing.extract(e, 1.0, signal="bh", variants=False).stable, ringing.BH_QNM)[0]
        self.assertEqual(bh["re"]["state"], "CONVERGED")
        self.assertAlmostEqual(bh["re"]["p_obs"], 4.0, delta=0.1)
        res = near(ringing.extract(e, 1.0, signal="res", variants=False).stable, ringing.BH_QNM)[0]
        self.assertEqual(res["re"]["state"], "NON_ASYMPTOTIC")

    def test_method_variants_propagated_to_omega_and_amplitude(self):
        w1, w2 = 0.37 - 0.01j, 0.45 - 0.004j
        lv = converging([(w1, 0.1, 0.0), (w2, 1e-9, 0.5)], dw=1e-9)
        rr = ringing.extract(entry(lv), 1.0, floor=np.full(T.shape, 1e-15))
        names = [m["name"] for m in rr.method_variants]
        self.assertEqual(names, ["end-40", "end-80", "dt0.35", "dt1.4", "rank1e-07", "rank1e-11", "order12"])
        weak = near(rr.stable, w2, 1e-3)[0]
        self.assertIn("rank1e-07", weak["method_variants_lost"])          # lost variants are listed, not ignored
        n_lost = len(weak["method_variants_lost"])
        self.assertEqual(weak["method_variants_found"], [len(names) - n_lost, len(names)])
        # re-audit I4-F4: a lost variant's deviation is unknown, not zero: the method term is unknown (the spread over
        # the variants that kept it is only descriptive), and every decision that needs it decides nothing
        self.assertEqual(weak["method_basis"], "METHOD_VARIANT_LOST")
        self.assertEqual((weak["sigma_method_re"], weak["sigma_method_im"], weak["a190_sigma_method"]),
                         (None, None, [None, None]))
        kept = weak["method_spread_over_kept_variants"]
        self.assertTrue(all(math.isfinite(x) for x in (kept["re"], kept["im"], *kept["a190"])))
        self.assertEqual(ringing.component_terms(weak, "re"), (None, "UNQUANTIFIED"))
        self.assertIsNone(ringing.component_sigma(weak, "im")[0])
        r = ringing.compare_with_modes([weak], [mode(w2)])[0]
        self.assertEqual(r["state"], "SEEN_UNQUANTIFIED")
        self.assertTrue(any(m.startswith("sigma_method_re (method variants lost: ") and "rank1e-07" in m
                            for m in r["missing"]), r["missing"])
        far = dict(weak, omega=[w2.real + 5e-3, w2.imag])                  # an unknown method term never rejects
        self.assertNotEqual(ringing.likeness(far, w2)["state"], "BEYOND")
        strong = near(rr.stable, w1)[0]
        self.assertEqual(strong["method_variants_found"], [len(names), len(names)])
        self.assertEqual(strong["method_basis"], "START_AND_METHOD_VARIANTS")
        self.assertEqual(len(strong["a190_sigma_method"]), 2)
        quick = near(ringing.extract(entry(lv), 1.0, floor=np.full(T.shape, 1e-15), variants=False).stable, w1)[0]
        self.assertEqual((quick["method_basis"], quick["method_variants_found"]), ("START_VARIANTS_ONLY", [0, 0]))


class ComplexAmplitude(unittest.TestCase):
    def test_minus_bh_sign_and_phase(self):
        a = 0.03 * np.exp(0.4j)
        bh, fl = damped(ringing.BH_QNM, abs(a), 0.4), np.full(T.shape, 1e-13)
        rb = ringing.extract(entry([bh] * 3), 1.0, signal="bh", floor=fl, variants=False)
        cb = ringing.find(rb.stable, ringing.BH_QNM)
        self.assertAlmostEqual(complex(*cb["a190_over_A_ref"]), a, delta=1e-10)
        for rot, minus in ((0.0, True), (0.01, False)):                 # a phase rotation is not "minus BH"
            res = damped(ringing.BH_QNM, abs(a), 0.4 + math.pi + rot)
            cr = ringing.find(ringing.extract(entry([res] * 3), 1.0, floor=fl, variants=False).stable, ringing.BH_QNM)
            ratio = complex(*cr["a190_over_A_ref"]) / complex(*cb["a190_over_A_ref"])
            self.assertAlmostEqual(abs(ratio), 1.0, delta=1e-9)            # the modulus cannot tell them apart
            self.assertEqual(abs(ratio + 1) < 1e-6, minus)


class CompareWithModes(unittest.TestCase):
    w = 0.44 - 0.06j

    def test_controls_enter_through_combine(self):
        # 8e-6 off in Im: TENSION on refinement + method alone (basis REFINEMENT_ONLY), CONSISTENT once the
        # ASSESSED control sensitivity 5e-6 is included (basis COMPLETE)
        c = comp(self.w + (0 - 8e-6j), 1e-6, 1e-6, (1e-6, 1e-6))
        r = ringing.compare_with_modes([c], [mode(self.w)])[0]
        self.assertEqual((r["state"], r["basis"]), ("TENSION", "REFINEMENT_ONLY"))
        c = comp(self.w + (0 - 8e-6j), 1e-6, 1e-6, (1e-6, 1e-6), (5e-6, 5e-6), "ASSESSED")
        r = ringing.compare_with_modes([c], [mode(self.w)])[0]
        self.assertEqual((r["state"], r["basis"], r["branch_id"], r["component_index"]),
                         ("CONSISTENT", "COMPLETE", "m", 0))
        self.assertAlmostEqual(r["combined_sigma"][1], 1e-6 + 1e-6 + 5e-6 + 1e-8, delta=1e-15)

    def test_unknown_terms_give_seen_unquantified(self):
        cases = [(comp(self.w, ctl=(1e-9, 1e-9), ctl_state="LOST_IN_CONTROL"), mode(self.w), "LOST_IN_CONTROL"),
                 (comp(self.w, ctl=(1e-9, None), ctl_state="ASSESSED"), mode(self.w), "sigma_controls_im"),
                 (comp(self.w, s_im=None), mode(self.w), "im.sigma_num"),
                 (comp(self.w, meth=(1e-7, None)), mode(self.w), "sigma_method_im"),
                 (comp(self.w), mode(self.w, sigma=None), "mode.sigma_num")]
        for c, m, why in cases:
            r = ringing.compare_with_modes([c], [m])[0]
            self.assertEqual(r["state"], "SEEN_UNQUANTIFIED", why)
            self.assertIsNone(r["combined_sigma"])
            self.assertIn(why, r["missing"])
            self.assertEqual((r["branch_id"], r["component_index"]), ("m", 0))   # the match is still recorded

    def test_one_to_one_and_not_seen_reasons(self):
        c = comp(self.w)
        rows = ringing.compare_with_modes([c], [mode(self.w, bid="a"), mode(self.w * (1 + 4e-3), bid="b"),
                                                mode(0.7 - 0.1j, bid="far")],
                                          rejected=[{"omega": [0.7005, -0.1], "reason": "SHARED_MATCH"}])
        st = {r["branch_id"]: r for r in rows}
        self.assertEqual(st["a"]["state"], "CONSISTENT")
        self.assertEqual((st["b"]["state"], st["b"]["not_seen_reason"]), ("NOT_SEEN", "GATE_COMPONENT_ASSIGNED_TO_OTHER_MODE"))
        self.assertAlmostEqual(st["b"]["nearest_relative_distance"], 4e-3 / 1.004, delta=1e-9)
        self.assertEqual((st["far"]["not_seen_reason"], st["far"]["rejected_in_gate"][0]["reason"]),
                         ("CANDIDATE_REJECTED", "SHARED_MATCH"))
        self.assertEqual(ringing.compare_with_modes([c], [mode(0.7 - 0.1j)])[0]["not_seen_reason"],
                         "NO_STABLE_COMPONENT_IN_GATE")


class BHLike(unittest.TestCase):
    def test_tolerance_widened_by_known_sigma_only(self):
        # the BH-likeness tolerance was a fixed 1e-3 disc; it is now max(1e-3 |w_BH|, K_SIG sigma) per axis, and
        # only where the component's sigma on that axis is known
        off = ringing.BH_QNM + (1.2e-3 - 1.2e-3j)                         # outside the disc on both axes
        known = comp(off, 1e-3, 1e-3, (0.0, 0.0))
        self.assertTrue(ringing.is_bh_like(known))
        self.assertIs(ringing.find([known], ringing.BH_QNM), known)
        self.assertTrue(ringing.bh_like([known])["within_tolerance"])
        for unknown in (comp(off, None, 1e-3, (0.0, 0.0)), comp(off, 1e-3, None, (0.0, 0.0)),
                        comp(off, 1e-3, 1e-3, (0.0, 0.0), (1e-9, 1e-9), "LOST_IN_CONTROL")):
            self.assertFalse(ringing.is_bh_like(unknown))                 # an unknown sigma never widens it
            self.assertIsNone(ringing.find([unknown], ringing.BH_QNM))
            self.assertFalse(ringing.bh_like([unknown])["within_tolerance"])
        # ... nor rejects it: a lost control leaves the tolerance open above the radius (undecided, never BEYOND), and
        # the reading is UNDECIDED, not 'none found'
        lost = comp(off, 1e-3, 1e-3, (0.0, 0.0), (1e-9, 1e-9), "LOST_IN_CONTROL")
        self.assertEqual(ringing.bh_likeness_state(lost), "UNQUANTIFIED")
        nr = ringing.near([lost], ringing.BH_QNM)
        self.assertEqual((nr["state"], nr["component"], nr["undecided"][0]["state"]), ("UNDECIDED", None, "UNQUANTIFIED"))
        # Re and Im separately: a sigma widens only its own axis
        along_re, along_im = ringing.BH_QNM + 2e-3, ringing.BH_QNM + 2e-3j
        self.assertTrue(ringing.is_bh_like(comp(along_re, 1e-3, None, (0.0, 0.0))))
        self.assertFalse(ringing.is_bh_like(comp(along_re, None, 1.0, (0.0, 0.0))))
        self.assertFalse(ringing.is_bh_like(comp(along_re, 1e-12, 1.0, (0.0, 0.0))))
        self.assertTrue(ringing.is_bh_like(comp(along_im, 1e-12, 1e-3, (0.0, 0.0))))
        self.assertFalse(ringing.is_bh_like(comp(along_im, 1.0, 1e-12, (0.0, 0.0))))
        inside = comp(ringing.BH_QNM * (1 + 1e-4), None, None)
        self.assertTrue(ringing.is_bh_like(inside))                       # the registered disc needs no sigma
        self.assertIsNone(ringing.find([known], ringing.BH_QNM, rules.BH_QNM_LIKE_REL, use_sigma=False))

    def test_near_reads_found_undecided_and_not_found_apart(self):
        """ringing.near keeps three readings apart (re-audit F4/I4-F2): FOUND (a WITHIN component; = find), UNDECIDED
        (none WITHIN but one whose likeness is not decided), NOT_FOUND (every non-tail component BEYOND, or none)."""
        w = ringing.BH_QNM
        inside = comp(w * (1 + 1e-4), 1e-9, 1e-9, (0.0, 0.0))
        undecided = comp(w + (1.2e-3 - 1.2e-3j), 1e-3, 1e-3, (0.0, 0.0), (1e-9, 1e-9), "LOST_IN_CONTROL")
        beyond = comp(w + 0.05, 1e-9, 1e-9, (0.0, 0.0))
        tail = comp(0.01 - 0.3j, 1e-9, 1e-9, (0.0, 0.0))
        r = ringing.near([beyond, undecided, inside], w)
        self.assertEqual((r["state"], r["component"]), ("FOUND", inside))
        self.assertIs(ringing.find([beyond, undecided, inside], w), inside)
        self.assertEqual([u["omega"] for u in r["undecided"]], [undecided["omega"]])   # recorded beside the hit
        r = ringing.near([beyond, undecided, tail], w)
        self.assertEqual((r["state"], r["component"]), ("UNDECIDED", None))
        self.assertEqual(r["undecided"][0]["accepted"], [None])
        for stable in ([beyond, tail], [beyond], []):
            r = ringing.near(stable, w)
            self.assertEqual((r["state"], r["component"], r["undecided"]), ("NOT_FOUND", None, []))


class Recoverability(unittest.TestCase):
    def setUp(self):
        self.y = damped(ringing.BH_QNM, 0.03, 0.3)
        self.e = entry(with_error(self.y, 1e-12))

    def test_known_injection_calibrated_over_phases(self):
        # floor ~1.8e-12 here: an injection at 10^-10.5 reaches ~17x the floor (recovered at every phase), one at
        # 1e-11 only ~5.5x (below MP_CANDIDATE_SNR): the threshold is bracketed.  The old relative cut (1e-3 of the
        # dominant component in each run) put it at 3.2e-5 for the same signal, a property of the cut, not the data
        probe = 0.30 - 0.01j
        rec = ringing.recoverability(self.e, 1.0, "res", probe, amplitudes=(1e-10, 10 ** -10.5, 1e-11))
        self.assertEqual((rec["state"], rec["A_thr_over_A_ref"]), ("CALIBRATED", 10 ** -10.5))
        self.assertEqual(rec["phases"], list(rules.RECOVERY_PHASES))
        top, mid, low = rec["rows"]
        self.assertTrue(top["recovered"] and mid["recovered"])
        self.assertEqual(len(mid["phases"]), len(rules.RECOVERY_PHASES))  # every phase must be recovered
        for r in top["phases"] + mid["phases"]:
            self.assertLess(abs(r["phase_error"]), 1e-2)
            self.assertEqual(r["window_end"], rec["window"][1])           # same window as the uninjected signal
        self.assertFalse(low["recovered"])
        self.assertEqual((rec["threshold_bracketed"], rec["A_first_failed_over_A_ref"]), (True, 1e-11))
        # weak genuine components near the threshold: 3x above it is extracted; 10x below it is not, and the
        # statement for it is "not recovered above A_thr", never a zero amplitude
        for amp, seen in ((1e-10, True), (3e-12, False)):
            rr = ringing.extract(entry(with_error(self.y + damped(probe, amp, 1.0), 1e-12)), 1.0, variants=False)
            self.assertEqual(bool(ringing.find(rr.stable, probe, rules.RECOVERY_OMEGA_REL, use_sigma=False)), seen)
        self.assertGreater(rec["A_thr_over_A_ref"], 3e-12)

    def test_states(self):
        y = self.y
        self.assertEqual(ringing.recoverability(entry([y, y, y]), 1.0, "res", 0.3 - 0.01j)["state"], "FLOOR_UNKNOWN")
        quiet = entry(with_error(1e-12 * y, 1e-9))
        r = ringing.recoverability(quiet, 1.0, "res", 0.3 - 0.01j)
        self.assertEqual((r["state"], r["base_status"], r["A_thr_over_A_ref"]), ("NOT_ANALYSED", "NO_SIGNAL", None))
        self.assertEqual(ringing.recoverability(self.e, 1.0, "res", 0.3 + 0.01j)["state"], "NOT_ANALYSED")
        r = ringing.recoverability(self.e, 1.0, "res", 0.3 - 0.01j, amplitudes=(1e-14,), phases=(0.7,))
        self.assertEqual((r["state"], r["A_thr_over_A_ref"]), ("NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", None))
        self.assertFalse(r["threshold_bracketed"])
        # every tested amplitude recovered: CALIBRATED, but A_thr is only an upper bound on the threshold
        r = ringing.recoverability(self.e, 1.0, "res", 0.3 - 0.01j, amplitudes=(1e-6,), phases=(0.7,))
        self.assertEqual((r["state"], r["A_thr_over_A_ref"]), ("CALIBRATED", 1e-6))
        self.assertEqual((r["threshold_bracketed"], r["A_first_failed_over_A_ref"]), (False, None))


class LowerBracket(unittest.TestCase):
    """ringing.recoverability(lower_bracket=True): every phase at every tested amplitude; A_none is the largest tested
    amplitude recovered at no phase with every smaller one also recovered at no phase (re-audit ITEM1-F1)."""
    AMPS = (1e-2, 10 ** -2.5, 1e-3, 10 ** -3.5, 1e-4)

    W = 0.6 - 0.2j

    @staticmethod
    def fake(w, a, ph, decided=True):
        """A stable component at w with a(190) = a e^{i ph}: CONVERGED ladders (decided on the fine value), or a
        NON_ASYMPTOTIC Re ladder whose coarse level lies outside the RECOVERY_OMEGA_REL disc and the others inside
        (its likeness at w changes with resolution: undecided)."""
        lad = lambda v, s, off: {"state": s, "sigma_num": 1e-12, "levels": [v + off, v, v]}
        re = lad(w.real, "CONVERGED", 0.0) if decided else lad(w.real, "NON_ASYMPTOTIC", 2 * rules.RECOVERY_OMEGA_REL)
        return {"omega": [w.real, w.imag], "a190_over_A_ref": [a * math.cos(ph), a * math.sin(ph)], "re": re,
                "im": lad(w.imag, "CONVERGED", 0.0)}

    def run_table(self, table, undecided=(0, 0, 0, 0, 0), before=None, **kw):
        """table[i]: the number of phases (the first ones) recovered at AMPS[i]; undecided[i]: the number of the next
        phases at which an undecided component carries the injected amplitude; ``before``: the stable components of
        the uninjected extraction."""
        w = self.W
        e = types.SimpleNamespace(t=np.array([0.0, 1.0]), res=np.zeros(2), eco=np.zeros(2), bh=np.zeros(2))
        phases = rules.RECOVERY_PHASES

        def fake_extract(entry, a_ref, signal="res", data=None, **k):
            if data is None:
                return types.SimpleNamespace(status="OK", window=(190.0, 400.0), floor_state="COMPLETE",
                                             stable=list(before or []), note="", floor=None, window_end={})
            a = data[0] / a_ref
            ph = data[1] / data[0]
            i = min(range(len(self.AMPS)), key=lambda j: abs(math.log(self.AMPS[j] / a)))
            k_ph = min(range(len(phases)), key=lambda j: abs(phases[j] - ph))
            if k_ph < table[i]:                         # the first table[i] phases are recovered
                stable = [self.fake(w, a, ph)]
            elif k_ph < table[i] + undecided[i]:        # the next undecided[i] phases: an undecided component
                stable = [self.fake(w, a, ph, decided=False)]
            else:
                stable = []
            return types.SimpleNamespace(status="OK", window=(190.0, 400.0), floor_state="COMPLETE", stable=stable,
                                         floor=None, window_end={})

        with mock.patch.object(ringing, "extract", fake_extract), \
                mock.patch.object(ringing, "_injection", lambda t, om, ph: np.array([1.0, ph])), \
                mock.patch("eco_signatures.evidence.local_floor", lambda *a, **k: types.SimpleNamespace(total=None)):
            return ringing.recoverability(e, 1.0, "res", w, amplitudes=self.AMPS, **kw)

    def test_a_none_needs_every_smaller_amplitude_unrecovered(self):
        r = self.run_table((4, 3, 0, 1, 0), lower_bracket=True)
        self.assertEqual([x["n_recovered"] for x in r["rows"]], [4, 3, 0, 1, 0])
        self.assertEqual((r["A_thr_over_A_ref"], r["A_first_failed_over_A_ref"]), (1e-2, 10 ** -2.5))
        self.assertEqual(r["A_none_over_A_ref"], 1e-4)                  # 10^-3.5 is recovered at one phase
        d = self.run_table((4, 3, 0, 1, 0))                             # default: unchanged A_thr, no A_none
        self.assertEqual((d["A_thr_over_A_ref"], d["A_first_failed_over_A_ref"]), (1e-2, 10 ** -2.5))
        self.assertIsNone(d["A_none_over_A_ref"])
        self.assertEqual(len(d["rows"]), 2)                             # stops at the first failed amplitude
        self.assertEqual(self.run_table((4, 0, 0, 0, 0), lower_bracket=True)["A_none_over_A_ref"], 10 ** -2.5)
        r = self.run_table((4, 4, 4, 4, 4), lower_bracket=True)          # every amplitude recovered: unbracketed
        self.assertEqual((r["A_thr_over_A_ref"], r["A_none_over_A_ref"], r["threshold_bracketed"]), (1e-4, None, False))
        r = self.run_table((0, 0, 0, 0, 0), lower_bracket=True)          # recovered nowhere: blind up to 1e-2
        self.assertEqual((r["state"], r["A_thr_over_A_ref"], r["A_none_over_A_ref"]),
                         ("NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", None, 1e-2))
        r = self.run_table((4, 2, 1, 1, 1), lower_bracket=True)          # some phase recovered at the smallest
        self.assertIsNone(r["A_none_over_A_ref"])

    def test_an_undecided_reading_is_neither_recovered_nor_unrecovered(self):
        """re-audit F4/I4-F2: an undecided component at the probe (its likeness changes with resolution) is not a
        recovery, and never 'recovered at no phase'; one there before the injection stops the calibration."""
        rel = rules.RECOVERY_OMEGA_REL * abs(self.W)
        und = self.fake(self.W, 1e-2, 0.0, decided=False)
        self.assertEqual(ringing.likeness(und, self.W, rules.RECOVERY_OMEGA_REL, use_sigma=False)["state"],
                         "LEVEL_DEPENDENT")
        self.assertGreater(und["re"]["levels"][0] - self.W.real, rel)
        r = self.run_table((4, 3, 0, 0, 0), undecided=(0, 0, 0, 0, 1), lower_bracket=True)
        self.assertEqual([x["n_recovered"] for x in r["rows"]], [4, 3, 0, 0, 0])
        self.assertEqual([x["n_undecided"] for x in r["rows"]], [0, 0, 0, 0, 1])
        self.assertIsNone(r["A_none_over_A_ref"])                       # undecided at the smallest amplitude
        ph = r["rows"][-1]["phases"][0]
        self.assertEqual((ph["recovered"], ph["undecided"], ph["reading"]), (False, True, "UNDECIDED"))
        r = self.run_table((4, 3, 0, 0, 0), undecided=(0, 0, 2, 0, 0), lower_bracket=True)
        self.assertEqual(r["A_none_over_A_ref"], 10 ** -3.5)            # below the undecided 1e-3 row
        self.assertEqual((r["A_thr_over_A_ref"], r["A_first_failed_over_A_ref"]), (1e-2, 10 ** -2.5))
        r = self.run_table((3, 0, 0, 0, 0), undecided=(1, 0, 0, 0, 0), lower_bracket=True)
        self.assertEqual((r["state"], r["A_thr_over_A_ref"]), ("NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", None))
        self.assertEqual(r["A_none_over_A_ref"], 10 ** -2.5)
        # an undecided component before the injection: the recovered amplitude cannot be attributed
        r = self.run_table((4, 4, 4, 4, 4), before=[und], lower_bracket=True)
        self.assertEqual((r["state"], r["A_thr_over_A_ref"], r["A_none_over_A_ref"], r["rows"]),
                         ("COMPONENT_BEFORE_INJECTION_UNDECIDED", None, None, []))
        self.assertEqual((r["component_before_injection_state"], r["component_before_injection"]), ("UNDECIDED", None))
        self.assertEqual(r["component_before_injection_undecided"], [[und["omega"], "LEVEL_DEPENDENT"]])
        # a decided one before the injection is subtracted (FOUND), as before
        r = self.run_table((4, 4, 4, 4, 4), before=[self.fake(self.W, 0.0, 0.0)], lower_bracket=True)
        self.assertEqual((r["component_before_injection_state"], r["state"]), ("FOUND", "CALIBRATED"))


class Track(unittest.TestCase):
    def test_track_control_record(self):
        w1, w2 = 0.37 - 0.01j, 0.53 - 0.05j
        y = damped(w1, 0.1) + damped(w2, 0.01, 1.0)
        rr = ringing.extract(entry([y, y, y]), 1.0, floor=np.full(T.shape, 1e-12), variants=False)
        st = [near(rr.stable, w)[0] for w in (w1, w2)]
        ctl = damped(w1 * (1 + 1e-7), 0.1) + damped(w2, 0.01, 1.0)
        got = ringing.track(T, ctl, rr.window, st, 1.0)
        self.assertTrue(all(g is not None for g in got))
        self.assertAlmostEqual(got[0].omega, w1 * (1 + 1e-7), delta=1e-9)
        lost = ringing.track(T, damped(w1, 0.1), rr.window, st, 1.0)
        self.assertIsNotNone(lost[0])
        self.assertIsNone(lost[1])                                        # removed in the control: lost, not zero


class RealizedFloor(unittest.TestCase):
    """The ringing floor is graded on the realized fit window: one undefined floor sample outside the fit must not
    void the extraction (the GS@O120 control: its grid has a sample at exactly t = 500 M, inside the closed late
    window and inside the [500, inf) refinement segment, whose BH ladder is unquantified)."""
    T2 = np.round(0.06 + 0.07 * np.arange(7427), 9)          # the O120 control grid: a sample at exactly 500.0

    def entry2(self, w=0.44 - 0.064j, bad_from=500.0, bad_to=np.inf):
        t = self.T2
        y = np.where(t >= 150, (0.1 * np.exp(-1j * w * (t - 190.0))).real, 0.0) * (
            1 - np.exp(-np.maximum(t - 150, 0) ** 2 / 20.0))
        err = np.exp(-0.005 * np.maximum(t - 190, 0)) * np.cos(1.1 * t) * (t > 140)
        bad = (t >= bad_from) & (t < bad_to)
        # order-4 convergence, except on [bad_from, bad_to): observed order 0.5 there (ladder UNQUANTIFIED)
        lv = [y + np.where(bad, c * 1e-9, h ** 4 * 1e-12) * err
              for h, c in ((4.0, 1.0 + 2 ** 0.5), (2.0, 1.0), (1.0, 0.0))]
        return types.SimpleNamespace(t=t, res=np.array(lv), eco=np.array(lv), bh=np.array(lv), model="GS", modes=[],
                                     ratio=2.0, declared_order={"eco": 4, "bh": 4, "residual": 4},
                                     residual_source="STORED_CORRECTION", native={},
                                     controls_override=numerics.ControlSet("NOT_ASSESSED", "synthetic entry"))

    def test_one_undefined_edge_sample_no_longer_voids_the_extraction(self):
        from eco_signatures import evidence
        e = self.entry2()
        width = int(round(ringing.CARRIER / 0.07))
        old = evidence.local_floor(e, "res", width, window="L")          # the old rule: the whole late window graded
        self.assertEqual((old.state, old.total), (evidence.UNQUANTIFIED, None))   # -> FLOOR_UNKNOWN, reproduced
        rr = ringing.extract(e, 1.0, variants=False)
        self.assertEqual(rr.status, "OK")
        we = rr.window_end
        self.assertEqual(we["reason"], "FLOOR_UNKNOWN_SAMPLE")           # the fit stops before the unknown floor
        self.assertLess(rr.window[1], 500.0 - 0.4 * ringing.CARRIER)     # crest half-width before t = 500
        self.assertEqual(we["floor_state_graded_on"], [190.0, rr.window[1]])
        self.assertEqual(rr.floor_state, evidence.REFINEMENT_ONLY)        # controls NOT_ASSESSED in this entry
        self.assertEqual(we["floor_state_late_window"], evidence.UNQUANTIFIED)   # recorded, not hidden
        self.assertEqual(we["floor_undefined_spans_late_window"][-1][1], 500.0)
        self.assertTrue(near(rr.stable, 0.44 - 0.064j))
        rec = ringing.recoverability(e, 1.0, "res", 0.30 - 0.01j, amplitudes=(1e-8,), phases=(0.7,))
        self.assertEqual((rec["state"], rec["floor_state"], rec["window"]), ("CALIBRATED", evidence.REFINEMENT_ONLY,
                                                                            list(rr.window)))

    def test_floor_and_label_come_from_one_term_set(self):
        """re-audit I2-F3/I4-F1: a control waveform undefined only late in L (after the realized end) was left out of
        the floor (assessed on L) while floor_state, graded on the realized window, counted it: COMPLETE on a floor
        without controls.  Now the term is added, the end rule rerun, and the label grades exactly the floor's terms;
        recoverability injects into that same floor."""
        from eco_signatures import evidence
        t = T
        w = 0.44 - 0.2j                                                   # fast decay: the window ends early
        y = np.where(t >= 150, (0.1 * np.exp(-1j * w * (t - 190.0))).real, 0.0) * (
            1 - np.exp(-np.maximum(t - 150, 0) ** 2 / 20.0))
        err = np.exp(-0.005 * np.maximum(t - 190, 0)) * np.cos(1.1 * t) * (t > 140)
        lv = np.array([y + h ** 4 * 1e-12 * err for h in (4.0, 2.0, 1.0)])
        d = 1e-6 * np.cos(0.9 * t)
        d[t > 470.0] = np.nan                                             # undefined only late in L
        cs = numerics.ControlSet("ASSESSED", "synthetic", [numerics.ControlWave("cr", "correction", 1.0, "x_fine",
                                                                                  "v", "f", d)])
        e = types.SimpleNamespace(t=t, res=lv, eco=lv, bh=lv, model="GS", modes=[], ratio=2.0,
                                  declared_order={"eco": 4, "bh": 4, "residual": 4},
                                  residual_source="STORED_CORRECTION", native={}, controls_override=cs)
        e._numerics_cache = {"interp_signed": {"res": np.zeros_like(t), "eco": np.zeros_like(t),
                                               "bh": np.zeros_like(t)}}
        width = int(round(ringing.CARRIER / 0.07))
        ew = evidence.error_waveforms(e, "res", "L")
        self.assertIsNone(ew[1]["controls"])                              # L-assessed: controls left out
        old = evidence.floor_of(ew, width, partial=True)
        old_end = ringing.end_detail(t, lv[2], old.total, 190.0, 500.0, width)["end"]
        self.assertLess(old_end, 470.0)
        self.assertEqual(ew.over(190.0, old_end)[0], evidence.COMPLETE)   # the old label: COMPLETE, floor w/o controls
        rr = ringing.extract(e, 1.0, variants=False)
        we = rr.window_end
        self.assertEqual(we["floor_terms"], ["controls", "interpolation"])
        self.assertGreaterEqual(we["floor_rebuilt_on_realized_window"], 1)
        self.assertLess(rr.window[1], old_end)                            # the higher floor ends the window earlier
        self.assertEqual(rr.floor_state, evidence.COMPLETE)
        ref = evidence.floor_of(ew.over(190.0, rr.window[1]), width, partial=True).total
        m = (t >= 190.0) & (t <= rr.window[1])
        np.testing.assert_allclose(rr.floor[m], ref[m])                   # the label's terms are the floor's terms
        rec = ringing.recoverability(e, 1.0, "res", 0.30 - 0.01j, amplitudes=(1e-2,), phases=(0.7,))
        self.assertEqual((rec["floor_state"], rec["floor_terms"], rec["window"]),
                         (evidence.COMPLETE, ["controls", "interpolation"], list(rr.window)))
        # re-audit I2-F1: the refinement term's grade on the realized window is recorded with the floor
        st = ew.over(190.0, rr.window[1])[2]
        self.assertEqual((we["floor_refinement_state"], we["floor_refinement_term"]),
                         (st["refinement"], st["refinement_term"]))
        self.assertIn(we["floor_refinement_term"], ("ESTIMATE", "DESCRIPTIVE_SPREAD"))
        self.assertEqual(rec["floor_refinement_term"], we["floor_refinement_term"])

    def test_unknown_floor_at_the_start_is_a_failed_search_not_no_signal(self):
        from eco_signatures import evidence
        e = self.entry2(bad_from=190.0, bad_to=300.0)                    # the [190, 300) ladder unquantified
        rr = ringing.extract(e, 1.0, variants=False)
        self.assertEqual(rr.status, "FLOOR_UNKNOWN")
        self.assertEqual(rr.floor_state, evidence.UNQUANTIFIED)
        self.assertEqual(rr.window_end["reason"], "FLOOR_UNKNOWN_AT_START")
        rec = ringing.recoverability(e, 1.0, "res", 0.30 - 0.01j, amplitudes=(1e-8,), phases=(0.7,))
        self.assertEqual(rec["state"], "FLOOR_UNKNOWN")


if __name__ == "__main__":
    unittest.main()
