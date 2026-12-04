"""Closure tests for the numerical floors (reaudit R4, with R1 #13, R3 #17, R5 #15/#16, R6 #9, R8, and the closure
review r1-r3): evidence.py, numerics.py, pulses.py, spectral.py, measures.py, delays.py.

Every test is adversarial: the mutation that used to slip through (identical levels, a missing or NaN library norm,
an unquantified own ladder, a zero floor, a whole-record envelope, the fine floor used for a coarse level, a crossing
of the floor taken as an onset, an edge lag taken as a delay, a pointwise floor below the residual's own level spread,
a stale re-run control block) must now give UNQUANTIFIED, NOT_ASSESSED, None, FLOOR_UNKNOWN, BELOW_FLOOR or no
detection.  Synthetic entries only, except one real-block check that is skipped when signatures/runs is absent.
"""
import json
import math
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np

from eco_signatures import delays, evidence, measures, numerics, paths, pulses, rules, spectral
from eco_signatures.numerics import ControlSet, ControlWave

DT = 0.1
T = np.arange(0.0, 520.0 + DT / 2, DT)
Z = np.zeros_like(T)
W = 0.4
CARRIER = 2 * math.pi / W
WIDTH = int(round(CARRIER / DT))
UNQ, NA_, CONV = evidence.UNQUANTIFIED, evidence.NON_ASYMPTOTIC, evidence.CONVERGED


def packet(t0, amp=1.0, w=W, width=8.0):
    return amp * np.exp(-((T - t0) / width) ** 2) * np.cos(w * (T - t0))


def spike(t0, amp=1e-3, width=0.3):
    """A strong narrow non-oscillatory spike: its local analytic envelope leaks over a few carrier periods."""
    return amp * np.exp(-((T - t0) / width) ** 2)


def levels(y, s, eps=1e-9, ratio=4.0):
    """Three distinguishable levels (coarse, medium, fine) converging towards y at order log2(ratio)."""
    return [y + eps * ratio ** (-k) * s for k in range(3)]


def controls(kind="BOTH", diff=None):
    d = Z if diff is None else diff
    if kind == "BOTH":
        return ControlSet("ASSESSED", "synthetic", [ControlWave("ce", "eco", 1.0, "x_fine", "v", "f", d),
                                                     ControlWave("cb", "bh", -1.0, "y_fine", "v", "f", Z)])
    if kind == "ECO_ONLY":
        return ControlSet("ASSESSED", "synthetic", [ControlWave("ce", "eco", 1.0, "x_fine", "v", "f", d)])
    if kind == "CORRECTION":
        return ControlSet("ASSESSED", "synthetic", [ControlWave("cc", "correction", 1.0, "x_fine", "v", "f", d)])
    return ControlSet("NOT_ASSESSED", "synthetic: none")


def entry(eco, bh, res=None, ctl="BOTH", interp=True, source="DIFFERENCE", library=None, orders=(2.0, 2.0, 2.0)):
    res = res if res is not None else [a - b for a, b in zip(eco, bh)]
    e = SimpleNamespace(t=T, eco=list(eco), bh=list(bh), res=list(res), residual_source=source, model="GS",
                        declared_order={"residual": orders[0], "eco": orders[1], "bh": orders[2]},
                        library_windows=library or {}, controls_override=controls(ctl), A_ref=1.0, x_interface=-3.0,
                        experiment={"source_global_rstar": 55.0, "observer_global_rstar": 95.0, "sigma": 4.0})
    e._numerics_cache = {"interp_signed": ({"res": Z, "eco": Z, "bh": Z} if interp else
                                           {"res": None, "eco": None, "bh": None})}
    return e


def stored(res, ctl="CORRECTION", bh=None):
    bh = bh if bh is not None else [packet(140.0)] * 3
    return entry([r + b for r, b in zip(res, bh)], bh, res=res, ctl=ctl, source="STORED_CORRECTION")


def converged_entry(**kw):
    eco = levels(0.3 * packet(170.0) + 0.05 * packet(330.0), np.sin(0.05 * T))
    bh = levels(packet(150.0), np.cos(0.07 * T))
    return entry(eco, bh, **kw)


def library(late):
    return {"observable_resolution": {"late": late}}


# ------------------------------------------------------------------ ladder
class Ladder(unittest.TestCase):
    def test_identical_levels_unquantified(self):                    # R4 #26: never a zero estimate
        x = np.sin(T)
        lad = evidence.ladder([x, x, x], 2.0)
        self.assertEqual((lad.state, lad.estimate), (UNQ, None))
        self.assertTrue(lad.reason.startswith("LEVELS_INDISTINGUISHABLE"))

    def test_low_observed_order_unquantified(self):                  # R4 #7: p_obs 0.5 bounds nothing
        y, s = np.sin(T), np.cos(2 * T)
        lad = evidence.ladder([y + 1e-3 * h ** 0.5 * s for h in (1.0, 0.5, 0.25)], 2.0)
        self.assertAlmostEqual(lad.p_obs, 0.5, places=6)
        self.assertEqual((lad.state, lad.estimate), (UNQ, None))
        self.assertTrue(lad.reason.startswith("LOW_OBSERVED_ORDER"))
        ev = evidence.scalar_uncertainty([1.0 + 1e-3 * h ** 0.5 for h in (1.0, 0.5, 0.25)], 2.0)
        self.assertEqual((ev.state, ev.sigma), (UNQ, None))

    def test_slow_order_is_descriptive_and_covers_the_error(self):   # R4 #7: below the band, not the bare spread
        y, s = np.sin(T), np.cos(2 * T)
        lv = [y + 1e-3 * h * s for h in (1.0, 0.5, 0.25)]                 # p_obs 1 against a declared 2
        lad = evidence.ladder(lv, 2.0)
        self.assertEqual(lad.state, NA_)
        true = float(np.sqrt(np.mean((lv[2] - y) ** 2)))
        self.assertGreaterEqual(lad.estimate, true)
        d = evidence.scalar_uncertainty([1.0 + 1e-3 * h for h in (1.0, 0.5, 0.25)], 2.0).as_dict()
        self.assertEqual(d["sigma_kind"], "DESCRIPTIVE_SPREAD")

    def test_non_finite_level(self):
        x = np.sin(T)
        y = x.copy()
        y[100] = np.nan
        self.assertEqual(evidence.ladder([x + 1e-6, y, x], 2.0).reason, "NON_FINITE_LEVEL_DATA")


# ------------------------------------------------------------------ window evidence
class WindowComposition(unittest.TestCase):
    def test_unquantified_own_ladder_is_not_the_member_sum(self):    # R1 #13
        e = converged_entry()
        e.res = [r.copy() for r in e.res]
        e.res[0][int(250 / DT)] = np.nan
        ev = evidence.window_evidence(e, "L")
        self.assertEqual(ev.refinement_state, UNQ)
        self.assertIsNone(ev.e_refinement)
        self.assertIsNone(ev.e_rms)
        self.assertIsNotNone(ev.e_members)                            # reported beside it, never substituted
        self.assertIsNone(ev.resolved)

    def test_member_bound_only_when_own_levels_agree(self):          # R4 #6: labelled, not silent
        s = np.sin(0.05 * T)
        eco = levels(0.3 * packet(250.0), s)
        bh = levels(packet(150.0), s)                                 # same level errors: residual levels identical
        ev = evidence.window_evidence(entry(eco, bh), "L")
        self.assertEqual(ev.refinement_state, NA_)
        self.assertEqual(ev.detail.get("refinement_basis"), evidence.MEMBER_BOUND_ONLY)
        self.assertIsNone(ev.e_residual_own)
        self.assertEqual(ev.e_refinement, ev.e_members)

    def test_no_cancellation_credit(self):                           # ECO/BH errors never cancel in the floor
        s = np.sin(0.05 * T)
        eco = levels(0.3 * packet(250.0), s)
        bh = levels(packet(150.0), s + 1e-3 * np.cos(0.11 * T))
        ev = evidence.window_evidence(entry(eco, bh), "L")
        self.assertGreater(ev.e_members, 100 * ev.e_residual_own)
        self.assertGreaterEqual(ev.e_refinement, ev.e_members)

    def test_missing_or_bad_library_norm_is_unknown(self):           # R4 #1, R8: None, never 0.0
        for row in ({"non_subdominant_controls_L2": float("nan")}, {"non_subdominant_controls_L2": None},
                    {"non_subdominant_controls_L2": -1.0}, {"non_subdominant_controls_L2": "1e-9"},
                    {"non_subdominant_controls_L2": True}, {}, None):
            e = converged_entry(ctl="NONE", library=library(row) if row is not None else {})
            with self.subTest(row=row):
                self.assertIsNone(evidence.controls_rms(e, "L"))
                self.assertIsNone(evidence.library_controls_rms(e, "L", 310.0))
                ev = evidence.window_evidence(e, "L")
                self.assertEqual((ev.controls_state, ev.e_controls), (evidence.NOT_ASSESSED, None))
                self.assertEqual(ev.state, evidence.REFINEMENT_ONLY)
                self.assertIn("controls", ev.missing_terms)
        e = converged_entry(ctl="NONE", library=library({"non_subdominant_controls_L2": 0.0}))
        self.assertEqual(evidence.controls_rms(e, "L"), 0.0)          # a reported zero is reported, not missing
        e = converged_entry(ctl="NONE", library=library({"non_subdominant_controls_L2": 3.1e-9}))
        self.assertIsNone(evidence.library_controls_rms(e, "P", 70.0, bounds=(20.0, 90.0)))   # outside every window

    def test_no_control_acting_is_not_assessed(self):                # R1 / R4 new issue: never ASSESSED 0.0
        e = converged_entry(ctl="ECO_ONLY")
        ev = evidence.window_evidence(e, "L")
        self.assertEqual((ev.controls_state, ev.e_controls), (evidence.NOT_ASSESSED, None))
        self.assertIn("bh", ev.detail["controls_reason"])
        self.assertEqual(evidence.error_waveforms(e, "res", "L")[2]["controls"], evidence.NOT_ASSESSED)
        evb = evidence.window_evidence(e, "L", signal="bh")
        self.assertEqual(evb.controls_state, evidence.NOT_ASSESSED)
        self.assertIsNone(numerics.get_controls(e).member_sum_abs("bh"))
        self.assertIsNone(numerics.get_controls(e).residual_sum_abs())

    def test_gated_resolution_against_the_library(self):             # R4 #18, R4 #1/#2
        lib = library({"state": "UNRESOLVED", "non_subdominant_controls_L2": None})
        ev = evidence.window_evidence(converged_entry(ctl="NONE", library=lib), "L")
        self.assertEqual(ev.state, evidence.REFINEMENT_ONLY)
        self.assertTrue(ev.resolved)
        self.assertIsNone(ev.resolved_gated)                          # never True on a REFINEMENT_ONLY floor
        self.assertNotIn("agrees", ev.detail["library"])
        ev = evidence.window_evidence(converged_entry(library=lib), "L")
        self.assertEqual(ev.state, evidence.COMPLETE)
        self.assertTrue(ev.resolved_gated)                            # a COMPLETE floor overrides, and it is recorded
        self.assertEqual(ev.detail["library"]["library_state"], "UNRESOLVED")
        self.assertFalse(ev.detail["library"]["agrees"])
        quiet = converged_entry(ctl="NONE")
        quiet.res = [1e-12 * np.sin(0.3 * T) + r * 0 for r in quiet.res]   # far below the members' floor
        ev = evidence.window_evidence(quiet, "L")
        self.assertIs(ev.resolved_gated, False)                       # a negative finding stands


# ------------------------------------------------------------------ numerics
class Numerics(unittest.TestCase):
    def test_interpolation_term_not_zero_filled(self):               # R1 new issue (nan_to_num)
        e = converged_entry()
        keep = T <= 300.0
        e.native = {"eco_fine": {"t": T[keep], "psi": e.eco[2][keep]}, "bh_fine": {"t": T[keep], "psi": e.bh[2][keep]}}
        e._numerics_cache = {}
        sig = numerics.get_interp_signed(e)["res"]
        self.assertTrue(np.all(np.isnan(sig[T > 300.5])))
        self.assertEqual(evidence.window_evidence(e, "L").interp_state, evidence.NOT_ASSESSED)
        self.assertEqual(evidence.window_evidence(e, "P").interp_state, evidence.ASSESSED)
        self.assertEqual(evidence.error_waveforms(e, "res", "L2")[2]["interpolation"], evidence.NOT_ASSESSED)


# ------------------------------------------------------------------ pointwise floors
class PointwiseFloors(unittest.TestCase):
    def test_identical_levels_have_no_floor(self):                   # R4 #3/#4 mutation b2
        y = packet(250.0, 1e-3)
        e = entry([y + packet(150.0)] * 3, [packet(150.0)] * 3)
        lf = evidence.local_floor(e, "res", WIDTH, window="L")
        self.assertEqual(lf.state, UNQ)
        self.assertIsNone(lf.total)
        part = evidence.local_floor(e, "res", WIDTH, window="L", partial=True)
        self.assertTrue(np.all(np.isnan(part.total[(T >= 190) & (T <= 500)])))
        pa = pulses.analyse(e, CARRIER, 120.0, t_from=190.0)
        d = pa.as_dict(1.0, 2.0)
        self.assertEqual(d["search_state"], pulses.FLOOR_UNKNOWN)
        self.assertEqual(d["count_per_level"], [0, 0, 0])
        self.assertIsNone(d["count_stable_across_levels"])           # R3 #17: not a 'stable' zero
        res = spectral.analyse_window(T, e.res, 190.0, 500.0, err=evidence.error_waveforms(e, "res"))
        self.assertEqual(res.floor_state, UNQ)
        self.assertTrue(res.peaks and all(p.above_floor is None for p in res.peaks))

    def test_levels_identical_after_190_only(self):                  # R4 new issue (b8): graded on the window
        s = np.sin(0.05 * T) * (T < 190)
        eco = levels(0.3 * packet(170.0) + 0.05 * packet(330.0) + 0.02 * packet(430.0), s)
        bh = levels(packet(150.0), np.cos(0.07 * T) * (T < 190))
        e = entry(eco, bh)
        err = evidence.error_waveforms(e, "res")
        self.assertNotEqual(err.over(100.0, 150.0)[0], UNQ)
        self.assertEqual(err.over(190.0, 500.0)[0], UNQ)
        res = spectral.analyse_window(T, e.res, 190.0, 500.0, err=err)
        self.assertFalse(any(p.above_floor for p in res.peaks))
        d = pulses.analyse(e, CARRIER, 120.0, t_from=190.0).as_dict(1.0, 2.0)
        self.assertEqual(d["search_state"], pulses.FLOOR_UNKNOWN)

    def test_coarse_only_motion_uses_the_coarse_difference(self):    # local roundoff rule (ladder's d_mf branch)
        s = np.sin(0.05 * T)
        eco = levels(0.3 * packet(170.0) + 0.05 * packet(330.0), s)
        eco[1] = np.where((T >= 230) & (T <= 250), eco[2], eco[1])    # medium = fine there, coarse still differs
        e = entry(eco, levels(packet(150.0), np.cos(0.07 * T)))
        waves, code, seg, _, _ = evidence._pointwise(e, "res")
        self.assertEqual(seg["[190,300)"]["eco"], CONV)                # the segment's scaled (m - f) term is ~0 there
        m = (T >= 239) & (T <= 241)
        self.assertTrue(np.all(np.isfinite(waves["eco"][m])))
        self.assertTrue(np.all(code[m] == 1))
        np.testing.assert_array_equal(waves["eco"][m], (eco[0] - eco[1])[m])
        self.assertNotEqual(evidence.local_floor(e, "res", WIDTH, window="L").state, UNQ)


# ------------------------------------------------------------------ spectral floors
class SpectralFloors(unittest.TestCase):
    w = np.linspace(0.0, 1.5, 3001)
    P = 1.0 / (1.0 + ((w - 0.4) / 0.01) ** 2)

    def test_zero_or_non_finite_floor_is_unknown(self):              # R4 #11: no 1e-300 clamp
        for pf in (np.zeros_like(self.w), np.full_like(self.w, np.nan)):
            pk = [p for p in spectral.peaks(self.w, self.P, 0.02, pf) if abs(p.omega - 0.4) < 0.01]
            self.assertEqual(len(pk), 1)
            self.assertIsNone(pk[0].above_floor)
            self.assertIsNone(pk[0].floor_ratio)

    def test_floor_is_taken_over_the_resolution_width(self):         # R4 #12: not the peak bin alone
        pf = np.full_like(self.w, 1e-12)
        pf[np.argmin(np.abs(self.w - 0.4085))] = 1.0 / 50.0           # inside +-w0/2 of the peak
        pk = [p for p in spectral.peaks(self.w, self.P, 0.02, pf) if abs(p.omega - 0.4) < 0.01][0]
        self.assertIs(pk.above_floor, False)
        self.assertAlmostEqual(pk.floor_ratio, 50.0, places=6)

    def test_each_level_against_its_own_floor(self):                 # R4 #11b
        fine = np.where(T >= 190, np.cos(0.4 * (T - 190)) * np.exp(-0.002 * (T - 190)), 0.0)
        coarse = fine + 0.5 * np.where(T >= 190, np.cos(0.8 * (T - 190)), 0.0)
        err = ("COMPLETE", {"refinement": [1e-9 * np.cos(0.4 * T)]}, {})
        res = spectral.analyse_window(T, [coarse, fine, fine], 190.0, 500.0, variants=(), err=err)
        near = lambda ps, w0: [p for p in ps if abs(p.omega - w0) < 0.02]
        self.assertTrue(near(res.level_peaks_all[0], 0.8))
        self.assertFalse(near(res.level_peaks[0], 0.8))               # explained by its difference from the fine level
        self.assertTrue(near(res.level_peaks[2], 0.4))


# ------------------------------------------------------------------ pulses
class Pulses(unittest.TestCase):
    def test_floor_required(self):                                   # R4 #4: an absent floor is never zero
        with self.assertRaises(ValueError):
            pulses.detect(T, packet(250.0), Z, CARRIER, 150.0, 505.0, 2, None)

    def test_zero_floor_accepts_nothing(self):                       # R4 #4: no 1e-300 clamp
        ps = pulses.detect(T, packet(250.0), Z, CARRIER, 150.0, 505.0, 2, Z)
        self.assertEqual(ps.pulses, [])
        self.assertGreaterEqual(ps.n_floor_unknown, 1)
        self.assertTrue(ps.floor_unknown_spans)

    def test_count_stable_none_without_pulses(self):                 # R3 #17
        empty = pulses.PulseSet(2, [], 0, CARRIER, (150.0, 505.0))
        pa = pulses.PulseAnalysis([empty, empty, empty], None)
        self.assertIsNone(pa.count_stable)
        self.assertIsNone(pa.as_dict(1.0, 2.0)["count_stable_across_levels"])

    def test_weak_late_packet_not_lost_to_distant_leakage(self):     # R3 new issue: local envelope
        bump = 1e-2 / (1.0 + ((T - 160.0) / 5.0) ** 2)                # non-oscillatory: long Hilbert tail
        r = packet(160.0) + bump + packet(470.0, 1e-5)
        k = int(470 / DT)
        self.assertGreater(pulses.envelope(r)[k], 2 * np.max(np.abs(r[k - WIDTH:k + WIDTH])))  # old test fails here
        ps = pulses.detect(T, r, Z, CARRIER, 150.0, 505.0, 2, np.full(T.shape, 1e-12))
        self.assertTrue(any(abs(p.t - 470.0) < 2.0 for p in ps.pulses), [p.t for p in ps.pulses])

    def test_crest_amplitude_and_method_term(self):                  # R5 #16
        r = packet(250.0, 0.3)
        ps = pulses.detect(T, r, Z, CARRIER, 150.0, 505.0, 2, np.full(T.shape, 1e-12))
        self.assertEqual(len(ps.pulses), 1)
        p = ps.pulses[0]
        self.assertEqual(p.a, float(np.max(np.abs(r))))              # the crest maximum, not the analytic estimate
        row = pulses.PulseAnalysis([ps, ps, ps], None).as_dict(0.5, 2.0)["pulses"][0]
        self.assertAlmostEqual(row["amplitude_over_A_ref"], p.a / 0.5, places=15)
        self.assertAlmostEqual(row["sigma_method_amplitude_over_A_ref"],
                               abs(row["amplitude_analytic_over_A_ref"] - row["amplitude_over_A_ref"]), places=15)

    def test_leakage_limited_stretches_reported_not_hidden(self):    # R3 new issue: effective threshold recorded
        s = np.sin(0.05 * T)
        clean = stored(levels(packet(250.0, 1e-3), s, eps=1e-12))
        d = pulses.analyse(clean, CARRIER, 120.0, t_from=150.0).as_dict(1.0, 2.0)
        self.assertEqual(d["search_state"], pulses.SEARCH_COMPLETE)
        self.assertEqual(d["count_per_level"], [1, 1, 1])
        # a non-oscillatory bump: its Hilbert tails make the support test the stricter one around it (a potential
        # limitation, reported with its effective threshold), but its own maximum is supported by |r| and counted
        bump = 1e-4 / (1.0 + ((T - 380.0) / 5.0) ** 2)
        leaky = stored(levels(packet(250.0, 1e-3) + bump, s, eps=1e-12))
        d = pulses.analyse(leaky, CARRIER, 120.0, t_from=150.0).as_dict(1.0, 2.0)
        self.assertEqual(d["search_state"], pulses.SEARCH_COMPLETE)   # the floor's basis: found packets stand
        spans, thr = d["leakage_limited_spans"][2], d["leakage_limited_threshold_over_A_ref"][2]
        self.assertEqual(len(spans), len(thr))
        self.assertTrue(any(a <= 380.0 + 3 * CARRIER and b >= 380.0 - 3 * CARRIER for a, b in spans))
        self.assertTrue(all(x > 0 for x in thr))
        self.assertEqual(d["n_rejected_hilbert_leakage"], [0, 0, 0])   # nothing rejected: not a realized limitation
        self.assertEqual(d["sensitivity_state"], pulses.FLOOR_LIMITED)
        self.assertEqual(d["count_per_level"], [2, 2, 2])
        # a weak carrier packet 25 M after a strong narrow spike: the spike's local Hilbert leakage exceeds twice
        # |r| there, so the support test rejects the packet's crest maximum: a realized limitation, recorded
        lost = stored(levels(packet(250.0, 1e-3) + spike(360.0) + packet(385.0, 1e-6, width=4.0), s, eps=1e-12))
        d = pulses.analyse(lost, CARRIER, 120.0, t_from=150.0).as_dict(1.0, 2.0)
        self.assertEqual(d["sensitivity_state"], pulses.LEAKAGE_LIMITED)
        self.assertEqual(d["n_rejected_hilbert_leakage"], [1, 1, 1])
        spans = d["leakage_limited_spans"][2]
        self.assertTrue(any(a <= 385.0 <= b for a, b in spans))

    def test_coarse_level_against_its_own_floor(self):               # R4 #13: not the fine level's floor
        s = np.sin(0.05 * T - 0.05 * 400.0)                           # small near 400 M: a low fine floor there
        res = levels(packet(250.0, 1e-3), s, eps=1e-6)
        res[0] = res[0] + packet(400.0, 1e-6)                         # a coarse-only feature
        e = stored(res)
        lf = evidence.local_floor(e, "res", WIDTH, window=(150.0, 505.0), partial=True)
        k = int(400 / DT)
        self.assertGreater(1e-6, rules.PULSE_MIN_ABOVE_FLOOR * lf.total[k])   # the fine floor alone would accept it
        d = pulses.analyse(e, CARRIER, 120.0, t_from=150.0).as_dict(1.0, 2.0)
        self.assertEqual(d["count_per_level"], [1, 1, 1])


# ------------------------------------------------------------------ measures
class Measures(unittest.TestCase):
    def test_onset_below_floor_has_no_value(self):                   # R4 #23
        s = np.cos(0.05 * T)
        e = stored(levels(packet(200.0, 0.5), s, eps=1e-5))
        on = measures.onset(e)["measured"]
        lo = on["1e-06"]
        self.assertEqual(lo["floor_test"], "BELOW_FLOOR")
        self.assertIsNone(lo["value"])
        self.assertIsNotNone(lo["value_measured"])
        hi = on["0.001"]
        self.assertEqual(hi["floor_test"], "ABOVE_FLOOR")
        self.assertIsNotNone(hi["value"])

    def test_missing_control_term_is_never_zero(self):               # R5 #15, R4 #9
        g = lambda e, b, r: float(np.max(np.abs(r[(T >= 190) & (T <= 500)])))
        d = measures.per_level(converged_entry(ctl="NONE"), g=g, uses=("res",))
        self.assertEqual((d["controls_state"], d["sigma_controls"]), (evidence.NOT_ASSESSED, None))
        self.assertEqual(d["basis"], evidence.REFINEMENT_ONLY)
        self.assertIn("controls", d["missing"])
        self.assertEqual(d["sigma_total"], evidence.combine(d["sigma_num"], d["sigma_interp"]))
        bump = 1e-7 * np.exp(-((T - 330.0) / 5.0) ** 2)
        e = converged_entry()
        e.controls_override = controls("ECO_ONLY", diff=bump)
        d = measures.per_level(e, g=g, uses=("res",))
        self.assertEqual((d["controls_state"], d["sigma_controls"]), (evidence.NOT_ASSESSED, None))
        self.assertGreater(d["sigma_controls_partial"], 0.0)          # the known part, kept as a lower value
        e = converged_entry()
        e.controls_override = controls("BOTH", diff=np.where(T > 400, np.nan, bump))
        d = measures.per_level(e, g=g, uses=("res",), span=(190.0, 500.0))
        self.assertEqual((d["controls_state"], d["sigma_controls"]), (measures.LOST_IN_CONTROL, None))

    def test_qh_stage_controls_act_on_the_stage_only(self):         # R4 #9 / R1: QH A_ref sensitivity assessable
        s = np.sin(0.05 * T)
        e = stored(levels(packet(250.0, 1e-3), s, eps=1e-12), bh=levels(packet(140.0), s, eps=1e-12, ratio=16.0))
        a_ref = lambda e_, b, r: measures.a_ref(T, b)
        peak = lambda e_, b, r: float(np.max(np.abs(r[(T >= 190) & (T <= 500)]))) / measures.a_ref(T, b)
        self.assertEqual(measures.per_level(e, g=a_ref, uses=("bh",))["controls_state"], evidence.NOT_ASSESSED)
        stage = ControlWave("BH_X", "bh", 0.0, "BH_fine", "v", "f", 1e-6 * np.exp(-((T - 140.0) / 4.0) ** 2))
        cs = controls("CORRECTION", diff=1e-9 * np.cos(0.4 * T))
        e.controls_override = ControlSet("ASSESSED", "synthetic", cs.waves, member_waves=[stage])
        e._numerics_cache = {"interp_signed": {"res": Z, "eco": Z, "bh": Z}}
        self.assertEqual(len(numerics.get_controls(e).acting_on("res")[0]), 1)   # the residual: correction only
        ref = measures.per_level(e, g=a_ref, uses=("bh",))
        self.assertEqual(ref["controls_state"], evidence.ASSESSED)
        self.assertAlmostEqual(ref["sigma_controls"], 1e-6, delta=1e-8)
        pk = measures.per_level(e, g=peak, uses=("res", "bh"))
        self.assertEqual((pk["controls_state"], pk["basis"]), (evidence.ASSESSED, evidence.COMPLETE))
        eco, bh, res = measures._perturbed(e, stage, 2)
        np.testing.assert_array_equal(res, e.res[2])                  # the stored correction does not move
        np.testing.assert_allclose(eco - e.eco[2], stage.diff, rtol=0, atol=1e-15)   # the record stage + c. does


# ------------------------------------------------------------------ delays
class Delays(unittest.TestCase):
    def test_tau_corr_levels(self):                                  # R4 #24: level spread, never a silent zero
        bh = np.where(T >= 150, np.exp(-0.089 * (T - 150)) * np.cos(0.3737 * (T - 150)), 0.0) * \
            (1 - np.exp(-np.maximum(T - 150, 0) ** 2 / 20.0))
        r = [0.5 * delays.fourier_shift(T, bh, 30.0 + d) for d in (4e-3, 1e-3, 2.5e-4)]
        one = delays.tau_corr(T, r[2], bh)
        self.assertEqual(one["tau_corr_levels"]["state"], UNQ)
        self.assertIsNone(one["sigma_num"])
        three = delays.tau_corr(T, r, [bh] * 3, p_decl=2.0)
        self.assertAlmostEqual(three["tau_corr_at_omega_c"], 30.00025, places=3)
        self.assertIn(three["tau_corr_levels"]["state"], (CONV, NA_))
        self.assertGreater(three["sigma_num"], 0.0)

    def test_xcorr_edge_is_no_delay(self):                           # R4 #24: no edge lag reported as a delay
        c1 = 1e-3 * np.exp(-((T - 200.0) / 8.0) ** 2)                 # unimodal correlation (no carrier alias)
        q = dict(params={"EplM": 1e8}, declared_order={"residual": 2.0}, residual_source="STORED_CORRECTION")
        e1 = SimpleNamespace(t=T, res=[c1] * 3, **q)
        pred = 8.0 * math.log(100.0)
        e2 = SimpleNamespace(t=T, res=[delays.fourier_shift(T, c1, pred + 20.0)] * 3, **{**q, "params": {"EplM": 1e10}})
        out = delays.qh_hierarchy_shift(e1, e2, 200.0 + pred + 20.0)
        self.assertIsNone(out["delay_measured_xcorr"])
        self.assertEqual(out["delay_xcorr_state"], "MAX_ON_SEARCH_EDGE")
        self.assertIsNone(out["delay_measured_xcorr_sigma_num"])
        self.assertIsNone(out["delay_terms"]["sum_non_refinement"])     # no delay: no term is a number either
        e3 = SimpleNamespace(t=T, res=[delays.fourier_shift(T, c1, pred + d) for d in (0.04, 0.01, 0.0025)],
                             **{**q, "params": {"EplM": 1e10}})
        ok = delays.qh_hierarchy_shift(e1, e3, 200.0 + pred)
        self.assertAlmostEqual(ok["delay_measured_xcorr"], pred, delta=0.02)
        # bare records: no control set and no native samples, so neither term is known (never zero)
        self.assertEqual(ok["delay_terms"]["controls_state"], evidence.NOT_ASSESSED)
        self.assertEqual(ok["delay_terms"]["interp_state"], evidence.NOT_ASSESSED)
        self.assertEqual(set(ok["delay_terms"]["missing"]), {"controls", "interpolation"})
        self.assertIsNone(ok["mismatch_terms"]["sum_non_refinement"])

    def test_hierarchy_terms_controls_interpolation_and_method(self):   # closure: delays carry controls in M
        """The free delay and the shape mismatch get a controls term from each record's own control waveforms (one
        record at a time, summed: no correlation between the two runs credited), an interpolation term and a method
        term (re-audit I2-F2: the largest of a dense scan of enlarged windows, a log-parabolic peak, two other
        estimators and the estimator's own error on an exact copy; spline shift).  A control that is not finite where
        it is read, or a record without controls, leaves the term unknown, never zero; a truncated window is only
        reported."""
        pred = 8.0 * math.log(100.0)
        c1 = 1e-3 * np.exp(-((T - 300.0) / 16.0) ** 2) * np.cos(0.35 * (T - 300.0))
        c2 = delays.fourier_shift(T, c1, pred)
        bump = 1e-9 * np.exp(-((T - 300.0 - pred) / 16.0) ** 2) * np.sin(0.35 * (T - 300.0 - pred))   # a phase error

        def rec(c, eplm, diff, interp=Z):
            e = SimpleNamespace(t=T, res=[c] * 3, params={"EplM": eplm}, declared_order={"residual": 4.0},
                                residual_source="STORED_CORRECTION", controls_override=controls("CORRECTION", diff=diff))
            e._numerics_cache = {"interp_signed": {"res": interp, "eco": None, "bh": None}}
            return e
        e1, e2 = rec(c1, 1e8, Z), rec(c2, 1e10, bump)
        out = delays.qh_hierarchy_shift(e1, e2, 300.0 + pred)
        d, m = out["delay_terms"], out["mismatch_terms"]
        self.assertAlmostEqual(out["delay_measured_xcorr"], pred, delta=1e-4)
        self.assertEqual((d["controls_state"], m["controls_state"]), (evidence.ASSESSED, evidence.ASSESSED))
        self.assertEqual(set(d["per_control"]), {"E1:cc", "E2:cc"})
        self.assertEqual(d["per_control"]["E1:cc"], 0.0)                 # E1's control is zero
        self.assertGreater(d["per_control"]["E2:cc"], 0.0)               # E2's moves the delay
        self.assertAlmostEqual(d["controls"], sum(d["per_control"].values()), delta=1e-15)
        self.assertEqual((d["interpolation"], d["interp_state"]), (0.0, evidence.ASSESSED))
        scan_key = "window scan +-60..100 M (step 0.25 M), largest change"
        copy_key = "exact-copy error (E1 shifted by the predicted delay)"
        self.assertEqual(set(d["method_variants"]), {"log-parabolic peak", "normalized cross-correlation",
                                                     "least-squares phase-factor fit", scan_key, copy_key})
        self.assertEqual(d["method"], max(d["method_variants"].values()))
        scan = d["method_window_scan"]
        self.assertEqual((scan["half_widths_M"], scan["n_windows"], scan["n_undefined"]),
                         (list(rules.QH_SHIFT_WINDOW_SCAN), 161, 0))
        self.assertEqual(scan["largest_change_M"], d["method_variants"][scan_key])
        self.assertTrue(60.0 <= scan["at_half_width_M"] <= 100.0)
        # E2 is E1 shifted by the predicted delay: the exact-copy term is then the estimator's error on this very pair
        self.assertAlmostEqual(d["method_variants"][copy_key], abs(out["delay_measured_xcorr"] - pred), delta=1e-12)
        self.assertAlmostEqual(d["sum_non_refinement"], d["controls"] + d["interpolation"] + d["method"], delta=1e-15)
        self.assertEqual(d["missing"], [])
        self.assertIn("change_M", d["truncated_window_change_descriptive"])  # reported, not a term
        self.assertEqual(set(m["method_variants"]), {"cubic-spline shift"})
        self.assertIn("+-100 M", m["window_variants_descriptive"])
        # a control waveform with NaN inside the window E2 is read in: the control term is lost, not partial
        bad = rec(c2, 1e10, np.where(np.abs(T - 300.0 - pred) < 5.0, np.nan, bump))
        lost = delays.qh_hierarchy_shift(e1, bad, 300.0 + pred)["delay_terms"]
        self.assertEqual((lost["controls_state"], lost["controls"]), ("LOST_IN_CONTROL", None))
        self.assertIn("E2:cc", lost["controls_lost"])
        self.assertIsNone(lost["sum_non_refinement"])
        self.assertIn("controls", lost["missing"])
        # one record without controls: not assessed (the other record's part is not a partial sum)
        none = rec(c2, 1e10, None)
        none.controls_override = controls("NONE")
        nd = delays.qh_hierarchy_shift(e1, none, 300.0 + pred)["delay_terms"]
        self.assertEqual((nd["controls_state"], nd["controls"]), (evidence.NOT_ASSESSED, None))
        # E1 is shifted over the whole record: its interpolation estimate must be finite everywhere
        hole = rec(c1, 1e8, Z, interp=np.where(T > 510.0, np.nan, 0.0))
        ni = delays.qh_hierarchy_shift(hole, e2, 300.0 + pred)["delay_terms"]
        self.assertEqual((ni["interp_state"], ni["interpolation"]), (evidence.NOT_ASSESSED, None))

    def test_delay_estimator_variants(self):                         # re-audit I2-F2
        """The least-squares phase-factor fit recovers an exact shift far below the cross-correlation's own error; it
        needs a finite start and returns None when its minimum lies on the edge of its +-0.5 M bracket (no
        measurement, so the method term becomes unknown, never zero); the normalized cross-correlation is a variant of
        the same estimator; a variant that is undefined makes the whole method term unknown."""
        c1 = 1e-3 * np.exp(-((T - 300.0) / 16.0) ** 2) * np.cos(0.35 * (T - 300.0))
        shift = 8.0 * math.log(100.0)
        c2 = delays.fourier_shift(T, c1, shift)
        m = np.abs(T - 300.0 - shift) <= 60.0
        self.assertAlmostEqual(delays._lsq_delay(T, c1, c2, m, shift + 0.2), shift, delta=1e-6)
        self.assertIsNone(delays._lsq_delay(T, c1, c2, m, None))
        self.assertIsNone(delays._lsq_delay(T, c1, c2, m, float("nan")))
        self.assertIsNone(delays._lsq_delay(T, c1, c2, m, shift + 0.8))      # the minimum is outside the bracket
        self.assertAlmostEqual(delays._xcorr_delay(T, c1, c2, m, shift, normalized=True), shift, delta=1e-3)
        e = lambda c, eplm: SimpleNamespace(t=T, res=[c] * 3, params={"EplM": eplm}, declared_order={"residual": 4.0},
                                            residual_source="STORED_CORRECTION", controls_override=controls("CORRECTION"),
                                            _numerics_cache={"interp_signed": {"res": Z, "eco": None, "bh": None}})
        with mock.patch.object(delays, "_lsq_delay", return_value=None):
            d = delays.qh_hierarchy_shift(e(c1, 1e8), e(c2, 1e10), 300.0 + shift)["delay_terms"]
        self.assertIsNone(d["method_variants"]["least-squares phase-factor fit"])
        self.assertIsNone(d["method"])
        self.assertIsNone(d["sum_non_refinement"])

    def test_loop_modulus_at_0375_is_direct(self):                   # R6 #9: evaluated there, not interpolated
        def stub(w, EplM, Rb0=None):
            w = np.asarray(w, float)
            L = (0.5 + 0.1 * np.sin(7.0 * w)) * np.exp(40j * w)
            return {"omega": w, "L": L, "absL": np.abs(L), "tau_loop": np.full(w.shape, 40.0)}
        e = SimpleNamespace(t=T, res=[packet(200.0, 1e-3)] * 3, params={"EplM": 1e8})
        with mock.patch.object(delays.qhmod, "loop", side_effect=stub) as m:
            d = delays.qh_loop_consistency(e, 200.0, 100.0)
        self.assertEqual(d["absL_at_0.375"], 0.5 + 0.1 * math.sin(7.0 * 0.375))
        self.assertTrue(any(np.array_equal(np.asarray(c.args[0]), [0.375]) for c in m.call_args_list))


# ------------------------------------------------------------------ the residual's own term in the pointwise floor (r1)
def own_dominated(packet_amp=0.0):
    """The review's r1 entry: both members CONVERGED at their declared order 4 (ECO level ratio 16; BH ratio 21.1,
    amplitude 0.9), so the residual's own ladder has observed order 2.16 (NON_ASYMPTOTIC) and a level spread about
    10x the member estimates; a 1e-10 line at omega 0.6 from 190 M and an optional packet at 330 M (carrier 0.6)."""
    a, s = 1e-6, np.sin(0.05 * T)
    late = 1e-10 * np.where(T >= 190, np.cos(0.6 * (T - 190)), 0.0) + packet(330.0, packet_amp, w=0.6)
    eco = [packet(150.0) + late + a * 16.0 ** (-k) * s for k in range(3)]
    bh = [packet(150.0) + 0.9 * a * 21.1 ** (-k) * s for k in range(3)]
    return entry(eco, bh, orders=(4.0, 4.0, 4.0))


class OwnTerm(unittest.TestCase):
    def test_pointwise_floor_is_never_below_the_own_spread(self):    # r1: the member sum alone was 10x lower
        e = own_dominated()
        ev = evidence.window_evidence(e, "L")
        self.assertEqual((ev.state, ev.refinement_state), (evidence.COMPLETE, NA_))
        self.assertGreater(ev.e_residual_own, 5 * ev.e_members)
        waves, code, seg, segs, own = evidence._pointwise(e, "res")
        m = (T >= 190) & (T <= 500)
        lf = evidence.local_floor(e, "res", 1, window="L")
        self.assertEqual(lf.state, evidence.COMPLETE)
        self.assertEqual(lf.states["refinement_own"], NA_)
        self.assertTrue(np.all(lf.total[m] >= np.abs(own["wave"][m])))
        self.assertGreater(np.median(lf.total[m] / (np.abs(waves["eco"]) + np.abs(waves["bh"]))[m]), 5.0)
        rms = float(np.sqrt(np.mean(lf.terms["refinement"][m] ** 2)))
        self.assertGreaterEqual(rms, ev.e_residual_own * (1 - 1e-12))   # the window and pointwise floors agree

    def test_line_inside_the_own_spread_is_not_above_the_floor(self):   # r1: above_floor True at 3.2e3 x
        e = own_dominated()
        err = evidence.error_waveforms(e, "res")
        res = spectral.analyse_window(T, e.res, 190.0, 500.0, err=err)
        self.assertEqual(res.floor_state, evidence.COMPLETE)
        pk = [p for p in res.peaks if abs(p.omega - 0.6) < 0.02]
        self.assertEqual(len(pk), 1)
        self.assertIs(pk[0].above_floor, False)
        _, P_own = spectral.window_power(T, err.over(190.0, 500.0)[1]["refinement_own"][0], 190.0, 500.0, res.taper)
        self.assertTrue(np.all(res.P_floor >= P_own * (1 - 1e-12)))     # the floor spectrum covers the own term

    def test_packet_inside_the_own_spread_is_not_accepted(self):        # r1: a fine pulse in a COMPLETED search
        e = own_dominated(packet_amp=3e-7)
        d = pulses.analyse(e, 2 * math.pi / 0.6, 120.0, t_from=190.0).as_dict(1.0, 4.0)
        self.assertEqual(d["count_per_level"], [0, 0, 0])
        self.assertEqual(d["search_state"], pulses.SEARCH_COMPLETE)     # a completed search that found nothing
        self.assertIs(evidence.window_evidence(e, "L2").resolved_gated, False)   # as the window evidence says

    def test_unknown_own_term_is_never_the_member_sum(self):            # own ladder p_obs 0.5 on L2 only
        s = np.sin(0.05 * T)
        eco = levels(0.3 * packet(170.0) + 0.05 * packet(330.0) + 1e-3 * packet(400.0), s)
        bh = levels(packet(150.0), np.cos(0.07 * T))
        g = [np.where(T >= 300, h ** 0.5, h ** 2) for h in (1.0, 0.5, 0.25)]   # order 2 before 300 M, 0.5 after
        res = [a - b + 1e-6 * gk * np.cos(0.11 * T) for a, b, gk in zip(eco, bh, g)]
        e = entry(eco, bh, res=res)
        err = evidence.error_waveforms(e, "res")
        early, late = err.over(190.0, 299.9), err.over(300.0, 500.0)
        self.assertEqual(early[0], evidence.COMPLETE)
        self.assertEqual((late[0], late[2]["refinement_own"]), (UNQ, UNQ))
        self.assertGreater(late[2]["own_undefined_samples"], 0)
        part = evidence.floor_of(late, WIDTH, partial=True)
        self.assertTrue(np.all(np.isnan(part.total[(T >= 300.0 + CARRIER) & (T <= 500.0)])))   # was the member sum
        self.assertIsNone(evidence.floor_of(late, WIDTH).total)
        d = pulses.analyse(e, CARRIER, 120.0, t_from=300.0).as_dict(1.0, 2.0)
        self.assertEqual(d["search_state"], pulses.FLOOR_UNKNOWN)
        self.assertFalse(any(abs(p["t"] - 400.0) < 5.0 for p in d["pulses"]))

    def test_member_bound_only_where_the_own_levels_agree(self):        # labelled, and the member sum, never NaN
        eco, bh = levels(0.3 * packet(250.0), np.sin(0.05 * T)), levels(packet(150.0), np.cos(0.07 * T))
        r = eco[2] - bh[2]
        quiet = (T >= 400) & (T <= 450)
        for name, res, (lo, hi) in (("everywhere", [r, r, r], (190.0, 500.0)),       # the window rule's case
                                    ("locally", [r + 1e-6 * 4.0 ** -k * np.cos(0.11 * T) * ~quiet for k in range(3)],
                                     (410.0, 440.0))):                             # a quantified segment ladder
            with self.subTest(name):
                e = entry(eco, bh, res=res)
                lf = evidence.local_floor(e, "res", WIDTH, window=(lo, hi))
                self.assertEqual(lf.state, evidence.COMPLETE)
                self.assertEqual(lf.states["refinement_own"], evidence.MEMBER_BOUND_ONLY)
                self.assertEqual(lf.states["own_member_bound_samples"], int(np.sum((T >= lo) & (T <= hi))))
                waves = evidence._pointwise(e, "res")[0]
                m = (T >= lo + CARRIER / 2) & (T <= hi - CARRIER / 2)
                np.testing.assert_array_equal(lf.terms["refinement"][m],
                                              evidence._crest(np.abs(waves["eco"]) + np.abs(waves["bh"]), WIDTH)[m])
        ev = evidence.window_evidence(entry(eco, bh, res=[r, r, r]), "L")
        self.assertEqual(ev.detail.get("refinement_basis"), evidence.MEMBER_BOUND_ONLY)   # the window says the same

    def test_no_own_term_where_the_signal_is_its_own_ladder(self):      # QH correction, member totals
        s = np.sin(0.05 * T)
        self.assertIsNone(evidence._pointwise(stored(levels(packet(250.0, 1e-3), s)), "res")[4])
        e = converged_entry()
        self.assertIsNone(evidence._pointwise(e, "eco")[4])
        self.assertNotIn("refinement_own", evidence.error_waveforms(e, "bh", "L")[1])

    def test_floor_spectrum_composes_like_the_window(self):            # max(member sum, own), not the member sum
        m1, m2 = 1e-9 * np.cos(0.3 * T), 2e-9 * np.cos(0.31 * T)
        own = 1e-8 * np.cos(0.7 * T)
        Pf, st, _ = spectral.floor_spectrum(T, ("COMPLETE", {"refinement": [m1, m2], "refinement_own": [own]}, {}),
                                            190.0, 500.0, "tukey0.25")
        amp = lambda y: np.sqrt(spectral.window_power(T, y, 190.0, 500.0, "tukey0.25")[1])
        np.testing.assert_allclose(np.sqrt(Pf), np.maximum(amp(m1) + amp(m2), amp(own)), rtol=1e-12, atol=0.0)
        Pm = spectral.floor_spectrum(T, ("COMPLETE", {"refinement": [m1, m2]}, {}), 190.0, 500.0, "tukey0.25")[0]
        k = np.argmin(np.abs(spectral.window_power(T, own, 190.0, 500.0, "tukey0.25")[0] - 0.7))
        self.assertGreater(Pf[k], 100 * Pm[k])                          # the member sum alone is far below there


# ------------------------------------------------------------------ the re-run control block must reproduce the export (r2)
LV = ("coarse", "medium", "fine")
EXP = {"source_global_rstar": 55.0, "observer_global_rstar": 95.0, "sigma": 4.0}
SEQ = {"GS": ["GS_coarse", "GS_medium", "GS_fine"], "BHGS": ["BHGS_coarse", "BHGS_medium", "BHGS_fine"],
       "BH": ["BH_coarse", "BH_medium", "BH_fine"], "QH": ["QH_coarse", "QH_medium", "QH_fine"]}


def block(tmp) -> Path:
    """A re-run block root with a plan.json in the library's layout (records are served by a mocked _payload)."""
    ctl = lambda fld, base, var: {"field": fld, "base": base, "variant": var, "factor": "synthetic"}
    plan = {"experiment": EXP, "jobs": {}, "sequences": {k: {"labels": v} for k, v in SEQ.items()},
            "points": {"GS": {"params": {"compactness": 0.44}, "sequence": "GS",
                              "controls": ["GS_HALF_TIMESTEP", "BHGS_HALF_TIMESTEP"]},
                       "QH": {"params": {"EplM": 1e8}, "sequence": "QH", "controls": ["QH_GRID2", "QH_GRID2_CORRECTION"]}},
            "controls": {"GS_HALF_TIMESTEP": ctl("psi", "GS_fine", "GS_HALF_TIMESTEP"),
                         "BHGS_HALF_TIMESTEP": ctl("psi", "BHGS_fine", "BHGS_HALF_TIMESTEP"),
                         "QH_GRID2": ctl("psi", "QH_medium", "QH_GRID2"),
                         "QH_GRID2_CORRECTION": ctl("correction", "QH_medium", "QH_GRID2")}}
    # every job of a library plan has an identity (its archive is records/<identity>.h5, recorded with each control)
    plan["jobs"] = {lab: {"identity": f"id-{lab}"} for lab in [x for v in SEQ.values() for x in v] + list(plan["controls"])}
    root = Path(tmp) / "E0-BX"
    root.mkdir()
    (root / "plan.json").write_text(json.dumps(plan))
    return root


def gs_block_entry():
    e = converged_entry(library={})
    e.params, e.experiment, e.bh_reference = {"compactness": 0.44}, dict(EXP), {"library_reference": "BHGS"}
    e.native = {f"{r}_{lv}": {"t": T.copy(), "psi": y[k].copy()} for r, y in (("eco", e.eco), ("bh", e.bh))
                for k, lv in enumerate(LV)}
    rec = {lab: {"t": T.copy(), "psi": e.native[f"{r}_{lv}"]["psi"].copy()}
           for r, seq in (("eco", "GS"), ("bh", "BHGS")) for lab, lv in zip(SEQ[seq], LV)}
    rec["GS_HALF_TIMESTEP"] = {"t": T, "psi": e.eco[2] + 1e-9 * np.sin(0.3 * T)}
    rec["BHGS_HALF_TIMESTEP"] = {"t": T, "psi": e.bh[2] - 1e-9 * np.cos(0.2 * T)}
    return e, rec


def qh_block_entry():
    s = np.sin(0.05 * T)
    e = stored(levels(packet(250.0, 1e-3), s), bh=levels(packet(140.0), s, ratio=16.0))
    e.model, e.params, e.experiment, e.bh_reference = "QH", {"EplM": 1e8}, dict(EXP), {"library_reference": "INTERNAL"}
    e.native = {f"{r}_{lv}": {"t": T.copy(), "psi": y[k].copy()}
                for r, y in (("eco", e.eco), ("bh", e.bh), ("correction", e.res)) for k, lv in enumerate(LV)}
    rec = {lab: {"t": T.copy(), "psi": e.eco[k].copy(), "result": {"response": {"correction": e.res[k].copy()}}}
           for k, lab in enumerate(SEQ["QH"])}
    rec.update({lab: {"t": T.copy(), "psi": e.bh[k].copy()} for k, lab in enumerate(SEQ["BH"])})
    d = 1e-9 * np.sin(0.3 * T)
    rec["QH_GRID2"] = {"t": T, "psi": e.eco[1] + d, "result": {"response": {"correction": e.res[1] + d}}}
    return e, rec


def load(e, rec, root):
    def payload(off, root_, plan, label):
        if label not in rec:
            raise FileNotFoundError(f"no record for {label}")
        return rec[label], "sha-" + label
    with mock.patch.object(numerics, "_payload", side_effect=payload), mock.patch.object(numerics, "_lib"):
        return numerics.load_controls(e, root)


class RefinementTermLabel(unittest.TestCase):
    """re-audit I2-F1: on a NON_ASYMPTOTIC segment a pointwise floor's refinement term is the larger level difference,
    a descriptive level spread and not a guaranteed bound; the window's states now say which it is (ESTIMATE on a
    CONVERGED window, DESCRIPTIVE_SPREAD on a NON_ASYMPTOTIC one, None when unknown), and every record that keeps a
    floor's states (pulses, spectral lines, ringing window_end) carries the label."""

    def test_each_kind_of_refinement_term_is_named(self):
        lf = evidence.local_floor(own_dominated(), "res", 1, window="L")           # own ladder p_obs 2.16 vs 4
        self.assertEqual((lf.states["refinement"], lf.states["refinement_term"]), (NA_, "DESCRIPTIVE_SPREAD"))
        lf = evidence.local_floor(converged_entry(), "res", 1, window="L")
        self.assertEqual((lf.states["refinement"], lf.states["refinement_term"]), (CONV, "ESTIMATE"))
        x = packet(150.0)
        lf = evidence.local_floor(entry([x] * 3, [x] * 3), "res", 1, window="L", partial=True)   # identical levels
        self.assertEqual(lf.states["refinement"], UNQ)
        self.assertIsNone(lf.states["refinement_term"])                               # unknown, never an estimate

    def test_the_pulse_search_records_the_label(self):
        e = own_dominated(packet_amp=1e-4)
        pa = pulses.analyse(e, CARRIER, None, t_from=190.0)
        self.assertEqual(pa.detail["floor_terms"]["refinement_term"], "DESCRIPTIVE_SPREAD")


class StaleControls(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = block(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def test_reproducing_block_is_assessed_and_every_comparison_recorded(self):
        e, rec = gs_block_entry()
        for lab in SEQ["GS"] + SEQ["BHGS"]:
            rec[lab]["psi"] = rec[lab]["psi"] * (1 + 1e-14)             # cross-platform roundoff: no false alarm
        cs = load(e, rec, self.root)
        self.assertEqual(cs.state, evidence.ASSESSED, cs.reason)
        self.assertEqual(set(cs.reproduction), {f"{r}_{lv}" for r in ("eco", "bh") for lv in LV})
        self.assertTrue(all(0 < v <= rules.CONTROLS_REPRODUCTION_REL for v in cs.reproduction.values()))
        self.assertEqual((cs.reproduction_failures, cs.reproduction_tolerance), ({}, rules.CONTROLS_REPRODUCTION_REL))

    def test_stale_or_mismatched_block_is_not_assessed(self):           # r2: every one of these used to be ASSESSED
        def scale(seq, f):
            return lambda rec, e: [rec[lab].update(psi=rec[lab]["psi"] * f) for lab in SEQ[seq]]
        cases = {
            "eco x1.01": (scale("GS", 1.01), {"eco_coarse", "eco_medium", "eco_fine"}, "max relative difference"),
            "BH reference x(1+1e-9)": (scale("BHGS", 1 + 1e-9), {"bh_coarse", "bh_medium", "bh_fine"},
                                       "max relative difference"),       # the BH sequence was never compared
            "shape": (lambda rec, e: rec["GS_medium"].update(t=T[:-1], psi=rec["GS_medium"]["psi"][:-1]),
                      {"eco_medium"}, "shape"),                           # was skipped silently
            "time grid": (lambda rec, e: rec["BHGS_coarse"].update(t=T + 0.05), {"bh_coarse"}, "time grid"),
            "non-finite": (lambda rec, e: rec["GS_coarse"]["psi"].__setitem__(100, np.nan), {"eco_coarse"},
                           "max relative difference"),
            "no export": (lambda rec, e: e.native.pop("bh_medium"), {"bh_medium"}, "no exported native array"),
            "not run": (lambda rec, e: rec.pop("BHGS_coarse"), {"bh_coarse"}, "not run"),
        }
        for name, (mutate, keys, why) in cases.items():
            with self.subTest(name):
                e, rec = gs_block_entry()
                mutate(rec, e)
                cs = load(e, rec, self.root)
                self.assertEqual(cs.state, evidence.NOT_ASSESSED)
                self.assertEqual(set(cs.reproduction_failures), keys)
                self.assertTrue(all(why in v for v in cs.reproduction_failures.values()), cs.reproduction_failures)
                self.assertIn("does not reproduce the exported entry", cs.reason)
                self.assertTrue(cs.waves)                                  # kept for inspection, acting on nothing
                self.assertEqual(cs.acting_on("res"), ([], cs.reason))
                if name in ("shape", "time grid", "no export", "not run"):
                    self.assertTrue(all(cs.reproduction[k] is None for k in keys))

    def test_stale_block_leaves_the_control_term_unassessed(self):     # its waves never reach a floor or a measure
        e, rec = gs_block_entry()
        for lab in SEQ["GS"]:
            rec[lab]["psi"] = rec[lab]["psi"] * 1.01
        e.controls_override, e._numerics_cache = load(e, rec, self.root), {"interp_signed": {"res": Z, "eco": Z, "bh": Z}}
        ev = evidence.window_evidence(e, "L")
        self.assertEqual((ev.controls_state, ev.e_controls, ev.state), (evidence.NOT_ASSESSED, None,
                                                                         evidence.REFINEMENT_ONLY))
        self.assertIn("controls", ev.missing_terms)
        self.assertEqual(evidence.error_waveforms(e, "res", "L")[2]["controls"], evidence.NOT_ASSESSED)
        d = measures.per_level(e, g=lambda a, b, r: float(np.max(np.abs(r[(T >= 190) & (T <= 500)]))), uses=("res",))
        self.assertEqual((d["controls_state"], d["sigma_controls"]), (evidence.NOT_ASSESSED, None))

    def test_qh_correction_is_compared(self):                          # the QH observable is the stored correction
        e, rec = qh_block_entry()
        cs = load(e, rec, self.root)
        self.assertEqual(cs.state, evidence.ASSESSED, cs.reason)
        self.assertEqual(set(cs.reproduction), {f"{r}_{lv}" for r in ("eco", "correction", "bh") for lv in LV})
        e, rec = qh_block_entry()
        c = rec["QH_fine"]["result"]["response"]["correction"]
        rec["QH_fine"]["result"]["response"]["correction"] = c * (1 + 1e-6)   # the record psi still reproduces
        cs = load(e, rec, self.root)
        self.assertEqual((cs.state, set(cs.reproduction_failures)), (evidence.NOT_ASSESSED, {"correction_fine"}))

    @unittest.skipUnless((paths.EXTRA_RUNS / "E0-B0" / "plan.json").exists() and paths.ENTRIES_DIR.exists(),
                         "the re-run block E0-B0 (signatures/runs, not tracked) or the library entries are absent")
    def test_real_block(self):                                        # r2 on gs-compactness-0.44-E0 (read-only)
        from eco_signatures import adapter
        eid = "gs-compactness-0.44-E0"
        e = adapter.load_library(run_library_audit=False, only=[eid]).entries[eid]
        cs = numerics.load_controls(e)
        self.assertEqual(cs.state, evidence.ASSESSED, cs.reason)
        self.assertEqual(set(cs.reproduction), {f"{r}_{lv}" for r in ("eco", "bh") for lv in LV})
        self.assertLessEqual(max(cs.reproduction.values()), rules.CONTROLS_REPRODUCTION_REL)
        orig = numerics._payload

        def stale(off, root, plan, label):                             # the BH reference re-run differs by 1e-9
            p, h = orig(off, root, plan, label)
            return ({**p, "psi": np.asarray(p["psi"]) * (1 + 1e-9)} if label in SEQ["BHGS"] else p), h
        with mock.patch.object(numerics, "_payload", side_effect=stale):
            cs = numerics.load_controls(e)
        self.assertEqual((cs.state, set(cs.reproduction_failures)),
                         (evidence.NOT_ASSESSED, {"bh_coarse", "bh_medium", "bh_fine"}))


# ------------------------------------------------------------------ a zero floor is an unknown floor (r3)
class RealizedSearchLimits(unittest.TestCase):
    """The pulse search is limited only where a limitation is realized: a crest maximum lost at an unknown floor
    (FLOOR_UNKNOWN) or rejected by the support test (LEAKAGE_LIMITED, counted as a possible packet downstream).  A
    stretch of unknown floor without a maximum, or a stretch where the support test would be the stricter one but
    rejected nothing, is reported and decides nothing."""

    def test_unknown_floor_without_a_maximum_is_reported_not_concluded(self):
        tail = 1e-6 * np.exp(-(T - 150.0) / 60.0) * (T >= 150.0)          # monotonic: no crest maximum
        y = tail + packet(330.0, 1e-3)
        mask = ~((T >= 195.0) & (T <= 225.0))                               # levels identical over 30 M > FLOOR_CREST_M
        e = stored(levels(y, np.sin(0.05 * T) * mask, eps=1e-9))
        lf = evidence.local_floor(e, "res", WIDTH, window=(190.0, 505.0), partial=True)
        k = int(round(210.0 / DT))
        self.assertTrue(lf.undefined[k])                                    # the floor there is unknown
        self.assertGreater(lf.states["floor_undefined_samples"], 0)         # and counted on the window
        d = pulses.analyse(e, CARRIER, 120.0, t_from=190.0).as_dict(1.0, 2.0)
        self.assertEqual(d["n_maxima_floor_unknown"], [0, 0, 0])
        self.assertTrue(any(a <= 210.0 <= b for a, b in d["floor_unknown_spans"]))   # reported
        self.assertEqual(d["search_state"], pulses.SEARCH_COMPLETE)          # no candidate was lost
        self.assertEqual(d["count_per_level"], [1, 1, 1])

    def test_a_maximum_at_an_unknown_floor_is_a_lost_candidate(self):
        y = packet(210.0, 1e-4) + packet(330.0, 1e-3)
        mask = ~((T >= 195.0) & (T <= 225.0))
        e = stored(levels(y, np.sin(0.05 * T) * mask, eps=1e-9))
        d = pulses.analyse(e, CARRIER, 120.0, t_from=190.0).as_dict(1.0, 2.0)
        self.assertEqual(d["search_state"], pulses.FLOOR_UNKNOWN)
        self.assertTrue(all(any(abs(x - 210.0) < CARRIER for x in lv) for lv in d["floor_unknown_maxima"]))
        self.assertEqual(d["n_maxima_floor_unknown"], [len(x) for x in d["floor_unknown_maxima"]])

    def test_a_silent_maximum_at_an_unknown_floor_is_not_a_lost_candidate(self):
        y = 1e-30 * packet(210.0) + packet(330.0, 1e-3)                     # at roundoff on every level there
        e = stored([y.copy() for _ in range(3)], bh=[packet(140.0)] * 3)
        e.res = [r + 1e-9 * 4.0 ** (-k) * np.sin(0.05 * T) * ((T < 195.0) | (T > 225.0)) for k, r in enumerate(e.res)]
        d = pulses.analyse(e, CARRIER, 120.0, t_from=190.0).as_dict(1.0, 2.0)
        self.assertEqual(d["n_maxima_floor_unknown"], [0, 0, 0])
        self.assertNotEqual(d["search_state"], pulses.FLOOR_UNKNOWN)

    def test_potential_leakage_without_a_rejection_is_floor_limited(self):
        e = stored(levels(packet(250.0, 1e-3) + packet(420.0, 3e-5), np.sin(0.05 * T), eps=1e-12))
        d = pulses.analyse(e, CARRIER, 120.0, t_from=150.0).as_dict(1.0, 2.0)
        self.assertEqual(d["n_rejected_hilbert_leakage"], [0, 0, 0])
        self.assertEqual(d["rejected_maxima"], [[], [], []])
        self.assertEqual(d["sensitivity_state"], pulses.FLOOR_LIMITED)
        self.assertEqual(d["search_state"], pulses.SEARCH_COMPLETE)
        self.assertEqual(d["count_per_level"], [2, 2, 2])

    def test_a_rejected_maximum_is_a_realized_limitation_counted_downstream(self):
        from eco_signatures import classify
        # a genuine weak carrier packet (1e-6, at 385 M) lost to the leakage of a strong narrow spike 25 M earlier
        e = stored(levels(packet(250.0, 1e-3) + spike(360.0) + packet(385.0, 1e-6, width=4.0), np.sin(0.05 * T),
                          eps=1e-12))
        d = pulses.analyse(e, CARRIER, 120.0, t_from=150.0).as_dict(1.0, 2.0)
        self.assertEqual(d["sensitivity_state"], pulses.LEAKAGE_LIMITED)
        self.assertEqual(d["search_state"], pulses.SEARCH_COMPLETE)       # found packets stand
        self.assertEqual(d["count_per_level"], [2, 2, 2])                  # 250 M and the spike; 385 M not accepted
        self.assertEqual([len(x) for x in d["rejected_maxima"]], d["n_rejected_hilbert_leakage"])
        self.assertTrue(all(any(abs(x - 385.0) < CARRIER for x in lv) for lv in d["rejected_maxima"]))
        pk = classify._Packets(d)
        n, r = d["n_separated"], max(d["n_rejected_hilbert_leakage"])
        self.assertEqual((n, r), (2, 1))
        self.assertIsNone(pk.at_most(n))                                    # the rejected maximum may be a packet
        self.assertIs(pk.at_most(n + r), True)
        self.assertIs(pk.zero, False)


class MeasureSpans(unittest.TestCase):
    """re-audit I5-2: a control or interpolation waveform undefined only at a sample outside every window (the last
    sample of the O120 retarded grid, t = 519.95 M) must not lose the term of a window measure: each measure is
    perturbed only over the range it reads."""

    def test_an_edge_sample_outside_every_window_loses_no_term(self):
        bh = levels(packet(150.0), np.cos(0.07 * T))
        eco = levels(packet(150.0) + 0.05 * packet(330.0), np.sin(0.05 * T))
        e = entry(eco, bh, ctl="BOTH")
        d = np.zeros_like(T)
        d[-1] = np.nan                                                    # t = 520 M: outside F = [100, 500]
        e.controls_override = controls("BOTH", diff=d)
        nan_end = np.zeros_like(T)
        nan_end[-1] = np.nan
        e._numerics_cache = {"interp_signed": {"res": nan_end, "eco": nan_end, "bh": nan_end}}
        out = measures.amplitude_energy(e)
        for k in ("A_ref", "A_res_L", "A_res_PR", "E_res_frac_L", "A_tot_L", "kappa_L", "t_peak_res_L",
                  "late_fraction_eco", "late_fraction_bh"):
            self.assertEqual((out[k]["controls_state"], out[k]["interp_state"]), ("ASSESSED", "ASSESSED"), k)
        # a perturbation undefined inside the span still loses the term (never zero)
        d2 = np.zeros_like(T)
        d2[(T > 300) & (T < 301)] = np.nan
        e.controls_override = controls("BOTH", diff=d2)
        e._numerics_cache = {"interp_signed": {"res": Z, "eco": Z, "bh": Z}}
        out = measures.amplitude_energy(e)
        self.assertEqual(out["A_res_L"]["controls_state"], "LOST_IN_CONTROL")
        self.assertEqual(out["A_res_PR"]["controls_state"], "ASSESSED")    # PR does not read [300, 301]


class ZeroFloor(unittest.TestCase):
    def test_known_floor_definition(self):
        k = pulses.known_floor([np.nan, np.inf, -np.inf, 0.0, -1e-30, 1e-30, 1.0])
        self.assertEqual(k.tolist(), [False, False, False, False, False, True, True])

    def test_zero_floor_under_a_packet_is_not_a_completed_search(self):  # r3: COMPLETED with the packet missing
        w = 0.8                                                          # crest width 7.85 M < FLOOR_CREST_M
        y = 1e-3 * np.exp(-((T - 250.0) / 3.0) ** 2) * np.cos(w * (T - 250.0)) + \
            1e-3 * np.exp(-((T - 330.0) / 2.0) ** 2) * np.cos(w * (T - 330.0))
        e = stored(levels(y, np.sin(0.05 * T) * (np.abs(T - 330.0) > 4.5)))   # levels identical within 4.5 M of 330
        width = int(round(2 * math.pi / w / DT))
        lf = evidence.local_floor(e, "res", width, window=(190.0, 505.0), partial=True)
        k = int(round(330.0 / DT))
        self.assertEqual((lf.state, lf.total[k]), (evidence.COMPLETE, 0.0))
        self.assertTrue(lf.undefined[k])                                  # a zero floor is not a known floor
        d = pulses.analyse(e, 2 * math.pi / w, 120.0, t_from=190.0).as_dict(1.0, 2.0)
        self.assertEqual(d["search_state"], pulses.FLOOR_UNKNOWN)
        self.assertTrue(any(a <= 330.0 <= b for a, b in d["floor_unknown_spans"]))
        self.assertEqual(d["count_per_level"], [1, 1, 1])                 # the 250 M packet is listed; nothing concluded
        self.assertTrue(all(n >= 1 for n in d["n_maxima_floor_unknown"]))


if __name__ == "__main__":
    unittest.main()
