"""Closure-pass adversarial tests of controls.py, rootcheck.py and the verify comparison of __main__.py (synthetic
inputs and stand-ins for the library's job loader and pole solver; no library data).

Each test feeds the case that used to slip through (an unassessed control term read as zero, a moved pole called
unobserved, a threshold in the wrong amplitude unit, a mislabelled or mismatched control run accepted, a stale
output passing verify) and checks the honest state."""
import contextlib
import copy
import hashlib
import io
import json
import math
import re
import shutil
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

import eco_signatures
from eco_signatures import RULES_VERSION, __version__, adapter, controls, evidence, numerics, paths, rootcheck, signatures
from eco_signatures import __main__ as cli

W = complex(0.40, -0.05)
LEVELS = ("coarse", "medium", "fine")


def comp(w=W, amp=0.1, cs="ASSESSED", num=1e-6, meth=1e-9, ctl=1e-11, state="CONVERGED", p=4.0, levels=None, **kw):
    """A stable component as signatures._ringing stores it.  The control terms are present whatever the controls
    state, so that only the state can make them count.  ``levels`` = (Re levels, Im levels), coarse to fine (default:
    the fine value on every level)."""
    lv = levels or ([w.real] * 3, [w.imag] * 3)
    c = {"omega": [w.real, w.imag], "amplitude_at_start_over_A_ref": amp,
         "re": {"state": state, "sigma_num": num, "p_obs": p, "levels": list(lv[0])},
         "im": {"state": state, "sigma_num": num, "p_obs": p, "levels": list(lv[1])},
         "sigma_method_re": meth, "sigma_method_im": meth, "sigma_controls_re": ctl, "sigma_controls_im": ctl,
         "controls_state": cs, "non_oscillatory": False, "bh_qnm_like": False, "matched_mode": None,
         "verified_mode": None, "unlisted": True, "cavity_pole": True, "root_check": None, "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0]}
    c.update(kw)
    return c


def sig(model, comps, windows=None, warnings=None, amp_ctl=None, a_res=0.1, label="TRAPPED_RESONANCE",
        per_measure=True, interp=1e-10):
    """A minimal analysis dict with the fields controls.compare reads.  per_measure: each amplitude measure carries
    its own control and interpolation terms (measures.per_level layout; the control term taken from amp_ctl);
    otherwise only the older summary layout (sig["amplitudes"]["controls"])."""
    ctl = amp_ctl or {"state": "ASSESSED", "sum_abs": {"A_res_L": 1e-9, "A_res_PR": 1e-9}}

    def sc(v, key=None):
        out = {"value": v, "state": "CONVERGED", "sigma_num": 1e-6 * v, "p_obs": 4.0}
        if per_measure:
            c = (ctl.get("sum_abs") or {}).get(key) if ctl.get("state") == "ASSESSED" else None
            out.update(controls_state="ASSESSED" if c is not None else "NOT_ASSESSED", sigma_controls=c,
                       interp_state="ASSESSED" if interp is not None else "NOT_ASSESSED", sigma_interp=interp)
        return out
    win = windows or {n: {"state": "COMPLETE", "resolved": True, "e_rms": 1e-7, "snr_num": 100.0} for n in ("P", "L")}
    warn = warnings or {"PRE_ONSET": {"state": "NOT_RAISED", "floor_state": "COMPLETE"},
                        "BH_DEFICIT_L": {"state": "NOT_RAISED", "floor": {"state": "COMPLETE"}, "f_0": 0.1}}
    return {"model": model, "class": {"label": label}, "ringing": {"stable_components": comps},
            "amplitudes": {"A_res_L": sc(a_res, "A_res_L"), "A_res_PR": sc(2 * a_res, "A_res_PR"),
                           "E_res_frac_L": sc(0.01), "A_ref": sc(0.6), "controls": ctl},
            "onset": {"measured": {"0.001": {"value": 140.0}}}, "pulses": {"pulses": [], "search_state": "COMPLETE"},
            "windows": win, "warnings": warn}


class Rec:
    """Record stand-in for the injection bracket: A_ref, A_thr (recovered at every phase from there up) and A_none
    (recovered at no phase there nor below; None: not established), in units of the a_ref it is given."""
    def __init__(self, a_ref=0.5, thr=3e-3, floor="COMPLETE", state="CALIBRATED", bracketed=True, none=None):
        self.A_ref, self.thr, self.floor, self.state, self.calls = a_ref, thr, floor, state, []
        self.bracketed, self.none = bracketed, none


def fake_recoverability(entry, a_ref, signal, omega, *a, **k):
    entry.calls.append((a_ref, signal, complex(omega), k.get("lower_bracket")))
    return {"state": entry.state, "A_thr_over_A_ref": entry.thr, "floor_state": entry.floor,
            "threshold_bracketed": entry.bracketed,
            "A_first_failed_over_A_ref": None if entry.thr is None or not entry.bracketed else entry.thr / 3,
            "A_none_over_A_ref": entry.none, "rows": []}


def recov():
    return mock.patch.object(controls.ringing, "recoverability", fake_recoverability)


# ------------------------------------------------------------------ uncertainties
class Sigma(unittest.TestCase):
    def test_unknown_terms_are_none_never_zero(self):
        for c in (comp(cs="NOT_ASSESSED"), comp(cs="LOST_IN_CONTROL"), comp(cs="ASSESSED", ctl=None),
                  comp(num=None), comp(meth=None), comp(num=float("nan")), comp(cs=None)):
            for part in ("re", "im"):
                self.assertIsNone(controls._sigma(c, part), c["controls_state"])
                self.assertIsNone(rootcheck.component_sigma(c, part), c["controls_state"])
        self.assertAlmostEqual(controls._sigma(comp(), "re"), 1e-6 + 1e-9 + 1e-11, delta=1e-20)

    def test_unknown_terms_named(self):
        m = rootcheck.unknown_terms(comp(cs="NOT_ASSESSED", num=None), "re", "e0.")
        self.assertEqual(m, ["e0.re.refinement", "e0.re.controls (NOT_ASSESSED)"])

    def test_no_zero_substitution_in_source(self):
        for mod in (controls, rootcheck):
            src = Path(mod.__file__).read_text(encoding="utf8")
            self.assertIsNone(re.search(r"or 0(\.0)?\b", src), mod.__name__)


# ------------------------------------------------------------------ matched pole rows
class PoleRows(unittest.TestCase):
    def test_unassessed_control_is_unquantified_not_changed(self):
        # E0 complete (4e-6), control NOT_ASSESSED: with the control term read as zero, K_SIG x 5e-6 < 2e-5 gave CHANGED
        e = comp(num=2e-6, ctl=2e-6)
        c = comp(W + 2e-5, cs="NOT_ASSESSED", num=1e-6)
        out = controls.compare(sig("GS", [e]), sig("GS", [c]))
        p = out["poles"][0]
        self.assertEqual(p["state"], "UNQUANTIFIED")
        self.assertIn("control.re.controls (NOT_ASSESSED)", p["missing"])
        self.assertNotIn("combined_sigma", p)
        self.assertEqual(p["known_terms"]["state"], "OUTSIDE")      # descriptive record, not a verdict
        self.assertEqual((out["object_poles"]["unquantified"], out["object_poles"]["changed"]), (1, 0))

    def test_lost_in_control_side_is_unquantified(self):
        out = controls.compare(sig("GS", [comp(cs="LOST_IN_CONTROL")]), sig("GS", [comp(W + 1e-7)]))
        p = out["poles"][0]
        self.assertEqual(p["state"], "UNQUANTIFIED")
        self.assertIn("e0.re.controls (LOST_IN_CONTROL)", p["missing"])
        self.assertEqual(p["known_terms"]["state"], "WITHIN")

    def test_non_asymptotic_ladder_is_decided_on_the_levels(self):
        # a NON_ASYMPTOTIC ladder used to block the comparison (DESCRIPTIVE, with its spread summed into a descriptive
        # verdict); its spread is now never an uncertainty and the difference is decided on each refinement level with
        # the method and control terms of both sides alone
        lv = ([W.real + 3e-9, W.real - 2e-9, W.real], [W.imag + 1e-9, W.imag, W.imag])
        e = comp(state="NON_ASYMPTOTIC", p=None, num=1e-2, levels=lv)            # an inflated descriptive spread
        out = controls.compare(sig("GS", [e]), sig("GS", [comp(W + 1e-9)]))
        p = out["poles"][0]
        # control_l - E0_l = [-2e-9, 3e-9, 1e-9] in Re, [-1e-9, 0, 0] in Im: within 3 x 2.02e-9 on every level
        self.assertEqual(p["state"], "UNCHANGED")
        self.assertEqual(p["refinement_mode"], ["LEVELS", "LEVELS"])
        self.assertAlmostEqual(p["combined_sigma"][0], 2e-9 + 2e-11, delta=1e-24)   # method + controls only
        self.assertEqual(len(p["level_differences"]["re"]), 3)
        self.assertEqual(p["ladders"]["e0"]["re"], {"state": "NON_ASYMPTOTIC", "p_obs": None})
        self.assertEqual(p["ladders"]["control"]["im"], {"state": "CONVERGED", "p_obs": 4.0})
        self.assertIn("e0.re", p["not_converged"])                   # kept as information
        self.assertNotIn("descriptive_comparison", p)
        self.assertNotIn("missing", p)
        self.assertEqual(out["object_poles"]["level_dependent"], 0)
        self.assertNotIn("descriptive", out["object_poles"])

    def test_re_and_im_separately(self):
        same = controls.compare(sig("GS", [comp()]), sig("GS", [comp(W + 1e-6)]))["poles"][0]
        self.assertEqual(same["state"], "UNCHANGED")
        im_off = controls.compare(sig("GS", [comp()]), sig("GS", [comp(W + complex(1e-6, 1e-4))]))["poles"][0]
        self.assertEqual(im_off["state"], "CHANGED")                  # Re within, Im outside

    def test_moved_pole_is_not_an_unobserved_one(self):
        moved = complex(W.real * 1.03, W.imag)                       # outside the 2% stability gate, inside 5%
        out = controls.compare(sig("GS", [comp()]), sig("GS", [comp(moved)]))
        p = out["poles"][0]
        self.assertEqual(p["state"], "MOVED")
        self.assertAlmostEqual(p["relative_re_shift"], 0.03, places=12)
        self.assertEqual(p["comparison_state"], "CHANGED")
        self.assertEqual(out["new_in_control"], [])
        self.assertEqual(len(out["object_poles"]["moved"]), 1)
        far = complex(W.real * 1.06, W.imag)
        out = controls.compare(sig("GS", [comp()]), sig("GS", [comp(far)]))
        p = out["poles"][0]
        self.assertEqual(p["state"], "NOT_SEEN")
        self.assertEqual(p["nearest_control"]["omega"], [far.real, far.imag])
        self.assertAlmostEqual(p["abs_d_omega"], abs(far - W), places=14)
        self.assertIsNone(p["nearest_control"]["partner"])
        self.assertEqual([r["state"] for r in out["new_in_control"]], ["NEW"])
        self.assertEqual(out["new_in_control"][0]["nearest_e0"]["omega"], [W.real, W.imag])

    def test_moved_needs_an_object_component(self):
        bh = comp(complex(W.real * 1.03, W.imag), bh_qnm_like=True, unlisted=False, cavity_pole=False)
        out = controls.compare(sig("GS", [comp()]), sig("GS", [bh]))
        self.assertEqual(out["poles"][0]["state"], "NOT_SEEN")

    def test_not_seen_rows_always_record_the_nearest_component(self):
        e0 = [comp(), comp(complex(0.7, -0.05), bh_qnm_like=True, unlisted=False, cavity_pole=False)]
        out = controls.compare(sig("GS", e0), sig("GS", [comp(W + 1e-7)]))
        row = [p for p in out["poles"] if p["state"] == "NOT_SEEN"][0]
        self.assertEqual(row["nearest_control"]["partner"], [W.real, W.imag])   # taken by the matched E0 pole
        self.assertAlmostEqual(row["abs_d_omega"], abs(complex(0.7, -0.05) - (W + 1e-7)), places=14)
        empty = controls.compare(sig("GS", [comp()]), sig("GS", []))["poles"][0]
        self.assertEqual(empty["state"], "NOT_SEEN")
        self.assertIsNone(empty["nearest_control"])
        self.assertIsNone(empty["abs_d_omega"])


def excitation_case(thr, floor="COMPLETE", missing_amp=2.75e-3, none=None, missing_re=0.40):
    """Four matched object poles at Re 0.30, 0.35, 0.45, 0.50 (Im -0.05) with control/E0 amplitude ratios 1.576,
    1.816, 1.33, 1.171 (median 1.453) and one E0 object pole of amplitude 2.75e-3 at Re ``missing_re`` absent from the
    control (at 0.40 its neighbours in Re(omega^2) are the 0.35 and 0.45 poles: expected range 2.75e-3 x [1.33, 1.816]
    = [3.66e-3, 4.99e-3])."""
    ws = [complex(r, -0.05) for r in (0.30, 0.35, 0.45, 0.50)]
    ratios = (1.576, 1.816, 1.33, 1.171)
    e0 = [comp(w, amp=0.1) for w in ws] + [comp(complex(missing_re, -0.05), amp=missing_amp)]
    ct = [comp(w + 1e-8, amp=0.1 * q) for w, q in zip(ws, ratios)]
    return sig("GS", e0), sig("GS", ct), Rec(thr=thr, floor=floor, none=none)


class Thresholds(unittest.TestCase):
    def test_expected_amplitude_uses_the_adjacent_excitation_ratios(self):
        # E0 amplitude 2.75e-3 < threshold 3e-3 used to give BELOW_LIMIT; x the ratios of its two neighbours in
        # Re(omega^2) (1.816 and 1.33) it is above: the whole range [3.66e-3, 4.99e-3] is at or above A_thr
        e, c, rec = excitation_case(3e-3)
        with recov():
            out = controls.compare(e, c, rec)
        row = out["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_ABOVE_LIMIT")
        self.assertAlmostEqual(row["excitation_ratio"]["median"], (1.576 + 1.33) / 2, places=12)   # descriptive
        self.assertEqual(row["excitation_ratio"]["n"], 4)
        lo, hi = row["expected_control_amplitude_range"]
        self.assertAlmostEqual(lo, 2.75e-3 * 1.33, places=15)
        self.assertAlmostEqual(hi, 2.75e-3 * 1.816, places=15)
        self.assertEqual(sorted(r for _, r in row["expected_amplitude_basis"]["bracket"]), [1.33, 1.816])
        self.assertAlmostEqual(row["expected_control_amplitude"], math.sqrt(lo * hi), places=15)   # descriptive centre
        self.assertTrue(row["limit_usable"])
        self.assertIsNotNone(row["nearest_control"])
        self.assertIs(rec.calls[-1][3], True)                        # every phase at every tested amplitude

    def test_above_limit_on_incomplete_floor_is_not_usable(self):
        e, c, rec = excitation_case(3e-3, floor="REFINEMENT_ONLY")
        with recov():
            row = controls.compare(e, c, rec)["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_ABOVE_LIMIT")
        self.assertFalse(row["limit_usable"])
        # the whole range [3.66e-3, 4.99e-3] at or below A_none = 5e-3: BELOW, usable on an incomplete floor too
        # (recovery there can only be too easy)
        e, c, rec = excitation_case(1e-2, floor="REFINEMENT_ONLY", none=5e-3)
        with recov():
            row = controls.compare(e, c, rec)["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_BELOW_LIMIT")
        self.assertTrue(row["limit_usable"])

    def test_a_range_inside_the_bracket_is_uncalibrated(self):
        # re-audit ITEM1-F1: A_thr = 1e-2 is the recovered end of a half-decade bracket (first failed 3.33e-3); the
        # range [3.66e-3, 4.99e-3] lies below A_thr, but E0 may recover it at some or all phases there.  It used to
        # read BELOW_LIMIT ("lies below the bracketed recovery threshold"); it is UNCALIBRATED unless it lies at or
        # below A_none, the amplitude recovered at no phase
        for none in (1e-3, None, 3.33e-3, 4.9e-3):
            e, c, rec = excitation_case(1e-2, none=none)
            with recov():
                row = controls.compare(e, c, rec)["poles"][-1]
            self.assertEqual(row["state"], "NOT_SEEN_UNCALIBRATED", none)
            self.assertFalse(row["limit_usable"])
            self.assertIn("recovered at some phases only, or which were not tested", row["reason"])
        e, c, rec = excitation_case(1e-2, none=4.995e-3)
        with recov():
            self.assertEqual(controls.compare(e, c, rec)["poles"][-1]["state"], "NOT_SEEN_BELOW_LIMIT")

    def test_no_matched_pole_or_no_bracket_is_uncalibrated(self):
        with recov():
            row = controls.compare(sig("GS", [comp(amp=1e-3)]), sig("GS", []), Rec(thr=1.0))["poles"][0]
        self.assertEqual(row["state"], "NOT_SEEN_UNCALIBRATED")
        self.assertIn("excitation ratio", row["reason"])
        e, c, rec = excitation_case(None)
        rec.state = "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE"
        with recov():
            row = controls.compare(e, c, rec)["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_UNCALIBRATED")
        self.assertIn("NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", row["reason"])
        self.assertFalse(row["limit_usable"])
        # recovered at no phase at any tested amplitude up to 1e-2: the whole range below is unobservable
        rec.none = 1e-2
        with recov():
            row = controls.compare(e, c, rec)["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_BELOW_LIMIT")

    def test_a_range_straddling_the_threshold_is_uncalibrated(self):
        e, c, rec = excitation_case(4.2e-3, none=1e-3)
        with recov():
            row = controls.compare(e, c, rec)["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_UNCALIBRATED")
        self.assertFalse(row["limit_usable"])
        lo, hi = row["expected_control_amplitude_range"]
        self.assertLess(lo, 4.2e-3)
        self.assertGreater(hi, 4.2e-3)

    def test_unbracketed_threshold_supports_above_only(self):
        # every tested amplitude was recovered: no amplitude recovered at no phase (A_none None), so an expected
        # amplitude below A_thr is never shown unrecoverable; ABOVE stays valid
        for bracketed in (False, None):
            e, c, rec = excitation_case(1e-2)
            rec.bracketed = bracketed
            with recov():
                row = controls.compare(e, c, rec)["poles"][-1]
            self.assertEqual(row["state"], "NOT_SEEN_UNCALIBRATED", bracketed)
            self.assertFalse(row["limit_usable"])
            self.assertIn("A_none not established", row["reason"])
        e, c, rec = excitation_case(3e-3)
        rec.bracketed = False
        with recov():
            row = controls.compare(e, c, rec)["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_ABOVE_LIMIT")
        self.assertTrue(row["limit_usable"])                          # complete floor

    def test_excitation_ratio_depends_on_frequency(self):
        # re-audit ITEM1-F2: log ratio linear in Re(omega^2) (a Gaussian source of another width).  A pole outside the
        # matched Re(omega^2) span, or a row with one matched object pole, has no expected range: the min..max over the
        # matched poles is never applied to an arbitrary frequency
        ws = [complex(r, -0.05) for r in (0.30, 0.35, 0.45, 0.50)]
        ratio = lambda w: math.exp(3.5 * (w * w).real)
        ct = [comp(w + 1e-8, amp=0.1 * ratio(w)) for w in ws]
        for re_, ok in ((0.62, False), (0.25, False), (0.40, True), (0.45, True)):
            w = complex(re_, -0.05)
            e = sig("GS", [comp(x, amp=0.1) for x in ws] + [comp(w, amp=1e-3)])
            with recov():
                row = controls.compare(e, sig("GS", ct), Rec(thr=1e-2, none=1e-4))["poles"][-1]
            if not ok:
                self.assertIsNone(row["expected_control_amplitude_range"], re_)
                self.assertEqual(row["state"], "NOT_SEEN_UNCALIBRATED")
                self.assertIn("outside the matched object poles' span", row["reason"])
                continue
            lo, hi = row["expected_control_amplitude_range"]
            self.assertLessEqual(lo, 1e-3 * ratio(w) * (1 + 1e-12))  # the true ratio lies in the bracket
            self.assertGreaterEqual(hi, 1e-3 * ratio(w) * (1 - 1e-12))
            self.assertGreater(lo, 1e-3 * min(ratio(x) for x in ws))  # narrower than the min..max of all
        one = sig("GS", [comp(ws[0], amp=0.1), comp(complex(0.31, -0.05), amp=1e-3)])
        with recov():
            row = controls.compare(one, sig("GS", [ct[0]]), Rec(thr=1e-2, none=1e-1))["poles"][-1]
        self.assertEqual(row["state"], "NOT_SEEN_UNCALIBRATED")
        self.assertIn("frequency dependence is not measured", row["reason"])

    def test_threshold_in_the_control_amplitude_unit(self):
        # control amplitudes are relative to the control's own A_ref; an injection scale a_ref is converted
        e, c, rec = excitation_case(3e-3, none=1e-4)
        rec.A_ref = 0.5
        with recov():
            row = controls.compare(e, c, rec, a_ref=0.6)["poles"][-1]
        self.assertEqual(rec.calls[-1][0], 0.6)
        self.assertAlmostEqual(row["control_recovery"]["A_thr_over_A_ref"], 3e-3 * 0.6 / 0.5, places=15)
        self.assertAlmostEqual(row["control_recovery"]["A_none_over_A_ref"], 1e-4 * 0.6 / 0.5, places=15)
        with recov():
            row = controls.compare(e, c, rec)["poles"][-1]
        self.assertEqual(rec.calls[-1][0], 0.5)
        self.assertEqual(row["control_recovery"]["A_thr_over_A_ref"], 3e-3)

    def test_new_object_component_against_the_e0_bracket(self):
        ws = [complex(r, -0.05) for r in (0.30, 0.50)]
        e = sig("GS", [comp(w, amp=0.1) for w in ws])
        c = sig("GS", [comp(w, amp=0.2) for w in ws] + [comp(complex(0.40, -0.05), amp=5e-3)])
        for thr, none, want in ((1e-3, None, "NEW_ABOVE_E0_LIMIT"), (1e-2, 3e-3, "NEW_BELOW_E0_LIMIT"),
                                (1e-2, 1e-3, "NEW_UNCALIBRATED"), (None, None, "NEW_UNCALIBRATED")):
            e0_rec = Rec(a_ref=0.6, thr=thr, none=none)
            with recov():
                row = controls.compare(e, c, e0_rec=e0_rec)["new_in_control"][0]
            self.assertEqual(row["state"], want)
            self.assertAlmostEqual(row["expected_e0_amplitude"], 5e-3 / 2.0, places=15)
            self.assertEqual(e0_rec.calls[-1][0], 0.6)               # the E0 record's own A_ref
        edge = sig("GS", [comp(w, amp=0.2) for w in ws] + [comp(complex(0.62, -0.05), amp=5e-3)])
        with recov():
            row = controls.compare(e, edge, e0_rec=Rec(a_ref=0.6, thr=1e-3))["new_in_control"][0]
        self.assertEqual(row["state"], "NEW_UNCALIBRATED")           # outside the matched span: no expected range
        self.assertEqual(controls.compare(e, c)["new_in_control"][0]["state"], "NEW")


# ------------------------------------------------------------------ windows, warnings, amplitudes, categories
class WindowsWarnings(unittest.TestCase):
    def test_states_recorded_and_flips_flagged(self):
        w = lambda st, res, e: {"state": st, "resolved": res, "e_rms": e, "snr_num": 1.0}
        e = sig("GS", [], windows={"P": w("COMPLETE", False, 1e-9), "L": w("COMPLETE", True, 1e-8)},
                warnings={"PRE_ONSET": {"state": "NOT_RAISED", "floor_state": "COMPLETE"},
                          "BH_DEFICIT_L": {"state": "NOT_RAISED", "floor": {"state": "COMPLETE"}, "f_0": 0.1}})
        c = sig("GS", [], windows={"P": w("REFINEMENT_ONLY", True, 2e-9), "L": w("REFINEMENT_ONLY", False, 3e-8)},
                warnings={"PRE_ONSET": {"state": "CONFIRMED", "floor_state": "REFINEMENT_ONLY"},
                          "BH_DEFICIT_L": {"state": "NOT_RUN", "floor": {"state": "UNQUANTIFIED"}, "f_0": None}})
        out = controls.compare(e, c)
        P, L = out["windows"]["P"], out["windows"]["L"]
        self.assertEqual(P["state"], ["COMPLETE", "REFINEMENT_ONLY"])
        self.assertEqual((P["resolved"], P["e_rms"]), ([False, True], [1e-9, 2e-9]))
        self.assertEqual(P["comparison"], "NOT_COMPARABLE")         # a positive finding on an incomplete floor
        self.assertEqual(L["comparison"], "DIFFERENT")              # a negative one stays usable
        self.assertEqual(out["warnings"]["PRE_ONSET"]["comparison"], "NOT_COMPARABLE")
        self.assertEqual(out["warnings"]["BH_DEFICIT_L"]["comparison"], "NOT_COMPARABLE")
        self.assertEqual(out["flips_on_incomplete_floor"],
                         ["warning PRE_ONSET", "window L resolved", "window P resolved"])   # NOT_RUN is no flip
        self.assertIn("warning BH_DEFICIT_L", out["not_comparable"])
        self.assertIn("window P", out["not_comparable"])

    def test_benign_warning_on_incomplete_floor_is_usable(self):
        e = sig("GS", [], warnings={"PRE_ONSET": {"state": "NOT_RAISED", "floor_state": "COMPLETE"},
                                    "BH_DEFICIT_L": {"state": "NOT_RAISED", "floor": {"state": "COMPLETE"}}})
        c = sig("GS", [], warnings={"PRE_ONSET": {"state": "CLEARED", "floor_state": "REFINEMENT_ONLY"},
                                    "BH_DEFICIT_L": {"state": "RAISED", "floor": {"state": "REFINEMENT_ONLY"}}})
        out = controls.compare(e, c)
        self.assertEqual(out["warnings"]["PRE_ONSET"]["comparison"], "DIFFERENT")
        self.assertEqual(out["warnings"]["BH_DEFICIT_L"]["comparison"], "NOT_COMPARABLE")

    def test_missing_warning_is_not_comparable(self):
        out = controls.compare(sig("GS", []), sig("GS", [], warnings={"PRE_ONSET": {"state": "NOT_RAISED",
                                                                                    "floor_state": "COMPLETE"}}))
        self.assertEqual(out["warnings"]["BH_DEFICIT_L"]["comparison"], "NOT_COMPARABLE")


class AmplitudeRatios(unittest.TestCase):
    def test_unassessed_controls_leave_the_ratio_unquantified(self):
        out = controls.compare(sig("GS", []), sig("GS", [], a_res=0.15, amp_ctl={"state": "NOT_ASSESSED"}))
        r = out["amplitude_ratios"]["A_res_L"]
        self.assertAlmostEqual(r["value"], 1.5, places=12)
        self.assertIsNone(r["relative_uncertainty"])
        self.assertIn("control.sigma_controls", r["missing"])
        self.assertAlmostEqual(r["relative_uncertainty_lower_bound"], 2e-6, places=15)
        self.assertIn("lower bound", r["lower_bound_basis"])
        self.assertAlmostEqual(out["A_res_L_ratio"], 1.5, places=12)          # existing field kept

    def test_assessed_both_sides(self):
        r = controls.compare(sig("GS", []), sig("GS", [], a_res=0.15))["amplitude_ratios"]["A_res_L"]
        want = (1e-7 + 1e-9 + 1e-10) / 0.1 + (1.5e-7 + 1e-9 + 1e-10) / 0.15     # refinement + controls + interpolation
        self.assertAlmostEqual(r["relative_uncertainty"], want, places=15)
        self.assertNotIn("relative_uncertainty_lower_bound", r)

    def test_unknown_interpolation_term_is_not_zero(self):
        for kw in ({"interp": None}, {"per_measure": False}):          # not assessed, or a record without the term
            out = controls.compare(sig("GS", [], **kw), sig("GS", [], a_res=0.15, **kw))
            r = out["amplitude_ratios"]["A_res_L"]
            self.assertIsNone(r["relative_uncertainty"], kw)
            self.assertIn("e0.sigma_interp", r["missing"])
            self.assertAlmostEqual(r["relative_uncertainty_lower_bound"], 2e-6, places=15)


class Category(unittest.TestCase):
    def test_tri_state_cavity_pole_and_matched_mode(self):
        base = dict(unlisted=False, cavity_pole=None)
        self.assertEqual(controls.category(comp(**base), "GS"), "other_component")   # unknown is not a pole
        self.assertEqual(controls.category(comp(**{**base, "cavity_pole": True}), "GS"), "object_pole")
        self.assertEqual(controls.category(comp(**{**base, "matched_mode": {"branch_id": "x", "state": "TENSION"}}),
                                           "WH"), "object_pole")
        self.assertEqual(controls.category(comp(bh_qnm_like=True), "GS"), "subtracted_bh_mode")
        self.assertEqual(controls.category(comp(complex(0.01, -0.001), non_oscillatory=True), "GS"), "tail_approximant")
        self.assertEqual(controls.category(comp(), "BS"), "other_component")


# ------------------------------------------------------------------ root check
def fake_modes(roots, evidence_state="VERIFIED_BY_VARIATION", sigma=1e-9):
    """Pole-solver stand-in: ``roots`` maps a family ("single", "even", "odd") to its root (absent: no convergence)."""
    m = types.SimpleNamespace(TOLERANCE={"GS": 1e-10, "WH": 1e-10}, CONTOUR_VARIANTS=())
    m.gs_residual = lambda z, value, **kw: ("single", z)
    m.wh_residual = lambda z, value, fam, **kw: (fam, z)

    def solve(res, seed, tol):
        r = roots.get(res(seed)[0])
        return (seed if r is None else r), 1.0, r is not None
    m.solve = solve
    m.variation = lambda res, w, tol, variants: {"evidence": evidence_state, "sigma_num": sigma}
    return m


def check(model, c, *a, **k):
    with mock.patch.object(rootcheck, "_modes", lambda: fake_modes(*a, **k)):
        return rootcheck.check_component(model, 0.44, c)


class RootCheck(unittest.TestCase):
    def test_lost_component_leaves_the_comparison_unquantified(self):
        r = check("GS", comp(cs="LOST_IN_CONTROL"), {"single": W + 1e-7})
        self.assertEqual(r["state"], "ROOT_FOUND_COMPARISON_UNQUANTIFIED")
        self.assertIn("component.re.controls (LOST_IN_CONTROL)", r["missing"])
        self.assertEqual(r["component_sigma"], [None, None])
        self.assertEqual((r["family"], r["root_evidence"]), ("single", "VERIFIED_BY_VARIATION"))

    def test_unassessed_controls_keep_only_a_consistent_result(self):
        # agreement on refinement + method alone is robust (the missing control term only widens the tolerance)
        r = check("GS", comp(cs="NOT_ASSESSED"), {"single": W + 1e-7})
        self.assertEqual((r["state"], r["basis"], r["known_terms_state"]),
                         ("CONFIRMED_POLE", "REFINEMENT_ONLY", "CONSISTENT"))
        self.assertIn("component.re.controls (NOT_ASSESSED)", r["missing"])
        self.assertEqual(r["component_sigma"], [None, None])          # the complete uncertainty stays unknown
        # a tension on the same basis is not robust: no verdict
        r = check("GS", comp(cs="NOT_ASSESSED"), {"single": W + 1e-4})
        self.assertEqual((r["state"], r["basis"], r["known_terms_state"]),
                         ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", "REFINEMENT_ONLY", "TENSION"))
        # an unknown refinement or method term is never replaced by the refinement-only rule
        r = check("GS", comp(cs="NOT_ASSESSED", num=None), {"single": W + 1e-7})
        self.assertEqual(r["state"], "ROOT_FOUND_COMPARISON_UNQUANTIFIED")
        self.assertIsNone(r["basis"])
        self.assertEqual(signatures._cavity_pole({**comp(), "root_check": r}, True)[0], None)

    def test_unidentifiable_root_sigma_is_root_found_not_not_confirmed(self):
        for ev in ("UNQUANTIFIED", "NOT_CONVERGED"):
            r = check("GS", comp(), {"single": W + 1e-7}, evidence_state=ev, sigma=None)
            self.assertEqual(r["state"], "ROOT_FOUND_COMPARISON_UNQUANTIFIED", ev)
            self.assertIn(f"root ({ev}: no identifiable sigma_num)", r["missing"])
            self.assertIsNotNone(r["root"])

    def test_no_convergence_and_ambiguous_family(self):
        self.assertEqual(check("GS", comp(), {})["state"], "NOT_CONFIRMED")
        # both parities have roots the comparison cannot separate from the component: ambiguous
        self.assertEqual(check("WH", comp(), {"even": W, "odd": W + 1e-7})["state"], "AMBIGUOUS_FAMILY")
        one = check("WH", comp(), {"odd": W + 1e-9})
        self.assertEqual((one["state"], one["family"]), ("CONFIRMED_POLE", "odd"))

    def test_a_parity_converging_elsewhere_is_another_pole_not_ambiguity(self):
        """A parity whose solver converges to a root far beyond the complete uncertainty has found another pole of
        that parity (WH r0/M = 2.005: the odd solver from 0.5796 - 0.1366i reaches 0.836 - 0.343i), not a root at the
        component; it is recorded, and the family is assigned from the parity whose root agrees."""
        r = check("WH", comp(), {"even": W + 1e-7, "odd": W + 0.3 - 0.2j})
        self.assertEqual((r["state"], r["family"], r["basis"]), ("CONFIRMED_POLE", "even", "COMPLETE"))
        self.assertEqual([o["family"] for o in r["other_family_roots"]], ["odd"])
        self.assertAlmostEqual(r["other_family_roots"][0]["distance_to_component"], abs(0.3 - 0.2j), places=12)
        # the far root cannot be separated when the component's uncertainty is incomplete: still ambiguous
        self.assertEqual(check("WH", comp(cs="NOT_ASSESSED"), {"even": W, "odd": W + 0.3})["state"], "AMBIGUOUS_FAMILY")
        self.assertEqual(check("WH", comp(num=None), {"even": W, "odd": W + 0.3})["state"], "AMBIGUOUS_FAMILY")
        # nor when that root's own sigma is unidentifiable
        self.assertEqual(check("WH", comp(), {"even": W, "odd": W + 0.3}, evidence_state="UNQUANTIFIED",
                               sigma=None)["state"], "AMBIGUOUS_FAMILY")
        # every parity converges far away: the nearest root is in tension (as for a single family), not ambiguous
        r = check("WH", comp(), {"even": W + 1e-3, "odd": W + 0.3})
        self.assertEqual((r["state"], r["family"], r["basis"]), ("ROOT_NEARBY_TENSION", "even", "COMPLETE"))
        self.assertEqual([o["family"] for o in r["other_family_roots"]], ["odd"])

    def test_confirmed_and_tension(self):
        self.assertEqual(check("GS", comp(), {"single": W + 1e-6})["state"], "CONFIRMED_POLE")
        self.assertEqual(check("GS", comp(), {"single": W + 1e-4})["state"], "ROOT_NEARBY_TENSION")
        self.assertEqual(check("GS", comp(), {"single": W + 1e-6j * 100})["state"], "ROOT_NEARBY_TENSION")


def current_sig(entries):
    return {"rules_version": RULES_VERSION, "version": __version__, "code_sha256": paths.code_sha256(), "entries": entries}


class RootCheckRun(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="closure-controls-"))
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def _write(self, sigd):
        p = self.tmp / "signatures.json"
        p.write_text(json.dumps(sigd), encoding="utf8")
        return p

    def test_stored_root_checks_are_reused(self):
        stored = comp(complex(0.31, -0.01))
        stored["root_check"] = {"component": stored["omega"], "state": "CONFIRMED_POLE"}
        missing = comp(complex(0.33, -0.01))
        listed = comp(complex(0.35, -0.01), unlisted=False)
        entries = {"gs-a": {"model": "GS", "value": 0.44, "usable_for_claims": True,
                            "ringing": {"stable_components": [stored, missing, listed]}},
                   "bs-a": {"model": "BS", "value": 0.2, "usable_for_claims": True,
                            "ringing": {"stable_components": [comp()]}}}
        p = self._write(current_sig(entries))
        calls = []
        fake = lambda model, value, c: calls.append(c["omega"]) or {"component": c["omega"], "state": "NOT_CONFIRMED"}
        with mock.patch.object(rootcheck, "check_component", fake):
            out = rootcheck.run(p, write=False)
        self.assertEqual(calls, [missing["omega"]])                  # computed only when missing
        self.assertEqual([(r["state"], r["root_check_source"]) for r in out["rows"]],
                         [("CONFIRMED_POLE", "signatures.json"), ("NOT_CONFIRMED", "computed by rootcheck.run")])
        cf = out["computed_from"]
        self.assertEqual(set(cf), {"signatures_sha256", "rules_version", "version", "code_sha256", "modes_sha256",
                                   "modes_sha256_hash"})
        self.assertEqual(cf["signatures_sha256"], hashlib.sha256(p.read_bytes()).hexdigest())
        # the published solver identity is line-ending independent (LF-normalized source)
        self.assertEqual(cf["modes_sha256"],
                         hashlib.sha256(rootcheck.MODES_PY.read_bytes().replace(b"\r\n", b"\n")).hexdigest())

    def test_stored_check_of_another_component_is_refused(self):
        c = comp()
        c["root_check"] = {"component": [0.1, -0.1], "state": "CONFIRMED_POLE"}
        p = self._write(current_sig({"gs-a": {"model": "GS", "value": 0.44, "usable_for_claims": True,
                                              "ringing": {"stable_components": [c]}}}))
        with self.assertRaisesRegex(ValueError, "belongs to"):
            rootcheck.run(p, write=False)

    def test_signatures_from_other_rules_or_code_refused(self):
        for key, bad in (("rules_version", "signature-rules/1"), ("code_sha256", "0" * 64), ("version", "0.0.1")):
            p = self._write({**current_sig({}), key: bad})
            with self.assertRaisesRegex(ValueError, "re-run analyse"):
                rootcheck.run(p, write=False)
            out = rootcheck.run(p, write=False, strict=False)
            self.assertTrue(any(m.startswith(key) for m in out["computed_from"]["mismatch_with_signatures_json"]))


# ------------------------------------------------------------------ controls.run
class ControlsRun(unittest.TestCase):
    def _fake_signatures(self, c_sig):
        return types.SimpleNamespace(analyse_entry=lambda rec: copy.deepcopy(c_sig[rec.model]), _f=float)

    def test_run_thresholds_in_control_units_and_computed_from(self):
        models = list(controls.B0)
        e0_sigs = {controls.B0[m]: sig(m, [comp(), comp(complex(0.62, -0.05), amp=2e-3)]) for m in models}
        c_sig = {m: sig(m, [comp(W + 1e-8, cs="NOT_ASSESSED", ctl=None)]) for m in models}
        recs = []

        def load(tag, model, e0):
            r = Rec(a_ref=0.5, thr=1e-3)
            r.model, r.checks = model, ["checked"]
            r.provenance = {"file": "signatures/runs/x (not tracked)", "plan_sha256": "p", "experiment": {"sigma": 3.0},
                            "retarded_time_shift_M": 0.0}
            r.controls_override = numerics.ControlSet(
                "ASSESSED", "2 control-difference waveforms", provenance={
                    "root": f"signatures/runs/{controls.EXPERIMENTS[tag]}", "plan_sha256": "p",
                    "archives": {f"{model}_HALF_TIMESTEP": "h"},
                    "archive_files": {f"{model}_HALF_TIMESTEP": f"records/{model}-ctl.h5"}})
            recs.append(r)
            return r
        lib = types.SimpleNamespace(entries={eid: Rec(a_ref=0.6) for eid in controls.B0.values()})
        fake = self._fake_signatures(c_sig)
        with mock.patch.dict(sys.modules, {"eco_signatures.signatures": fake}), \
                mock.patch.object(eco_signatures, "signatures", fake, create=True), \
                mock.patch.object(controls, "load_control", load), recov():
            out = controls.run(lib, current_sig(e0_sigs), "abc", write=False)
        self.assertEqual(len(out["rows"]), 12)
        self.assertEqual(out["computed_from"]["signatures_sha256"], "abc")
        self.assertEqual(set(out["computed_from"]) - {"mismatch_with_signatures_json"},
                         {"signatures_sha256", "rules_version", "version", "code_sha256", "modes_sha256",
                          "modes_sha256_hash"})
        gs = [r for r in recs if r.model == "GS"]
        self.assertEqual(len(gs), 3)
        for r in gs:                                                   # the control's A_ref, never the E0 0.6
            self.assertTrue(r.calls)
            self.assertTrue(all(call[0] == 0.5 for call in r.calls))
        row = out["rows"]["GS@S3"]
        self.assertEqual(row["poles"][0]["state"], "UNQUANTIFIED")
        # one matched object pole: the excitation ratio's frequency dependence is not measured, no expected range
        self.assertEqual(row["poles"][1]["state"], "NOT_SEEN_UNCALIBRATED")
        self.assertIn("frequency dependence is not measured", row["poles"][1]["reason"])
        # re-audit I5-1: the control-only archives behind each record's own controls term are recorded per run;
        # I4-F5: each run's extractions (status, window, floor, why the window ends) are kept
        cp = out["runs"]["WH@S5"]["controls_provenance"]
        self.assertEqual((cp["state"], cp["root"], cp["archive_files"]),
                         ("ASSESSED", "signatures/runs/S5-B0", {"WH_HALF_TIMESTEP": "records/WH-ctl.h5"}))
        self.assertEqual(set(row["extractions"]), {"res", "eco_total", "bh_reference", "recoverability_windows"})
        self.assertEqual(set(row["extractions"]["res"]), {"status", "window", "floor_state", "window_end"})
        json.dumps(out, allow_nan=False)

    def test_run_refuses_signatures_from_other_code(self):
        def load(*a):
            raise AssertionError("must refuse before loading any control run")
        with mock.patch.object(controls, "load_control", load):
            with self.assertRaisesRegex(ValueError, "re-run analyse"):
                controls.run(types.SimpleNamespace(entries={}), {**current_sig({}), "code_sha256": "0" * 64}, "abc",
                             write=False)


# ------------------------------------------------------------------ load_control
class FakeOff:
    """The library's offfiducial loader, reduced to what load_control uses (historical mode only)."""
    plan_sha256 = staticmethod(adapter.digest)

    def __init__(self, payloads):
        self.payloads = payloads

    @staticmethod
    def output_path(root, job):
        return Path(root) / "records" / (job["identity"] + ".h5")

    def load_job(self, root, job, provenance, mode="resume"):
        assert mode == "historical" and provenance is None
        return copy.deepcopy(self.payloads[job["identity"]])


def common_series(series, dt=0.07):
    t0, t1 = max(float(s["t"][0]) for s in series), min(float(s["t"][-1]) for s in series)
    t = dt * np.arange(math.ceil(t0 / dt - 1e-9), math.floor(t1 / dt + 1e-9) + 1)
    return t, [np.interp(t, s["t"], s["psi"]) for s in series]


class World:
    """One control run on disk (plan, archives) and its payloads; ``save`` rewrites the plan and re-signs every
    payload with the plan's canonical digest, so that a mutation trips only the check it targets."""
    def __init__(self, root_dir: Path, model="GS", tag="S3"):
        self.model, self.tag = model, tag
        exp = dict(controls.EXPECTED_EXPERIMENT[tag])
        self.shift = (exp["source_global_rstar"] - 55.0) + (exp["observer_global_rstar"] - 95.0)
        self.params = {"compactness": 0.44} if model == "GS" else {"EplM": 1e10}
        self.bh_name = "BHGS" if model == "GS" else "BH"
        order = 2 if model == "GS" else 4
        seq = lambda name, mdl, o, ref: {"model": mdl, "field": "psi", "labels": [f"{name}_{lv}" for lv in LEVELS],
                                         "h": "actual_dx", "expected_order": o, "bh_reference": ref}
        self.plan = {"experiment": exp, "experiment_fingerprint": adapter.digest(exp),
                     "common_experiment": {"window_shift_M": self.shift},
                     "points": {model: {"params": self.params, "sequence": model, "bh_sequence": controls.BH_SEQ[model]}},
                     "sequences": {model: seq(model, model, order, adapter.BH_SEQUENCE[model]),
                                   self.bh_name: seq(self.bh_name, "BH", 4, None)}, "jobs": {}}
        settings = {"source_global": exp["source_global_rstar"], "observer_global": exp["observer_global_rstar"],
                    "sigma": exp["sigma"]}
        for lv in LEVELS:
            for name, mdl, prm in ((model, model, self.params), (self.bh_name, "BH", {})):
                job = {"kind": "td", "identity": f"id-{name}_{lv}", "spec": {"model": mdl, "params": prm, "experiment": exp}}
                if model == "QH" and name == "QH":
                    job = {"kind": "qh", "identity": f"id-{name}_{lv}",
                           "request": {"model": "QH", "params": prm, "settings": dict(settings), "experiment": exp}}
                self.plan["jobs"][f"{name}_{lv}"] = job
        t = np.arange(0.0, 530.0 + self.shift, 0.5)
        self.payloads = {}
        for k, lv in enumerate(LEVELS):
            meta = {"solver_status": "OK", "actual_dx": 0.2 / 2 ** k, "dt": 0.07 / 2 ** k}
            checks = {"finite": {"passed": True}, "energy": {"passed": True}}
            bh = np.exp(-((t - 150.0 - self.shift) / 10.0) ** 2) * (1.0 + 1e-4 * k)
            eco = bh + 1e-3 * np.sin(0.4 * t) * np.exp(-((t - 250.0 - self.shift) / 80.0) ** 2) * (1.0 + 1e-5 * k)
            one = lambda y: {"t": t.copy(), "psi": y, "metadata": dict(meta), "checks": copy.deepcopy(checks),
                             "provenance": {"git_commit": "abc", "git_dirty": False}}
            self.payloads[f"id-{self.bh_name}_{lv}"] = one(bh)
            if model == "QH":
                corr = eco - bh
                p = one(bh + corr)
                p["result"] = {"bh_reference": {"t": t.copy(), "psi": bh.copy(), "checks": copy.deepcopy(checks),
                                                "metadata": dict(meta)}, "response": {"correction": corr}}
                self.payloads[f"id-QH_{lv}"] = p
            else:
                self.payloads[f"id-{model}_{lv}"] = one(eco)
        self.root = root_dir / controls.EXPERIMENTS[tag]
        (self.root / "records").mkdir(parents=True)
        for ident in self.payloads:
            (self.root / "records" / f"{ident}.h5").write_bytes(ident.encode())
        self.e0 = types.SimpleNamespace(
            entry_id=f"{model.lower()}-x-E0", params=dict(self.params), value=0.44,
            declared_order={"eco": order, "bh": 4, "residual": min(order, 4)}, x_interface=None, interface_kind="none",
            residual_source="ECO_MINUS_MATCHED_BH", modes=[], modes_status=None, modes_withdrawn=None, reflectivity=None,
            dx=(9.9, 9.9, 9.9), dx_bh=(9.9, 9.9, 9.9))
        self.save()

    def save(self):
        canonical = adapter.digest(self.plan)
        for p in self.payloads.values():
            p["provenance"]["plan_sha256"] = canonical
        (self.root / "plan.json").write_text(json.dumps(self.plan), encoding="utf8")

    def load(self):
        with mock.patch.object(controls, "_off", lambda: (FakeOff(self.payloads), common_series)), \
                mock.patch.object(controls.paths, "EXTRA_RUNS", self.root.parent):
            return controls.load_control(self.tag, self.model, self.e0)


MUTATIONS = [   # (name, model, tag, mutate(world), error pattern): each must be refused
    ("BH reference check failed", "GS", "S3",
     lambda w: w.payloads["id-BHGS_medium"]["checks"]["energy"].update(passed=False), "failed record checks"),
    ("BH reference check passed None", "GS", "S3",
     lambda w: w.payloads["id-BHGS_fine"]["checks"]["energy"].update(passed=None), "failed record checks"),
    ("BH reference check a bare False", "GS", "S3",
     lambda w: w.payloads["id-BHGS_coarse"]["checks"].update(energy=False), "failed record checks"),
    ("no checks recorded", "GS", "S3", lambda w: w.payloads["id-GS_fine"].update(checks={}), "no checks recorded"),
    ("solver status", "GS", "S3", lambda w: w.payloads["id-BHGS_fine"]["metadata"].update(solver_status="FAILED"),
     "solver status"),
    ("wrong BH sequence", "GS", "S3", lambda w: (w.plan["points"]["GS"].update(bh_sequence="BH"), w.save()),
     "BH sequence"),
    ("wrong point sequence", "GS", "S3", lambda w: (w.plan["points"]["GS"].update(sequence="WH"), w.save()),
     "point sequence"),
    ("labels reversed", "GS", "S3", lambda w: (w.plan["sequences"]["GS"]["labels"].reverse(), w.save()), "sequence GS is"),
    ("declared order", "GS", "S3", lambda w: (w.plan["sequences"]["GS"].update(expected_order=4), w.save()),
     "sequence GS is"),
    ("BH reference relabelled", "GS", "S3", lambda w: (w.plan["sequences"]["GS"].update(bh_reference="BH"), w.save()),
     "sequence GS is"),
    ("experiment relabelled", "GS", "S3",
     lambda w: (w.plan["experiment"].update(sigma=5.0), w.plan.update(experiment_fingerprint=adapter.digest(w.plan["experiment"])),
                w.save()), "experiment is not E0"),
    ("another experiment setting changed", "GS", "S5",
     lambda w: (w.plan["experiment"].update(ell=3), w.plan.update(experiment_fingerprint=adapter.digest(w.plan["experiment"])),
                w.save()), "experiment is not E0"),
    ("fingerprint", "GS", "S3", lambda w: (w.plan.update(experiment_fingerprint="0" * 64), w.save()), "fingerprint"),
    ("window shift", "GS", "O120", lambda w: (w.plan["common_experiment"].update(window_shift_M=10.0), w.save()),
     "window shift"),
    ("other point", "GS", "S3", lambda w: (w.plan["points"]["GS"].update(params={"compactness": 0.45}), w.save()),
     "not the E0 point"),
    ("job experiment", "GS", "S3",
     lambda w: (w.plan["jobs"]["BHGS_fine"]["spec"].update(experiment={**w.plan["experiment"], "sigma": 4.0}), w.save()),
     "job's experiment differs"),
    ("job model", "GS", "S3", lambda w: (w.plan["jobs"]["GS_medium"]["spec"].update(model="WH"), w.save()), "expected GS"),
    ("producer plan digest", "GS", "S3",
     lambda w: w.payloads["id-BHGS_medium"]["provenance"].update(plan_sha256="0" * 64), "produced under plan digest"),
    ("missing archive", "GS", "S3", lambda w: (w.root / "records" / "id-BHGS_fine.h5").unlink(), "missing"),
    ("truncated coverage", "GS", "O120",
     lambda w: w.payloads["id-BHGS_fine"].update(t=w.payloads["id-BHGS_fine"]["t"][:900],
                                                 psi=w.payloads["id-BHGS_fine"]["psi"][:900]), "covers"),
    ("late start", "GS", "O120",
     lambda w: w.payloads["id-GS_coarse"].update(t=w.payloads["id-GS_coarse"]["t"][60:],
                                                 psi=w.payloads["id-GS_coarse"]["psi"][60:]), "covers"),
    ("dx ratio", "GS", "S3", lambda w: w.payloads["id-GS_medium"]["metadata"].update(actual_dx=0.11), "ratio 2"),
    ("dt ratio", "GS", "S3", lambda w: w.payloads["id-BHGS_medium"]["metadata"].update(dt=0.05), "ratio 2"),
    ("dx missing", "GS", "S3", lambda w: w.payloads["id-GS_fine"]["metadata"].pop("actual_dx"), "measured dx"),
    ("unmatched resolution", "GS", "S3",
     lambda w: [w.payloads[f"id-BHGS_{lv}"]["metadata"].update(actual_dx=w.payloads[f"id-BHGS_{lv}"]["metadata"]["actual_dx"] * 1.01)
                for lv in LEVELS], "matched resolution"),
    ("QH stage not bitwise the block BH", "QH", "S3",
     lambda w: w.payloads["id-BH_medium"].update(psi=w.payloads["id-BH_medium"]["psi"] * (1 + 1e-15)), "bitwise"),
    ("QH stage check failed", "QH", "S3",
     lambda w: w.payloads["id-QH_fine"]["result"]["bh_reference"]["checks"]["energy"].update(passed=False),
     "internal BH stage failed"),
    ("QH record != stage + correction", "QH", "S3",
     lambda w: w.payloads["id-QH_coarse"]["result"]["response"].update(
         correction=w.payloads["id-QH_coarse"]["result"]["response"]["correction"] * (1 + 1e-12)), "stage \\+ correction"),
    ("QH request settings", "QH", "S5",
     lambda w: (w.plan["jobs"]["QH_fine"]["request"]["settings"].update(sigma=4.0), w.save()), "request settings"),
]


class LoadControl(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="closure-controls-runs-"))
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_valid_runs_accepted_with_full_provenance(self):
        for model, tag in (("GS", "S3"), ("QH", "O120")):
            w = World(self.tmp / f"{model}{tag}", model, tag)
            rec = w.load()
            prov = rec.provenance
            self.assertEqual(prov["plan_sha256"], hashlib.sha256((w.root / "plan.json").read_bytes()).hexdigest())
            self.assertEqual(prov["plan_canonical_sha256"], adapter.digest(w.plan))
            self.assertEqual(len(prov["archives_sha256"]), 6)
            for label, h in prov["archives_sha256"].items():
                ident = w.plan["jobs"][label]["identity"]
                self.assertEqual(h, hashlib.sha256(ident.encode()).hexdigest())
            self.assertEqual(rec.dx, (0.2, 0.1, 0.05))                # measured, not copied from E0
            self.assertEqual(rec.dx_bh, (0.2, 0.1, 0.05))
            self.assertEqual(rec.controls_override.state, evidence.NOT_ASSESSED)
            self.assertEqual(prov["retarded_time_shift_M"], w.shift)
            self.assertGreaterEqual(rec.t[0], 0.0)
            text = " ".join(rec.checks)
            for word in ("fingerprint", "producer plan digest", "coverage", "ratio 2", "matched" if model != "QH" else "bitwise"):
                self.assertIn(word, text, model)
            self.assertEqual(set(rec.record_ids), {f"{r}_{lv}" for r in ("eco", "bh") for lv in LEVELS})
            if model == "QH":
                self.assertIn("correction_fine", rec.native)                     # residual = stored correction
                self.assertEqual(rec.experiment["observer_global_rstar"], 95.0)   # retarded frame

    def test_listed_controls_are_read_at_the_retarded_time(self):
        # the control floors used to carry no controls term by construction ("not re-run for experiment ..."); the
        # experiment's own control jobs are now read from its root, at t - shift (O120: 25 M)
        from eco_signatures import numerics

        class Off(FakeOff):
            def load_job(self, root, job, provenance, mode="resume"):
                if job["identity"] not in self.payloads:
                    raise FileNotFoundError(job["identity"])
                return super().load_job(root, job, provenance, mode)

        w = World(self.tmp / "ctl", "GS", "O120")
        names = {"GS_HALF_TIMESTEP": ("GS_fine", "GS"), "BHGS_HALF_TIMESTEP": ("BHGS_fine", "BHGS")}
        w.plan["points"]["GS"]["controls"] = sorted(names)
        w.plan["controls"] = {n: {"base": b, "variant": n, "field": "psi", "factor": "CFL 0.35 -> 0.175"}
                              for n, (b, _) in names.items()}
        for n, (b, _) in names.items():
            w.plan["jobs"][n] = copy.deepcopy(w.plan["jobs"][b])
            w.plan["jobs"][n]["identity"] = f"id-{n}"
            p = copy.deepcopy(w.payloads[f"id-{b}"])
            p["psi"] = p["psi"] + 1e-6 * np.exp(-((p["t"] - 300.0 - w.shift) / 5.0) ** 2)   # native 325 M
            w.payloads[f"id-{n}"] = p
        w.save()
        with mock.patch.object(numerics, "_lib", lambda: Off(w.payloads)):
            rec = w.load()
            cs = rec.controls_override
            self.assertEqual(cs.state, evidence.ASSESSED, cs.reason)
            self.assertEqual(cs.provenance["retarded_time_shift_M"], 25.0)
            gs = next(x for x in cs.waves if x.name == "GS_HALF_TIMESTEP")
            self.assertAlmostEqual(float(rec.t[int(np.nanargmax(np.abs(gs.diff)))]), 300.0, delta=0.1)  # not 325
            self.assertEqual(numerics._compare(w.payloads["id-GS_fine"], rec.native["eco_fine"], "psi", 25.0)[1], "")
            self.assertIn("time grid", numerics._compare(w.payloads["id-GS_fine"], rec.native["eco_fine"], "psi")[1])
            del w.payloads["id-BHGS_HALF_TIMESTEP"]                     # a listed control not run: never dropped
            rec = w.load()
            self.assertEqual(rec.controls_override.state, evidence.NOT_ASSESSED)
            self.assertIn("BHGS_HALF_TIMESTEP (not run", rec.controls_override.reason)

    def test_every_mutation_refused(self):
        for i, (name, model, tag, mutate, pattern) in enumerate(MUTATIONS):
            with self.subTest(name):
                w = World(self.tmp / f"m{i}", model, tag)
                mutate(w)
                with self.assertRaisesRegex(ValueError, pattern):
                    w.load()

    def test_failed_checks_only_true_passes(self):
        f = controls.failed_checks
        self.assertEqual(f({"a": True, "b": {"passed": True}, "c": np.True_}), [])
        self.assertEqual(f({"a": {"passed": None}, "b": False, "c": {"passed": "yes"}, "d": {}, "e": 1}),
                         ["a", "b", "c", "d", "e"])
        self.assertEqual(f({}), ["<no checks recorded>"])
        self.assertEqual(f(None), ["<no checks recorded>"])


class ControlJobs(unittest.TestCase):
    """re-audit I5-4: a control-only job of a re-run root is validated as strictly as a production job
    (numerics._payload): the plan's experiment (a QH spectral control: its base request's), every check passed (an
    empty set fails), solver status OK, produced under this plan, measured dx and dt.  A job that fails is never loaded:
    the control it serves is missing (the set NOT_ASSESSED with the reason), never an ASSESSED term."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.root = self.tmp / "E0-B0"
        (self.root / "records").mkdir(parents=True)
        self.exp = {"sigma": 4.0, "source_global_rstar": 55.0}
        self.plan = {"experiment": self.exp, "jobs": {
            "GS_fine": {"identity": "id-GS_fine", "spec": {"experiment": dict(self.exp)}},
            "GS_HALF_TIMESTEP": {"identity": "id-GS_HT", "spec": {"experiment": dict(self.exp)}},
            "QH_GRID2": {"identity": "id-QH_G2", "request": {"base_request": {"experiment": dict(self.exp)}}}}}
        t = np.arange(0.0, 530.0, 0.5)
        good = {"t": t, "psi": np.sin(0.1 * t), "checks": {"finite": True, "stability": {"passed": True}},
                "metadata": {"solver_status": "OK", "actual_dx": 0.05, "dt": 0.0175},
                "provenance": {"plan_sha256": adapter.digest(self.plan)}}
        self.payloads = {j["identity"]: copy.deepcopy(good) for j in self.plan["jobs"].values()}
        for ident in self.payloads:
            (self.root / "records" / f"{ident}.h5").write_bytes(ident.encode())

    def load(self, label):
        return numerics._payload(FakeOff(self.payloads), self.root, self.plan, label)

    def test_valid_jobs_load_with_their_archive_and_hash(self):
        for lb, job in self.plan["jobs"].items():
            _, h = self.load(lb)
            self.assertEqual(h, hashlib.sha256(job["identity"].encode()).hexdigest(), lb)
        self.assertEqual(numerics.archive_file(self.plan, "QH_GRID2"), "records/id-QH_G2.h5")
        self.assertIs(controls.failed_checks, numerics.failed_checks)          # one definition

    def test_each_mutation_is_rejected(self):
        cases = [
            ("empty check set", lambda: self.payloads["id-GS_HT"].update(checks={}), "no checks recorded"),
            ("a truthy check that is not True", lambda: self.payloads["id-GS_HT"]["checks"].update(finite="no"),
             "failed record checks"),
            ("solver status", lambda: self.payloads["id-GS_HT"]["metadata"].update(solver_status="FAILED"),
             "solver status"),
            ("solver status missing", lambda: self.payloads["id-GS_HT"]["metadata"].pop("solver_status"),
             "solver status"),
            ("producer plan digest", lambda: self.payloads["id-GS_HT"]["provenance"].update(plan_sha256="0" * 64),
             "another plan"),
            ("job experiment", lambda: self.plan["jobs"]["GS_HALF_TIMESTEP"]["spec"]["experiment"].update(sigma=5.0),
             "experiment differs"),
            ("QH base request experiment",
             lambda: self.plan["jobs"]["QH_GRID2"]["request"]["base_request"]["experiment"].update(sigma=5.0),
             "experiment differs"),
            ("dt missing", lambda: self.payloads["id-GS_HT"]["metadata"].pop("dt"), "measured dx or dt"),
        ]
        for name, mutate, pattern in cases:
            with self.subTest(name):
                self.setUp()
                mutate()
                with self.assertRaisesRegex(numerics.JobRejected, pattern):
                    self.load("QH_GRID2" if name.startswith("QH") else "GS_HALF_TIMESTEP")

    def test_a_rejected_control_job_is_a_missing_control(self):
        self.plan["points"] = {"GS": {"params": {"compactness": 0.44}, "controls": ["GS_HALF_TIMESTEP"]}}
        self.plan["controls"] = {"GS_HALF_TIMESTEP": {"base": "GS_fine", "variant": "GS_HALF_TIMESTEP", "field": "psi",
                                                      "factor": "CFL halved"}}
        canonical = adapter.digest(self.plan)
        for p in self.payloads.values():
            p["provenance"]["plan_sha256"] = canonical
        (self.root / "plan.json").write_text(json.dumps(self.plan), encoding="utf8")
        self.payloads["id-GS_HT"]["metadata"]["solver_status"] = "FAILED"
        entry = types.SimpleNamespace(model="GS", params={"compactness": 0.44}, experiment=self.exp,
                                      t=np.arange(100.0, 500.0, 0.07))
        with mock.patch.object(numerics, "_lib", lambda: FakeOff(self.payloads)):
            cs = numerics.load_controls(entry, self.root)
        self.assertEqual(cs.state, "NOT_ASSESSED")
        self.assertIn("record rejected", cs.missing["GS_HALF_TIMESTEP"])
        self.assertIn("solver status", cs.reason)
        self.assertEqual(cs.waves, [])


# ------------------------------------------------------------------ obsolete code and verify
class Obsolete(unittest.TestCase):
    def test_long_qh_code_and_output_removed(self):
        for name in ("load_qh_long", "scattering_plane_test", "run_qh_long", "QH_LONG_TAG"):
            self.assertFalse(hasattr(controls, name), name)
        self.assertFalse((paths.STAGE_ROOT / "results" / "qh_long.json").exists())


class Verify(unittest.TestCase):
    def test_compared_files_are_the_current_outputs(self):
        """re-audit F4: verify covers the figures too (figures_status.json and every PNG drawn by figures.FIGURES)."""
        from eco_signatures import figures
        figs = {("signature-atlas", f"figures/{n}") for n, _ in figures.FIGURES}
        self.assertEqual(set(cli.COMPARED), {("results", "signatures.json"), ("results", "unlisted_poles.json"),
                                             ("results", "controls.json"), ("results", "qh_long_packets.json"),
                                             ("signature-atlas", "atlas.json"), ("signature-atlas", "atlas_entries.csv"),
                                             ("signature-atlas", "CLAIMS.md"),
                                             ("signature-atlas", "figures/figures_status.json")} | figs)
        self.assertEqual(len(figs), 9)
        ident = figures.drawn_by()
        self.assertEqual(set(ident), {"version", "rules_version", "code_sha256", "figures_py_sha256_lf",
                                      "atlas_py_sha256_lf"})
        self.assertEqual(ident["figures_py_sha256_lf"], paths.source_sha256(Path(figures.__file__)))

    def test_png_compared_by_bytes_then_pixels(self):
        import matplotlib
        matplotlib.use("Agg")
        from matplotlib import pyplot as plt
        tmp = Path(tempfile.mkdtemp(prefix="closure-controls-png-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        img = np.zeros((4, 5, 3))
        plt.imsave(tmp / "a.png", img)
        (tmp / "b.png").write_bytes((tmp / "a.png").read_bytes())
        plt.imsave(tmp / "c.png", img, metadata={"Software": "other"})     # other bytes, the same pixels
        img[1, 2] = 1.0
        plt.imsave(tmp / "d.png", img)
        out = []
        self.assertEqual(cli._diff_png(tmp / "a.png", tmp / "b.png", "f.png", out), "identical")
        self.assertNotEqual((tmp / "a.png").read_bytes(), (tmp / "c.png").read_bytes())
        self.assertEqual(cli._diff_png(tmp / "a.png", tmp / "c.png", "f.png", out), "identical pixels (bytes differ)")
        self.assertEqual(out, [])
        cli._diff_png(tmp / "a.png", tmp / "d.png", "f.png", out)
        self.assertEqual(out, [("f.png", "1 pixels differ", None)])

    def test_hash_pairs_and_values(self):
        a, b, c = "a" * 64, "b" * 64, "c" * 64
        out = []
        cli._diff({"h": a, "x": 1.0, "s": "UNCHANGED"}, {"h": b, "x": 1.0 + 1e-12, "s": "UNCHANGED"}, "f", out, {(a, b)})
        self.assertEqual(out, [])
        cli._diff({"h": a}, {"h": b}, "f", out)                       # no pair: a real difference
        cli._diff({"h": a[:16]}, {"h": c[:16]}, "f", out, {(a, b)})   # abbreviated, wrong partner
        cli._diff({"s": "UNCHANGED"}, {"s": "CHANGED"}, "f", out, {(a, b)})
        cli._diff({"v": True}, {"v": 1}, "f", out)
        cli._diff({"x": 1.0}, {"x": 1.001}, "f", out)
        self.assertEqual(len(out), 5)
        out = []
        cli._diff({"h": a[:16]}, {"h": b[:16]}, "f", out, {(a, b)})
        self.assertEqual(out, [])

    def test_csv_numeric_tolerance(self):
        out = []
        cli._diff_csv("k,v\nx,1.0\n", "k,v\nx,1.0000000000001\n", "t.csv", out)
        self.assertEqual(out, [])
        cli._diff_csv("k,v\nx,1.0\n", "k,v\nx,1.001\n", "t.csv", out)
        cli._diff_csv("k,v\nx,1.0\n", "k,v\ny,1.0\n", "t.csv", out)
        cli._diff_csv("k,v\nx,1.0\n", "k,v\nx,1.0\nz,2\n", "t.csv", out)
        self.assertEqual(len(out), 3)

    def test_regenerated_chain_compares_equal(self):
        tmp = Path(tempfile.mkdtemp(prefix="closure-controls-verify-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

        def tree(root, stamp, value=1.0):
            (root / "results").mkdir(parents=True)
            (root / "signature-atlas").mkdir(parents=True)
            s = root / "results" / "signatures.json"
            s.write_text(json.dumps({"generated_utc": stamp, "v": 1.0}), encoding="utf8")
            for name in ("controls.json", "unlisted_poles.json"):
                (root / "results" / name).write_text(json.dumps({"computed_from": {"signatures_sha256": sha(s)},
                                                                 "v": value}), encoding="utf8")
            (root / "results" / "qh_long_packets.json").write_text(json.dumps({"a": 1}), encoding="utf8")
            targeted = {n: sha(root / "results" / n) for n in ("controls.json", "unlisted_poles.json")}
            (root / "signature-atlas" / "atlas.json").write_text(json.dumps(
                {"generated_utc": stamp, "inputs": {"signatures_sha256": sha(s), "targeted": targeted}}), encoding="utf8")
            (root / "signature-atlas" / "atlas_entries.csv").write_text("k,v\nx,1.0\n", encoding="utf8")
            (root / "signature-atlas" / "CLAIMS.md").write_text(
                f"# Claim table (generated {stamp})\ninputs {sha(s)[:16]}\n", encoding="utf8")
            (root / "signature-atlas" / "figures").mkdir()
            (root / "signature-atlas" / "figures" / "figures_status.json").write_text(json.dumps(
                {"signatures_sha256": sha(s), "figures": {"fig1_residuals.png": {"status": "DRAWN"}}}), encoding="utf8")
            for n in cli.FIGURE_FILES:
                (root / "signature-atlas" / "figures" / n).write_bytes(b"\x89PNG same bytes " + n.encode())

        tree(tmp / "stored", "2026-01-01T00:00:00Z")
        tree(tmp / "regen", "2026-12-03T00:00:00Z")
        stored = {"results": tmp / "stored" / "results", "signature-atlas": tmp / "stored" / "signature-atlas"}
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(cli.compare_outputs(stored, tmp / "regen"), 0)
        tree(tmp / "regen2", "2026-12-03T00:00:00Z", value=2.0)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.assertEqual(cli.compare_outputs(stored, tmp / "regen2"), 2)   # controls and unlisted values differ
        self.assertIn("DIFFERENT results/controls.json", buf.getvalue())


if __name__ == "__main__":
    unittest.main()
