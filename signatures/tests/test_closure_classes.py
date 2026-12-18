"""Closure tests for classify.py and warnings_.py (reaudit R3): every test is adversarial, i.e. the mutation that
used to slip through to a label or a warning verdict must now give NOT_RUN / FAIL / UNDETERMINED / RAISED.

Synthetic signature dictionaries (the shapes signatures.py writes) and synthetic entries only; no library access.
"""
import math
import unittest
from types import SimpleNamespace
from unittest import mock

import numpy as np

from eco_signatures import classify, rules
from eco_signatures import warnings_ as warn
from eco_signatures.numerics import ControlSet, ControlWave

PASS, FAIL, NOT_RUN, NA = "PASS", "FAIL", "NOT_RUN", "NOT_APPLICABLE"
BH = (0.3736716844, -0.0889623157)


# ------------------------------------------------------------------ synthetic signatures
def ladder(value, sigma=1e-7, state="CONVERGED"):
    """A scalar ladder as evidence.ScalarEvidence.as_dict writes it, levels converging at order 2 onto ``value``
    (d_cm = 9.6 sigma, d_mf = 2.4 sigma: the Richardson-type estimate 1.25 d_mf / 3 is sigma).  Every decision on a
    laddered scalar reads its state (evidence.decide): a ladder without one is missing, never converged."""
    return {"state": state, "sigma_num": None if state == "UNQUANTIFIED" else sigma,
            "levels": [value + 12.0 * sigma, value + 2.4 * sigma, value], "p_obs": 2.0 if state == "CONVERGED" else None,
            "reason": "synthetic", "sigma_kind": {"CONVERGED": "RICHARDSON_ESTIMATE",
                                                  "NON_ASYMPTOTIC": "DESCRIPTIVE_SPREAD"}.get(state)}


def measure(value, sigma=1e-6, controls=1e-9, interp=1e-10):
    """An amplitude measure as measures.per_level writes it (refinement ladder, control and interpolation terms)."""
    return {**ladder(value, sigma), "value": value, "sigma_controls": controls, "controls_state": "ASSESSED",
            "sigma_interp": interp, "interp_state": "ASSESSED", "missing": [], "basis": "COMPLETE",
            "sigma_total": sigma + controls + interp}


def comp(re, im, amp, pole, bh=False, **kw):
    a = amp * complex(math.cos(0.3), math.sin(0.3))
    c = {"omega": [re, im], "amplitude_at_start_over_A_ref": amp, "decay_time": 1 / abs(im),
         "a190_over_A_ref": [a.real, a.imag], "a190_re": ladder(a.real), "a190_im": ladder(a.imag),
         "a190_sigma_method": [1e-8, 1e-8],
         "re": ladder(re), "im": ladder(im), "sigma_method_re": 1e-8, "sigma_method_im": 1e-8,
         "sigma_controls_re": 1e-11, "sigma_controls_im": 1e-11, "sigma_controls_a190": [1e-10, 1e-10],
         "controls_state": "ASSESSED", "non_oscillatory": False, "bh_qnm_like": bh, "cavity_pole": pole,
         "matched_mode": None, "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0]}
    c.update(kw)
    return c


def cavity_comp(**kw):
    return comp(0.4404, -0.0636, 0.1157, True, matched_mode={"branch_id": "m0", "state": "CONSISTENT"}, **kw)


def bh_comp(amp=0.0304):
    return comp(BH[0], BH[1], amp, False, bh=True)


def pulses(times, amps=None, counts=None, state="COMPLETED", n_cand=None, pulse_like=None, scatter=None, tc8=121.4):
    n = len(times)
    amps = amps or [0.19] * n
    counts = counts or [n] * 3
    return {"search_state": state, "n_separated": n, "n_candidates": n if n_cand is None else n_cand,
            "count_per_level": counts, "count_stable_across_levels": len(set(counts)) == 1,
            "pulse_like": pulse_like, "spacing_scatter": scatter,
            "first_pulse_after_onset": (None if (tc8 is None or not n) else bool(times[0] >= tc8)),
            "t_onset_reference": tc8, "search_window": [100.0, 505.0],
            "pulses": [{"t": t, "amplitude_over_A_ref": a, "fwhm": 5.0, "a_levels": ladder(a),
                        "sigma_method_amplitude_over_A_ref": 1e-6} for t, a in zip(times, amps)],
            "controls": {"state": "ASSESSED", "sum_rel_da": [1e-6] * n, "per_control": []},
            "interpolation": {"state": "ASSESSED", "rel_da": [0.0] * n, "abs_dt": [0.0] * n}}


def spectral(omega=0.4372, fwhm=0.05, taper=0.02, n_assoc=1, state="COMPLETE"):
    one = lambda: {"floor_state": state, "taper_fwhm": taper, "n_peaks_associated_with_verified_modes": n_assoc,
                   "peaks": [{"omega": omega, "rel_power": 1.0, "line": True, "fwhm": fwhm, "width_state": "RESOLVED",
                              "floor": 1e-12}]}
    return {w: one() for w in ("L", "L1", "L2")}


def windows(resolved=True, state="COMPLETE", **over):
    out = {w: {"state": state, "resolved": resolved, "snr_num": 1e4 if resolved else 0.1}
           for w in ("P", "R", "PR", "L", "L1", "L2", "F")}
    for w, v in over.items():
        out[w] = {"state": v[1] if isinstance(v, tuple) else state, "resolved": v[0] if isinstance(v, tuple) else v,
                  "snr_num": 1.0}
    return out


def gs_sig():
    """GS 0.44-like: one prompt packet, a verified cavity pole carrying ~0.79 of the late ringing -> TRAPPED."""
    return {"windows": windows(),
            "amplitudes": {"A_res_L": measure(0.098), "A_res_PR": measure(0.19),
                           "controls": {"state": "ASSESSED", "sum_abs": {"A_res_L": 1e-9, "A_res_PR": 1e-9}, "lost": {}}},
            "onset": {"t_c": {"4": 130.0, "6": 126.0, "8": 121.4}},
            "ringing": {"status": "OK", "floor_state": "COMPLETE", "fit_relative_residual": 5e-11,
                        "stable_components": [cavity_comp(), bh_comp()], "mode_comparison": []},
            "spectral": spectral(),
            "pulses": pulses([172.7]),
            "warnings": {"BH_DEFICIT_L": {"state": "NOT_RAISED"}, "PRE_ONSET": {"state": "NOT_RAISED"}},
            "loop_delay_test": None}


def weak_sig():
    """GS-like weak case: the only non-BH component is not a cavity pole (TRAPPED (a) FAIL), every late amplitude
    term small -> WEAK_DELAYED_CORRECTION."""
    s = gs_sig()
    s["amplitudes"]["A_res_L"], s["amplitudes"]["A_res_PR"] = measure(0.005), measure(0.004)
    s["ringing"]["stable_components"] = [comp(0.52, -0.05, 0.004, False), bh_comp(0.003)]
    s["pulses"] = pulses([172.7], amps=[0.005])
    return s


def bs_sig():
    """BS 0.22-like: one prompt packet, only the BH-like late component, calibrated absence, deficit confirmed."""
    s = gs_sig()
    s["onset"] = {"t_c": {"4": None, "6": None, "8": None}}
    s["amplitudes"]["A_res_L"], s["amplitudes"]["A_res_PR"] = measure(0.030), measure(0.41)
    s["ringing"].update(stable_components=[bh_comp()], fit_relative_residual=2.4e-10,
                        bs_recoverability=[{"omega": [w, -0.01], "state": "CALIBRATED", "A_thr_over_A_ref": 3.16e-5}
                                           for w in (0.25, 0.35, 0.5)])
    s["spectral"] = spectral(omega=0.3733, n_assoc=0)
    s["pulses"] = pulses([155.4], amps=[0.412], tc8=None)
    s["warnings"] = {"BH_DEFICIT_L": {"state": "CONFIRMED"}, "PRE_ONSET": {"state": "NOT_APPLICABLE"}}
    return s


def qh_sig(absL=0.0065):
    """QH 1e8-like: two packets, no complex-frequency spectrum, loop |L| = absL with tau_loop 164.5 M."""
    s = gs_sig()
    s["windows"] = windows(P=False, R=False, PR=False)
    s["amplitudes"]["A_res_L"] = measure(0.0011, sigma=1e-12, controls=4.5e-11, interp=1e-13)
    s["amplitudes"]["controls"]["sum_abs"]["A_res_L"] = 4.5e-11
    s["onset"] = {"t_c": {"4": 205.0, "6": 201.0, "8": 198.0}}
    s["ringing"] = {"status": "NOT_APPLIED", "stable_components": []}
    s["spectral"] = spectral(omega=0.37516, fwhm=0.0934, taper=0.0204, n_assoc=0)
    s["pulses"] = pulses([324.7, 484.9], amps=[0.0011145, 1.1e-5], tc8=198.0)
    om = [0.1, 0.2, 0.3, 0.375, 0.4, 0.5, 0.6]
    s["qh_loop"] = {"omega": om, "absL": [absL] * len(om), "tau_loop": [164.5] * len(om)}
    s["loop_delay_test"] = {"status": "PASS", "summary": [[160.2, 164.5, 3.2, "PASS"]]}
    return s


def train(s, counts=None, loop="PASS"):
    """Three separated, pulse-like, regularly spaced packets after t_c(8)."""
    s["pulses"] = pulses([172.7, 185.1, 197.5], amps=[0.19, 0.05, 0.02], counts=counts, pulse_like=True, scatter=0.1)
    s["loop_delay_test"] = {"status": loop, "summary": [[12.4, 12.39, 0.1, loop], [12.4, 12.39, 0.1, loop]]}
    return s


def entry(model="GS", modes=("m0",), usable=True):
    return SimpleNamespace(model=model, usable_for_claims=usable, reasons=["r"], modes=list(modes))


def run(s, model="GS", modes=("m0",)):
    return classify.classify(entry(model, modes), s)


def row(out, cls, prefix):
    hits = [c for c in out["tables"][cls] if c["criterion"].startswith(prefix)]
    assert len(hits) == 1, (cls, prefix, [c["criterion"] for c in out["tables"][cls]])
    return hits[0]


# ------------------------------------------------------------------ classify
class Baselines(unittest.TestCase):
    """The fixtures reach their class, so every mutation below is a real change of evidence."""

    def test_baselines(self):
        self.assertEqual(run(gs_sig())["label"], "TRAPPED_RESONANCE")
        self.assertEqual(run(weak_sig())["label"], "WEAK_DELAYED_CORRECTION")
        self.assertEqual(run(bs_sig(), "BS", ())["label"], "STELLAR_RESPONSE")
        self.assertEqual(run(train(gs_sig()))["label"], "CLEAN_ECHO_TRAIN")

    def test_library_gate(self):
        out = classify.classify(entry(usable=False), gs_sig())
        self.assertEqual(out["label"], "INCONCLUSIVE")
        self.assertTrue(out["reason"].startswith("LIBRARY_GATE"))
        self.assertEqual(out["reason"], "LIBRARY_GATE: r")

    def test_library_gate_names_a_test_failed_by_design(self):
        """A QH entry whose original independent-PDE test fails by design (library validation_assessment) stays
        INCONCLUSIVE, and its reason says that a validation test failed, not the model."""
        e = entry("QH", (), usable=False)
        for cls, said in (("ORIGINAL_TEST_FAILED_BY_DESIGN", True), ("LIKE_FOR_LIKE_FAILED", False),
                          ("UNEXPLAINED", False)):
            e.validation_assessment = {"classification": cls}
            out = classify.classify(e, gs_sig())
            self.assertEqual(out["label"], "INCONCLUSIVE")
            self.assertTrue(out["reason"].startswith("LIBRARY_GATE: "))
            self.assertEqual("a validation test failed, not the model" in out["reason"], said, cls)
            self.assertTrue(out["reason"].endswith("r"))


class Stellar(unittest.TestCase):                              # R3 #1, #7
    def test_late_packet_fails(self):
        s = bs_sig()
        s["pulses"] = pulses([155.4, 489.8], amps=[0.412, 1.61e-8], tc8=None)
        out = run(s, "BS", ())
        self.assertEqual(row(out, "STELLAR_RESPONSE", "no separated packet")["status"], FAIL)
        self.assertNotEqual(out["label"], "STELLAR_RESPONSE")
        s["pulses"] = pulses([490.0], amps=[1e-8], tc8=None)        # a single packet, but in L: not the prompt one
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "no separated packet")["status"], FAIL)

    def test_unstable_or_incomplete_search_not_run(self):
        s = bs_sig()
        s["pulses"] = pulses([155.4], amps=[0.412], counts=[1, 2, 2], tc8=None)
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "no separated packet")["status"], NOT_RUN)
        s["pulses"] = pulses([155.4], amps=[0.412], state="FLOOR_UNKNOWN", tc8=None)
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "no separated packet")["status"], NOT_RUN)
        s["pulses"] = pulses([155.4], amps=[0.412], state="COMPLETED_REFINEMENT_ONLY", n_cand=3, tc8=None)
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "no separated packet")["status"], NOT_RUN)

    def test_unlisted_late_line(self):
        s = bs_sig()
        s["spectral"]["L2"]["peaks"].append({"omega": 0.52, "rel_power": 0.1, "line": True, "fwhm": 0.03})
        out = run(s, "BS", ())
        self.assertEqual(row(out, "STELLAR_RESPONSE", "no late spectral line")["status"], FAIL)
        self.assertNotEqual(out["label"], "STELLAR_RESPONSE")
        s = bs_sig()
        s["spectral"]["L1"]["floor_state"] = "UNQUANTIFIED"
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "no late spectral line")["status"], NOT_RUN)

    def test_uncalibrated_absence(self):
        s = bs_sig()
        for r in s["ringing"]["bs_recoverability"]:
            r.update(state="NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", A_thr_over_A_ref=None)
        out = run(s, "BS", ())
        self.assertEqual(row(out, "STELLAR_RESPONSE", "only oscillatory")["status"], NOT_RUN)
        self.assertEqual(out["label"], "INCONCLUSIVE")
        s["ringing"]["bs_recoverability"] = []
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "only oscillatory")["status"], NOT_RUN)

    def test_resolved_remainder_not_run(self):
        # the stable poles leave resolved, oscillatory (or unknown) late structure: "only the BH mode" is not shown
        for osc in (True, None):
            s = bs_sig()
            s["ringing"]["unmodelled_remainder"] = {"oscillatory": osc, "resolved_fraction": 0.2,
                                                    "max_crest_over_floor": 40.0}
            out = run(s, "BS", ())
            self.assertEqual(row(out, "STELLAR_RESPONSE", "only oscillatory")["status"], NOT_RUN, osc)
            self.assertNotEqual(out["label"], "STELLAR_RESPONSE")
        s = bs_sig()                                        # resolved but non-oscillatory (a tail): not a pole
        s["ringing"]["unmodelled_remainder"] = {"oscillatory": False, "resolved_fraction": 0.2,
                                                "max_crest_over_floor": 40.0}
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "only oscillatory")["status"], "PASS")
        s["ringing"]["unmodelled_remainder"] = {"oscillatory": None, "resolved_fraction": 0.0,
                                                "max_crest_over_floor": 3.0}
        self.assertEqual(row(run(s, "BS", ()), "STELLAR_RESPONSE", "only oscillatory")["status"], "PASS")

    def test_late_window_required(self):
        for res, want in ((None, NOT_RUN), (False, FAIL), ((True, "REFINEMENT_ONLY"), NOT_RUN)):
            s = bs_sig()
            s["windows"] = windows(L=res)
            out = run(s, "BS", ())
            self.assertEqual(row(out, "STELLAR_RESPONSE", "late residual resolved")["status"], want)
            self.assertNotEqual(out["label"], "STELLAR_RESPONSE")


class TrappedA(unittest.TestCase):                             # R3 #2, #3, #11
    def test_not_mode_dominated_is_not_run(self):
        s = weak_sig()
        s["ringing"].update(status="NOT_MODE_DOMINATED", fit_relative_residual=0.3, stable_components=[])
        out = run(s)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) ringing extraction")["status"], NOT_RUN)
        self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "not a trapped")["status"], NOT_RUN)
        self.assertNotEqual(out["label"], "WEAK_DELAYED_CORRECTION")
        s = gs_sig()                                            # components kept, extraction not mode-dominated
        s["ringing"].update(status="NOT_MODE_DOMINATED", fit_relative_residual=0.5)
        self.assertNotEqual(run(s)["label"], "TRAPPED_RESONANCE")

    def test_no_signal_on_a_quantified_floor_fails(self):
        s = weak_sig()
        s["ringing"].update(status="NO_SIGNAL", stable_components=[])
        out = run(s)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) ringing extraction")["status"], FAIL)
        self.assertEqual(out["label"], "WEAK_DELAYED_CORRECTION")
        s["ringing"]["floor_state"] = "UNQUANTIFIED"
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) ringing extraction")["status"], NOT_RUN)

    def test_ok_needs_complete_floor_and_small_fit_residual(self):
        s = gs_sig()
        s["ringing"]["floor_state"] = "REFINEMENT_ONLY"
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) ringing extraction")["status"], NOT_RUN)
        s = gs_sig()
        s["ringing"]["fit_relative_residual"] = 2 * rules.MP_FIT_RESIDUAL_MAX
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) ringing extraction")["status"], NOT_RUN)

    def test_supporting_b_alone_is_not_trapped(self):
        s = gs_sig()
        s["ringing"]["stable_components"] = [bh_comp()]
        for w in ("L", "L1", "L2"):
            s["spectral"][w]["n_peaks_associated_with_verified_modes"] = 2
        out = run(s)
        b = row(out, "TRAPPED_RESONANCE", "(b)")
        self.assertEqual((b["status"], b["role"]), (PASS, "supporting"))
        self.assertEqual(out["class_status"]["TRAPPED_RESONANCE"], FAIL)
        del s["spectral"]["L"]["n_peaks_associated_with_verified_modes"]       # missing key: never a count of 0
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(b)")["status"], NOT_RUN)
        self.assertEqual(row(run(gs_sig(), modes=()), "TRAPPED_RESONANCE", "(b)")["status"], NA)

    def test_small_share_fails(self):
        s = gs_sig()
        s["ringing"]["stable_components"][0]["amplitude_at_start_over_A_ref"] = 3e-5
        out = run(s)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) cavity poles carry")["status"], FAIL)
        self.assertEqual(out["class_status"]["TRAPPED_RESONANCE"], FAIL)

    def test_share_needs_known_uncertainty(self):
        s = gs_sig()
        s["ringing"]["stable_components"][0]["controls_state"] = "NOT_ASSESSED"
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) cavity poles carry")["status"], NOT_RUN)
        s = gs_sig()
        c = s["ringing"]["stable_components"][1]
        c["a190_re"] = ladder(c["a190_over_A_ref"][0], state="UNQUANTIFIED")
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) cavity poles carry")["status"], NOT_RUN)
        s = gs_sig()                                         # a ladder without a state is missing, never converged
        del s["ringing"]["stable_components"][1]["a190_re"]["state"]
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) cavity poles carry")["status"], NOT_RUN)
        s = gs_sig()
        s["ringing"]["stable_components"][0]["controls_state"] = "LOST_IN_CONTROL"
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) cavity poles carry")["status"], NOT_RUN)

    def test_share_rule_is_read_from_rules(self):
        with mock.patch.object(rules, "TRAPPED_MIN_SHARE", 0.95):
            self.assertEqual(row(run(gs_sig()), "TRAPPED_RESONANCE", "(a) cavity poles carry")["status"], FAIL)

    def test_unknown_pole_is_not_a_failed_pole(self):
        for kw in ({"matched_mode": {"branch_id": "m0", "state": "SEEN_UNQUANTIFIED"}},
                   {"matched_mode": {"branch_id": "m0", "state": "TENSION"}, "cavity_pole": None},
                   {"cavity_pole": None}):
            s = weak_sig()
            s["ringing"]["stable_components"][0].update(kw)
            out = run(s)
            self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) stable late components")["status"], NOT_RUN, kw)
            self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "not a trapped")["status"], NOT_RUN, kw)
            self.assertNotEqual(out["label"], "WEAK_DELAYED_CORRECTION", kw)
        s = weak_sig()                                           # comparison row only (older component shape)
        s["ringing"]["mode_comparison"] = [{"state": "SEEN_UNQUANTIFIED", "component": [0.52, -0.05]}]
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "(a) stable late components")["status"], NOT_RUN)


class QHLoop(unittest.TestCase):                               # R3 new issue: QH (a) below CAVITY_Q_MIN
    def test_low_q_is_not_run(self):
        out = run(qh_sig(), "QH", ())
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a)")["status"], NOT_RUN)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(b)")["status"], NA)
        self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "not a trapped")["status"], NOT_RUN)
        self.assertEqual(out["label"], "INCONCLUSIVE")
        self.assertTrue(out["reason"].startswith("UNDETERMINED"))

    def test_valid_expansion_decides(self):
        out = run(qh_sig(absL=0.99), "QH", ())
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a)")["status"], PASS)
        self.assertEqual(out["label"], "TRAPPED_RESONANCE")

    def test_no_measured_carrier(self):
        s = qh_sig(absL=0.99)
        for w in ("L", "L1", "L2"):
            s["spectral"][w]["peaks"] = []
        self.assertEqual(row(run(s, "QH", ()), "TRAPPED_RESONANCE", "(a)")["status"], NOT_RUN)


class EchoTrainAndOnset(unittest.TestCase):                    # R3 #7, #8, #12, #16, #17, #18, NA rows
    def test_clean_and_nrd_cannot_both_pass(self):
        s = train(gs_sig())
        s["windows"] = windows(resolved=False)
        for w in ("L", "L1", "L2"):
            s["spectral"][w]["peaks"] = []
        out = run(s)
        self.assertEqual(out["label"], "CLEAN_ECHO_TRAIN")
        self.assertEqual(out["class_status"]["NO_RESOLVED_DEVIATION"], FAIL)
        self.assertEqual(row(out, "NO_RESOLVED_DEVIATION", "no packet")["status"], FAIL)

    def test_nrd_reads_every_window(self):
        s = gs_sig()
        s["windows"] = windows(resolved=False, L2=True)
        s["pulses"] = pulses([])
        for w in ("L", "L1", "L2"):
            s["spectral"][w]["peaks"] = []
        self.assertEqual(row(run(s), "NO_RESOLVED_DEVIATION", "every window")["status"], FAIL)
        s["windows"] = windows(resolved=False, L1=None)
        self.assertEqual(row(run(s), "NO_RESOLVED_DEVIATION", "every window")["status"], NOT_RUN)
        s["windows"] = windows(resolved=False)
        self.assertEqual(run(s)["label"], "NO_RESOLVED_DEVIATION")
        s["pulses"] = pulses([], counts=[0, 1, 0])
        self.assertEqual(row(run(s), "NO_RESOLVED_DEVIATION", "no packet")["status"], NOT_RUN)

    def test_unstable_counts_are_not_negative_evidence(self):
        out = run(train(gs_sig(), counts=[3, 3, 4]))
        self.assertEqual(row(out, "CLEAN_ECHO_TRAIN", "count stable")["status"], FAIL)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "no echo train")["status"], NOT_RUN)
        self.assertEqual(out["label"], "INCONCLUSIVE")

    def test_unknown_widths_are_not_negative_evidence(self):
        s = train(gs_sig())
        s["pulses"]["pulse_like"] = None
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "no echo train")["status"], NOT_RUN)
        s["pulses"]["pulse_like"] = False
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "no echo train")["status"], PASS)

    def test_loop_only_failure_is_a_conflict(self):
        out = run(train(gs_sig(), loop="FAIL"))
        self.assertEqual(out["label"], "INCONCLUSIVE")
        self.assertTrue(out["reason"].startswith("CONFLICTING") and "loop-delay" in out["reason"], out["reason"])
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "no echo train")["status"], NOT_RUN)

    def test_zero_packets(self):
        s = gs_sig()
        s["pulses"] = pulses([])
        out = run(s)
        self.assertEqual(row(out, "CLEAN_ECHO_TRAIN", "count stable")["status"], NOT_RUN)   # never vacuously stable
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "first feature")["status"], PASS)    # PRE_ONSET NOT_RAISED
        s["warnings"]["PRE_ONSET"]["state"] = "RAISED"
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "first feature")["status"], NOT_RUN)
        s["warnings"]["PRE_ONSET"]["state"] = "NOT_RUN"
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "first feature")["status"], NOT_RUN)
        w = weak_sig()
        w["pulses"] = pulses([])
        out = run(w)
        self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "first packet")["status"], FAIL)
        self.assertNotEqual(out["label"], "WEAK_DELAYED_CORRECTION")

    def test_pre_onset_gates_onset_rows(self):
        for st, want in (("CONFIRMED", FAIL), ("RAISED", NOT_RUN)):
            s = gs_sig()
            s["warnings"]["PRE_ONSET"]["state"] = st
            out = run(s)
            self.assertEqual(row(out, "TRAPPED_RESONANCE", "first feature")["status"], want)
            self.assertNotEqual(out["label"], "TRAPPED_RESONANCE")
            w = weak_sig()
            w["warnings"]["PRE_ONSET"]["state"] = st
            out = run(w)
            self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "first packet")["status"], want)
            self.assertNotEqual(out["label"], "WEAK_DELAYED_CORRECTION")
            c = train(gs_sig())
            c["warnings"]["PRE_ONSET"]["state"] = st
            self.assertNotEqual(run(c)["label"], "CLEAN_ECHO_TRAIN")

    def test_bh_deficit_raised_gates_late_rows(self):
        for s, cls in ((gs_sig(), "TRAPPED_RESONANCE"), (weak_sig(), "WEAK_DELAYED_CORRECTION")):
            s["warnings"]["BH_DEFICIT_L"]["state"] = "RAISED"
            out = run(s)
            self.assertEqual(row(out, cls, "late residual resolved" if cls[0] == "T" else "residual resolved in L")
                             ["status"], NOT_RUN)
            self.assertNotEqual(out["label"], cls)

    def test_refinement_only_window(self):
        s = gs_sig()
        s["windows"] = windows(L=(True, "REFINEMENT_ONLY"))
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "late residual resolved")["status"], NOT_RUN)
        s["windows"] = windows(L=(False, "REFINEMENT_ONLY"))
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "late residual resolved")["status"], FAIL)

    def test_refinement_only_pulse_search(self):
        s = train(gs_sig())
        s["pulses"]["search_state"] = "COMPLETED_REFINEMENT_ONLY"
        out = run(s)
        self.assertEqual(row(out, "CLEAN_ECHO_TRAIN", ">= 3")["status"], NOT_RUN)
        self.assertNotEqual(out["label"], "CLEAN_ECHO_TRAIN")
        g = gs_sig()
        g["pulses"]["search_state"] = "COMPLETED_REFINEMENT_ONLY"
        out = run(g)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "no echo train")["status"], PASS)   # 1 candidate: bounded
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "first feature")["status"], NOT_RUN)  # packet not established
        g["pulses"]["n_candidates"] = 4                       # a higher floor could un-merge up to 4 packets
        self.assertEqual(row(run(g), "TRAPPED_RESONANCE", "no echo train")["status"], NOT_RUN)


class LeakageLimitedSearch(unittest.TestCase):                 # realized limitation: a rejected crest maximum
    """A maximum the support test rejected (pulses: sensitivity_state LEAKAGE_LIMITED) may be a packet: a count
    bound counts it, a zero count is not 'no packet', spacing scatter and a pulse-like verdict decide nothing, and
    'not pulse-like' stands.  An unrecorded number of rejections leaves every bound open."""

    @staticmethod
    def leaky(s, rejected=(0, 1, 0)):
        s["pulses"].update(sensitivity_state="LEAKAGE_LIMITED",
                           n_rejected_hilbert_leakage=None if rejected is None else list(rejected))
        return s

    def test_count_bounds_count_rejected_maxima(self):
        pk = classify._Packets(self.leaky(gs_sig())["pulses"])           # one packet, one rejected maximum
        self.assertIsNone(pk.at_most(1))
        self.assertIs(pk.at_most(2), True)
        self.assertIs(pk.at_least(1), True)                              # a found packet stands
        pk = classify._Packets(self.leaky(gs_sig(), None)["pulses"])
        self.assertIsNone(pk.at_most(5))                                 # unknown, never zero
        pk = classify._Packets(gs_sig()["pulses"])                       # floor-limited: as before
        self.assertIs(pk.at_most(1), True)

    def test_zero_accepted_packets_are_not_no_packet(self):
        s = gs_sig()
        s["pulses"] = pulses([])
        self.assertIs(classify._Packets(s["pulses"]).zero, True)
        self.leaky(s)
        self.assertIs(classify._Packets(s["pulses"]).zero, False)
        out = run(s)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "first feature")["status"], NOT_RUN)
        self.assertNotEqual(row(out, "NO_RESOLVED_DEVIATION", "no packet")["status"], PASS)

    def test_trapped_needs_the_bound_with_rejected_maxima(self):
        out = run(self.leaky(gs_sig(), (0, 2, 0)))                       # 1 packet + 2 possible: 3 may be a train
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "no echo train")["status"], NOT_RUN)
        self.assertNotEqual(out["label"], "TRAPPED_RESONANCE")
        for rej in ((0, 1, 0), (0, 0, 0)):                               # at most 2 even with the rejected ones
            out = run(self.leaky(gs_sig(), rej))
            self.assertEqual(row(out, "TRAPPED_RESONANCE", "no echo train")["status"], PASS)

    def test_irregular_spacing_is_no_negative_evidence_with_rejected_maxima(self):
        s = train(gs_sig())
        s["pulses"]["spacing_scatter"], s["pulses"]["pulse_like"] = 0.6, True
        self.assertEqual(row(run(s), "TRAPPED_RESONANCE", "no echo train")["status"], PASS)     # floor-limited
        self.assertEqual(row(run(self.leaky(s)), "TRAPPED_RESONANCE", "no echo train")["status"], NOT_RUN)

    def test_scatter_and_pulse_like_decide_nothing_with_rejected_maxima(self):
        out = run(self.leaky(train(gs_sig())))
        self.assertEqual(row(out, "CLEAN_ECHO_TRAIN", "spacing scatter")["status"], NOT_RUN)
        self.assertEqual(row(out, "CLEAN_ECHO_TRAIN", "pulse-like")["status"], NOT_RUN)
        self.assertNotEqual(out["label"], "CLEAN_ECHO_TRAIN")
        s = self.leaky(train(gs_sig()))
        s["pulses"]["pulse_like"] = False                                # 'not pulse-like' stands
        self.assertEqual(row(run(s), "CLEAN_ECHO_TRAIN", "pulse-like")["status"], FAIL)


class Weak(unittest.TestCase):                                 # R3 #13, #14
    def test_amplitude_includes_packets(self):
        s = weak_sig()
        s["amplitudes"]["A_res_L"]["value"] = 0.008
        s["pulses"] = pulses([150.0], amps=[0.30])
        out = run(s)
        self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")["status"], FAIL)
        self.assertNotEqual(out["label"], "WEAK_DELAYED_CORRECTION")

    def test_amplitude_terms_need_uncertainties(self):
        self.assertEqual(row(run(weak_sig()), "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")["status"], PASS)
        s = weak_sig()
        s["pulses"]["controls"]["sum_rel_da"] = [None]
        self.assertEqual(row(run(s), "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")["status"], NOT_RUN)
        s = weak_sig()                                          # a packet's method term unknown (as atlas._amp_terms)
        s["pulses"]["pulses"][0]["sigma_method_amplitude_over_A_ref"] = None
        self.assertEqual(row(run(s), "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")["status"], NOT_RUN)
        s = weak_sig()                                          # t_c(8) < 190 M: A_res_PR is a late term
        s["amplitudes"]["A_res_PR"].update(controls_state="LOST_IN_CONTROL", sigma_controls=None)
        self.assertEqual(row(run(s), "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")["status"], NOT_RUN)
        for key in ("controls_state", "interp_state"):          # each term of every measure is needed
            s = weak_sig()
            s["amplitudes"]["A_res_L"][key] = "NOT_ASSESSED"
            self.assertEqual(row(run(s), "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")["status"], NOT_RUN, key)
        s = weak_sig()                       # a record without per-measure terms: its interpolation term is unknown
        s["amplitudes"]["A_res_L"] = {"value": 0.005, "state": "CONVERGED", "sigma_num": 1e-6,
                                      "levels": [0.005, 0.005, 0.005]}
        self.assertEqual(row(run(s), "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")["status"], NOT_RUN)

    def test_count_must_be_stable(self):
        s = qh_sig(absL=0.0065)
        s["pulses"] = pulses([324.7, 404.8, 484.9], amps=[1e-3, 1e-4, 1e-5], counts=[3, 2, 2], tc8=198.0)
        out = run(s, "QH", ())
        self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "at most two")["status"], NOT_RUN)
        s["pulses"]["count_per_level"] = [3, 3, 3]
        self.assertEqual(row(run(s, "QH", ()), "WEAK_DELAYED_CORRECTION", "at most two")["status"], FAIL)


class LabelsAndLifetime(unittest.TestCase):
    def test_two_passing_classes_conflict(self):
        with mock.patch.object(classify, "class_status", lambda table: PASS):
            out = run(gs_sig())
        self.assertEqual(out["label"], "INCONCLUSIVE")
        self.assertTrue(out["reason"].startswith("CONFLICTING"))
        self.assertEqual(len(out["conflicting_classes"]), 5)

    def test_no_class(self):
        s = bs_sig()
        s["pulses"] = pulses([155.4, 489.8], amps=[0.412, 1.61e-8], tc8=None)
        out = run(s, "BS", ())
        self.assertEqual((out["label"], out["reason"][:8]), ("INCONCLUSIVE", "NO_CLASS"))

    def test_lifetime_qualifier(self):
        t = run(gs_sig())["trapping"]
        self.assertEqual(t["lifetime_state"], "SHORT_LIVED")
        self.assertTrue(t["qualifier"].startswith("short-lived ("))
        s = gs_sig()
        s["ringing"]["stable_components"][0].update(omega=[0.4404, -0.02], decay_time=50.0, im=ladder(-0.02))
        self.assertEqual(run(s)["trapping"]["lifetime_state"], "LONG_LIVED")
        s["ringing"]["stable_components"][0]["im"] = ladder(-0.02, state="UNQUANTIFIED")   # never long or short
        self.assertEqual(run(s)["trapping"]["lifetime_state"], "UNQUANTIFIED")
        s = gs_sig()
        s["ringing"]["stable_components"][0]["controls_state"] = "NOT_ASSESSED"
        self.assertEqual(run(s)["trapping"]["lifetime_state"], "UNQUANTIFIED")
        s = gs_sig()
        c = s["ringing"]["stable_components"][0]
        c.update(omega=[0.4404, -abs(BH[1]) / 2.0], decay_time=2.0 / abs(BH[1]), im=ladder(-abs(BH[1]) / 2.0, 1e-3))
        self.assertEqual(run(s)["trapping"]["lifetime_state"], "UNRESOLVED")


# ------------------------------------------------------------------ warnings_: synthetic entries
DT = 0.1
T = np.arange(0.0, 520.0 + DT / 2, DT)
BH_WAVE = np.where(T > 140, np.exp(-0.089 * (T - 140)) * np.cos(0.3737 * (T - 140)), 0.0) + np.exp(-((T - 145) / 4) ** 2)


def levels(y, s, eps=1e-9):
    """Three levels converging at order 2 (differences 4x smaller per level) towards y."""
    return [y + eps * 4.0 ** (-k) * s for k in range(3)]


def wave_entry(eco_levels, bh_levels, controls="ASSESSED", res_levels=None):
    z = np.zeros_like(T)
    cs = (ControlSet("ASSESSED", "synthetic", [ControlWave("ce", "eco", 1.0, "x_fine", "v", "f", z),
                                               ControlWave("cb", "bh", -1.0, "y_fine", "v", "f", z)])
          if controls == "ASSESSED" else ControlSet("NOT_ASSESSED", "synthetic: none"))
    res = res_levels or [a - b for a, b in zip(eco_levels, bh_levels)]
    return SimpleNamespace(t=T, eco=eco_levels, bh=bh_levels, res=res, declared_order={"residual": 2.0, "eco": 2.0, "bh": 2.0},
                           residual_source="DIFFERENCE", library_windows={}, controls_override=cs,
                           _numerics_cache={"interp_signed": {"res": z, "eco": z, "bh": z}})


def removal_entry(**kw):
    """psi_ECO = 0.02 psi_BH: the residual is pure removal of the BH response (kappa = 0.02)."""
    return wave_entry(levels(0.02 * BH_WAVE, np.sin(0.05 * T)), levels(BH_WAVE, np.cos(0.07 * T)), **kw)


class BHDeficitEntries(unittest.TestCase):                     # R3 #5 (independent re-check)
    def test_complete_removal_confirmed(self):
        d = warn.bh_deficit(removal_entry(), "L")
        self.assertEqual(d["floor"]["state"], "COMPLETE")
        self.assertEqual(d["state"], "CONFIRMED", d["reason"])
        self.assertGreater(d["f_0_uncertainty"], 0.0)                         # never a zero uncertainty

    def test_refinement_only_trigger_not_run(self):
        d = warn.bh_deficit(removal_entry(controls="NOT_ASSESSED"), "L")
        self.assertEqual(d["floor"]["state"], "REFINEMENT_ONLY")
        self.assertEqual(d["state"], "NOT_RUN", d["reason"])

    def test_identical_levels_not_run(self):
        e = wave_entry([0.02 * BH_WAVE] * 3, [BH_WAVE] * 3)
        self.assertEqual(warn.bh_deficit(e, "L")["state"], "NOT_RUN")

    def test_non_finite_level_not_run(self):
        e = removal_entry()
        e.res[2] = e.res[2].copy()
        e.res[2][int(300 / DT)] = np.nan
        d = warn.bh_deficit(e, "L")
        self.assertEqual(d["state"], "NOT_RUN", d["reason"])


class FakeEv(SimpleNamespace):
    @property
    def quantified(self):
        return self.state in ("COMPLETE", "REFINEMENT_ONLY")


N_L = int(((T >= 190) & (T <= 500)).sum())


def fake_windows(res_state="COMPLETE", resolved=True, e_l2=1e-4, eco_state="COMPLETE", bh_state="COMPLETE",
                 pr_state="COMPLETE", e_rms=None):
    def we(entry, name, bounds=None, signal="res"):
        if signal == "res":
            er = e_l2 / math.sqrt(N_L) if e_rms is None else e_rms
            return FakeEv(state=res_state, e_rms=er if res_state != "UNQUANTIFIED" else None, signal_rms=1.0 / math.sqrt(N_L),
                          resolved=None if res_state == "UNQUANTIFIED" else resolved)
        st = {"eco": eco_state, "bh": pr_state if name == "PR" else bh_state}[signal]
        return FakeEv(state=st, e_rms=None if st == "UNQUANTIFIED" else 1e-9, signal_rms=1.0, resolved=True)
    return we


def fake_levels(f0s, fes=(0.0, 0.0, 0.0), kappa=0.3):
    def dl(entry, m, level):
        f0, fe = f0s[level], fes[level]
        return {"kappa": kappa, "f_0": f0, "c_0": -0.7, "remainder_fraction": None if f0 is None else 1 - f0,
                "f_E_of_remainder": fe, "f_E_whole": None if f0 is None else fe * (1 - f0), "best_delay": 150.0,
                "remainder_rms": 1e-3, "r_l2": 1.0, "b_l2": 1.0, "copy_l2": 1.0}
    return dl


def deficit(f0s, fes=(0.0, 0.0, 0.0), kappa=0.3, **kw):
    e = SimpleNamespace(t=T, declared_order={"residual": 2.0})
    with mock.patch.object(warn, "window_evidence", fake_windows(**kw)), \
            mock.patch.object(warn, "_deficit_level", fake_levels(f0s, fes, kappa)):
        return warn.bh_deficit(e, "L")


class BHDeficitDecisions(unittest.TestCase):                   # monkeypatched evidence
    def test_trigger_needs_complete_floors(self):
        self.assertEqual(deficit([0.9, 0.94, 0.95], res_state="REFINEMENT_ONLY")["state"], "NOT_RUN")
        self.assertEqual(deficit([0.9, 0.94, 0.95], bh_state="REFINEMENT_ONLY")["state"], "NOT_RUN")
        self.assertEqual(deficit([0.9, 0.94, 0.95], res_state="REFINEMENT_ONLY", resolved=False)["state"], "NOT_RAISED")
        self.assertEqual(deficit([0.9, 0.94, 0.95], kappa=1.2, res_state="REFINEMENT_ONLY")["state"], "NOT_RAISED")
        self.assertEqual(deficit([0.9, 0.94, 0.95], eco_state="UNQUANTIFIED")["state"], "NOT_RUN")
        self.assertEqual(deficit([0.9, 0.94, 0.95], res_state="UNQUANTIFIED")["state"], "NOT_RUN")
        self.assertEqual(deficit([0.9, 0.94, 0.95], e_rms=float("nan"))["state"], "NOT_RUN")

    def test_confirmed_needs_margin_and_every_level(self):
        self.assertEqual(deficit([0.90, 0.94, 0.95])["state"], "CONFIRMED")
        self.assertEqual(deficit([0.40, 0.90, 0.92])["state"], "RAISED")               # levels disagree
        self.assertEqual(deficit([0.56, 0.52, 0.51])["state"], "RAISED")               # within K_SIG sigma
        self.assertEqual(deficit([0.9, 0.9, 0.9], e_l2=0.2)["state"], "RAISED")        # floor term decides
        d = deficit([0.9, 0.9, 0.9])                                                   # levels agree to roundoff
        self.assertEqual(d["state"], "CONFIRMED")
        self.assertAlmostEqual(d["f_0_uncertainty"], d["f_0_floor_term"])
        self.assertGreater(d["f_0_uncertainty"], 0.0)

    def test_cleared_needs_quantified_copy(self):
        self.assertEqual(deficit([0.1, 0.1, 0.1], fes=[0.9, 0.9, 0.9])["state"], "CLEARED")
        self.assertEqual(deficit([0.1, 0.1, 0.1], fes=[0.9, 0.9, 0.9], pr_state="REFINEMENT_ONLY")["state"], "RAISED")
        self.assertEqual(deficit([0.1, 0.1, 0.1], fes=[0.9, 0.5, 0.9])["state"], "RAISED")
        self.assertEqual(deficit([0.1, 0.1, 0.1], fes=[0.3, 0.3, 0.3])["state"], "RAISED")


def onset_levels(limit_amp, eps, s_shape=None):
    m = (T >= 100.0) & (T < 130.0)
    lim = limit_amp * np.sin(0.4 * T) * m
    s = (np.cos(0.3 * T) if s_shape is None else s_shape) * m
    return [lim + eps * 4.0 ** (-k) * s for k in range(3)]


def pre(res, state="COMPLETE", e_rms=1e-5, snr=None):
    e = SimpleNamespace(t=T, res=res, declared_order={"residual": 2.0})
    rms = float(np.sqrt(np.mean(res[2][(T >= 100) & (T < 130)] ** 2)))
    ev = FakeEv(state=state, e_rms=e_rms, snr_num=rms / e_rms if snr is None else snr)
    with mock.patch.object(warn, "causal_onset", lambda entry, n=8: 130.0), \
            mock.patch.object(warn, "window_evidence", lambda *a, **k: ev):
        return warn.pre_onset(e)


class PreOnset(unittest.TestCase):                             # R3 #6 (independent re-check)
    def test_confirmed_only_on_complete_floor(self):
        res = onset_levels(1e-3, 1e-4)
        self.assertEqual(pre(res)["state"], "CONFIRMED")
        self.assertEqual(pre(res, state="REFINEMENT_ONLY")["state"], "NOT_RUN")

    def test_cleared_stands_on_refinement_only(self):
        res = onset_levels(0.0, 1e-4)                 # limit zero: the residual is discretisation error
        self.assertEqual(pre(res, e_rms=1e-6)["state"], "CLEARED")
        self.assertEqual(pre(res, e_rms=1e-6, state="REFINEMENT_ONLY")["state"], "CLEARED")

    def test_unconverged_levels(self):
        rng = np.random.default_rng(1)
        m = (T >= 100) & (T < 130)
        res = [rng.normal(size=T.size) * 1e-3 * m for _ in range(3)]
        self.assertEqual(pre(res)["state"], "RAISED")
        self.assertEqual(pre(res, state="REFINEMENT_ONLY")["state"], "NOT_RUN")

    def test_unknown_floor_is_never_not_raised(self):
        res = onset_levels(1e-3, 1e-4)
        self.assertEqual(pre(res, snr=float("nan"))["state"], "NOT_RUN")
        self.assertEqual(pre(res, state="UNQUANTIFIED")["state"], "NOT_RUN")
        self.assertEqual(pre(res, e_rms=1.0, snr=0.5)["state"], "NOT_RAISED")
        with mock.patch.object(rules, "PRE_ONSET_TRIGGER_SNR", 1e9):          # the trigger is the registered rule
            self.assertEqual(pre(res)["state"], "NOT_RAISED")


if __name__ == "__main__":
    unittest.main()
