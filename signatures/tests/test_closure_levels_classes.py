"""classify.py under the refinement-levels rule (evidence.decide).  A NON_ASYMPTOTIC sigma_num is a descriptive level
spread: it stays in the records and never enters a decision as an uncertainty.  Per converted site (the cavity-pole
reading and the amplitude share of TRAPPED (a), the lifetime qualifier, the late amplitude terms of
WEAK_DELAYED_CORRECTION, and the BH-likeness that STELLAR's only-BH row and TRAPPED (a) read):

(a) a descriptive spread that used to decide (it widened a margin into an indecision or a failure) no longer does,
    and its size never matters: the three refinement levels decide, with the other terms alone;
(b) a negligible spread gives the previous decision, now through the levels;
(c) an outcome that changes with resolution decides nothing;
(d) an UNQUANTIFIED or missing ladder, missing levels, or an unknown other term decides nothing;
(e) all-CONVERGED inputs decide exactly as before (checked against a reference copy of the previous rule).

Synthetic inputs only (the shapes ringing, measures and pulses write); no stored result is read.
"""
import copy
import math
import random
import unittest
from types import SimpleNamespace

from eco_signatures import classify, ringing, rules
from eco_signatures import evidence as ev

PASS, FAIL, NOT_RUN = "PASS", "FAIL", "NOT_RUN"
LONG, SHORT, UNRES, UNQ = "LONG_LIVED", "SHORT_LIVED", "UNRESOLVED", "UNQUANTIFIED"
BELOW, NOT_BELOW, STRADDLES = classify.BELOW, classify.NOT_BELOW, classify.STRADDLES
K, W, F, TAU = rules.K_SIG, rules.WEAK_AMPLITUDE, rules.LONG_LIVED_FACTOR, classify.TAU_BH
BH = (0.3736716844, -0.0889623157)
PHASE = 0.4                                           # phase of every synthetic a(190)


# ------------------------------------------------------------------ synthetic ladders and records
def lad(levels, state, sigma=None):
    """A scalar ladder (evidence.ScalarEvidence.as_dict shape) on (coarse, medium, fine).  ``sigma`` defaults to the
    level spread max(d_cm, d_mf), the NON_ASYMPTOTIC rule (a descriptive spread)."""
    c, m, f = levels
    if sigma is None and state != "UNQUANTIFIED":
        sigma = max(abs(c - m), abs(m - f))
    return {"state": state, "sigma_num": None if state == "UNQUANTIFIED" else sigma, "levels": list(levels),
            "p_obs": 2.0 if state == "CONVERGED" else None, "reason": "synthetic",
            "sigma_kind": ev.SIGMA_KIND.get(state)}


def conv(v, sigma=1e-9):
    """CONVERGED at order 2 onto v (d_cm = 9.6 sigma, d_mf = 2.4 sigma: 1.25 d_mf / 3 = sigma)."""
    return lad([v + 12.0 * sigma, v + 2.4 * sigma, v], "CONVERGED", sigma)


def comp(amps, pole, bh=False, state="NON_ASYMPTOTIC", sigma=None, ref_sigma=1e-9, method=(1e-9, 1e-9),
         controls=(1e-10, 1e-10), cstate="ASSESSED", omega=(0.44, -0.06), **kw):
    """A stable oscillatory component.  |a(190)| is ``amps`` on (coarse, medium, fine) with a(190) at PHASE (Re and Im
    ladders in ``state`` with spread ``sigma``), or a float: CONVERGED onto it (estimate ``ref_sigma``)."""
    if isinstance(amps, (int, float)):
        a = float(amps)
        re, im = conv(a * math.cos(PHASE), ref_sigma), conv(a * math.sin(PHASE), ref_sigma)
    else:
        a = amps[2]
        re = lad([x * math.cos(PHASE) for x in amps], state, sigma)
        im = lad([x * math.sin(PHASE) for x in amps], state, sigma)
    c = {"omega": list(omega), "amplitude_at_start_over_A_ref": a, "decay_time": 1 / abs(omega[1]),
         "a190_over_A_ref": [a * math.cos(PHASE), a * math.sin(PHASE)], "a190_re": re, "a190_im": im,
         "a190_sigma_method": list(method), "sigma_controls_a190": list(controls), "controls_state": cstate,
         "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0],
         "re": conv(omega[0]), "im": conv(omega[1]), "sigma_method_re": 1e-9, "sigma_method_im": 1e-9,
         "sigma_controls_re": 1e-11, "sigma_controls_im": 1e-11, "non_oscillatory": False, "bh_qnm_like": bh,
         "cavity_pole": pole, "matched_mode": None}
    c.update(kw)
    return c


def measure(levels, state="NON_ASYMPTOTIC", sigma=None, controls=1e-9, interp=1e-10, cstate="ASSESSED",
            istate="ASSESSED"):
    """An amplitude measure (measures.per_level shape); a float ``levels`` is CONVERGED onto it (estimate 1e-9)."""
    lv = conv(float(levels)) if isinstance(levels, (int, float)) else lad(levels, state, sigma)
    c, i = (controls if cstate == "ASSESSED" else None), (interp if istate == "ASSESSED" else None)
    missing = [k for k, s in (("controls", cstate), ("interpolation", istate)) if s != "ASSESSED"]
    return {**lv, "value": lv["levels"][2], "sigma_controls": c, "controls_state": cstate, "sigma_interp": i,
            "interp_state": istate, "missing": missing,
            "basis": "UNQUANTIFIED" if lv["sigma_num"] is None else ("REFINEMENT_ONLY" if missing else "COMPLETE"),
            "sigma_total": ev.combine(lv["sigma_num"], *[x for x in (c, i) if x is not None])}


def windows():
    return {w: {"state": "COMPLETE", "resolved": True, "snr_num": 1e4} for w in ("P", "R", "PR", "L", "L1", "L2", "F")}


def spectral():
    one = lambda: {"floor_state": "COMPLETE", "taper_fwhm": 0.02, "n_peaks_associated_with_verified_modes": 1,
                   "peaks": [{"omega": 0.4372, "rel_power": 1.0, "line": True, "fwhm": 0.05, "width_state": "RESOLVED",
                              "floor": 1e-12}]}
    return {w: one() for w in ("L", "L1", "L2")}


def packets(amps=(0.005,), a_levels=None, rel=1e-6, meth=1e-7):
    """Separated packets after t_c(8) = 121.4 M, count stable on every level; ``a_levels`` (ladders) default to
    CONVERGED onto ``amps``; ``meth`` the method term (|analytic - crest envelope| amplitude) of each."""
    times = [172.7 + 40.0 * i for i in range(len(amps))]
    a_levels = a_levels or [conv(a) for a in amps]
    n = len(amps)
    return {"search_state": "COMPLETED", "n_separated": n, "n_candidates": n, "count_per_level": [n] * 3,
            "count_stable_across_levels": True, "pulse_like": None, "spacing_scatter": None,
            "first_pulse_after_onset": True, "t_onset_reference": 121.4, "search_window": [100.0, 505.0],
            "pulses": [{"t": t, "amplitude_over_A_ref": lv["levels"][2], "fwhm": 5.0, "a_levels": lv,
                        "sigma_method_amplitude_over_A_ref": meth} for t, lv in zip(times, a_levels)],
            "controls": {"state": "ASSESSED", "sum_rel_da": [rel] * n, "per_control": []},
            "interpolation": {"state": "ASSESSED", "rel_da": [0.0] * n, "abs_dt": [0.0] * n}}


def weak_sig(**amps):
    """GS-like weak delayed correction: the only non-BH component is not a cavity pole (TRAPPED (a) FAIL), every late
    amplitude term small (A_res_L, A_res_PR: t_c(8) < 190 M, one packet) -> WEAK_DELAYED_CORRECTION."""
    am = {"A_res_L": measure(0.005), "A_res_PR": measure(0.004)}
    am.update(amps)
    return {"windows": windows(), "amplitudes": am, "onset": {"t_c": {"4": 130.0, "6": 126.0, "8": 121.4}},
            "ringing": {"status": "OK", "floor_state": "COMPLETE", "fit_relative_residual": 5e-11,
                        "mode_comparison": [],
                        "stable_components": [comp(0.004, False, omega=(0.52, -0.05)),
                                              comp(0.003, False, bh=True, omega=BH)]},
            "spectral": spectral(), "pulses": packets(),
            "warnings": {"BH_DEFICIT_L": {"state": "NOT_RAISED"}, "PRE_ONSET": {"state": "NOT_RAISED"}},
            "loop_delay_test": None}


def trapped_sig(cavity=None, bh_like=None):
    """GS 0.44-like: a verified cavity pole carrying most of the late ringing beside the BH-like component."""
    s = weak_sig(A_res_L=measure(0.098), A_res_PR=measure(0.19))
    s["pulses"] = packets((0.19,))
    s["ringing"]["stable_components"] = [
        cavity or comp(0.1157, True, omega=(0.4404, -0.0636), matched_mode={"branch_id": "m0", "state": "CONSISTENT"}),
        bh_like or comp(0.0304, False, bh=True, omega=BH)]
    return s


def run(s, model="GS", modes=("m0",)):
    return classify.classify(SimpleNamespace(model=model, usable_for_claims=True, reasons=[], modes=list(modes)), s)


def row(out, cls, prefix):
    hits = [c for c in out["tables"][cls] if c["criterion"].startswith(prefix)]
    assert len(hits) == 1, (cls, prefix)
    return hits[0]


def near_boundary(*margins, scale=1.0) -> bool:
    """A reference/new comparison too close to a threshold for floating-point summation order to be irrelevant."""
    return any(abs(m) <= 1e-9 * max(1.0, scale) for m in margins)


# ------------------------------------------------------------------ reference copies of the previous rule
def old_share(osc, poles):
    """The share decision before the levels rule: every a(190) sigma_num added as an uncertainty, whatever its state."""
    amp = [c["amplitude_at_start_over_A_ref"] for c in osc]
    sig = []
    for c in osc:
        m = c["a190_sigma_method"]
        k = c["sigma_controls_a190"] if c["controls_state"] == "ASSESSED" else (None, None)
        sig.append(ev.combine(c["a190_re"]["sigma_num"], c["a190_im"]["sigma_num"], m[0], m[1], k[0], k[1]))
    if any(s is None for s in sig):
        return NOT_RUN, None
    D = float(sum(amp))
    part = lambda xs, want: float(sum(x for x, p in zip(xs, poles) if p is want))
    N, U = part(amp, True), part(amp, None)
    dN, dU, dR = part(sig, True), part(sig, None), part(sig, False)
    u_lo = ((D - N) * dN + N * (dU + dR)) / D ** 2
    u_hi = ((D - N - U) * (dN + dU) + (N + U) * dR) / D ** 2
    if N / D - K * u_lo >= rules.TRAPPED_MIN_SHARE:
        return PASS, u_lo
    if (N + U) / D + K * u_hi < rules.TRAPPED_MIN_SHARE:
        return FAIL, u_lo
    return NOT_RUN, u_lo


def old_lifetime(c):
    """The lifetime qualifier before the levels rule (its Im sigma_num added whatever its state)."""
    im, ratio = c["omega"][1], c["decay_time"] / TAU
    s_im = ev.combine((c.get("im") or {}).get("sigma_num"), c.get("sigma_method_im"),
                      c.get("sigma_controls_im") if c.get("controls_state") == "ASSESSED" else None)
    if s_im is None:
        return UNQ, None
    s = s_im / (im * im) / TAU
    return (LONG if ratio - K * s >= F else SHORT if ratio + K * s < F else UNRES), s


def old_term(value, sigma):
    """A late amplitude term before the levels rule: sigma = the record's complete sigma (refinement of any state);
    a straddle, and a fine value at or above W whatever its sigma, used to FAIL the class."""
    if value >= W or (sigma is not None and value + K * sigma >= W):
        return NOT_BELOW
    return None if sigma is None else BELOW


def sym_term(value, sigma):
    """The symmetric rule on one estimate: BELOW / NOT_BELOW (decisively) / STRADDLES; None for an unknown sigma."""
    if sigma is None:
        return None
    return BELOW if value + K * sigma < W else (NOT_BELOW if value - K * sigma >= W else STRADDLES)


# ------------------------------------------------------------------ TRAPPED (a): cavity-pole reading
class CavityPoleReading(unittest.TestCase):
    """The comparisons are decided upstream (ringing.compare_with_modes, rootcheck.check_component) under the same
    rule; classify reads their states.  A comparison that changes with resolution is an unknown pole, exactly like
    an unquantified one, whatever flag the record carries."""

    def test_a_comparison_that_changes_with_resolution_is_an_unknown_pole(self):
        for kw in ({"matched_mode": {"branch_id": "m0", "state": "SEEN_LEVEL_DEPENDENT"}},
                   {"matched_mode": {"branch_id": "m0", "state": "SEEN_UNQUANTIFIED"}},
                   {"root_check": {"state": "ROOT_FOUND_LEVEL_DEPENDENT"}},
                   {"root_check": {"state": "ROOT_FOUND_COMPARISON_UNQUANTIFIED"}}):
            for flag in (False, None):                                 # a stale flag False is not 'not a pole'
                c = comp(0.004, flag, omega=(0.52, -0.05), **kw)
                self.assertIsNone(classify._pole(c, []), (kw, flag))
        c = comp(0.004, False, omega=(0.52, -0.05))                   # a comparison row only (older component shape)
        for st in ("SEEN_LEVEL_DEPENDENT", "SEEN_UNQUANTIFIED"):
            self.assertIsNone(classify._pole(c, [{"state": st, "component": c["omega"]}]), st)
            self.assertIs(classify._pole(c, [{"state": st, "component": [0.6, -0.1]}]), False, st)

    def test_decided_comparisons_are_unchanged(self):
        # decided on the estimate or on every refinement level alike: the state is read, not how it was reached
        for rm in (["ESTIMATE", "ESTIMATE"], ["LEVELS", "ESTIMATE"], ["LEVELS", "LEVELS"]):
            mm = {"branch_id": "m0", "state": "CONSISTENT", "refinement_mode": rm}
            self.assertIs(classify._pole(comp(0.1, True, matched_mode=mm), []), True, rm)
            rc = {"state": "CONFIRMED_POLE", "refinement_mode": rm}
            self.assertIs(classify._pole(comp(0.1, True, root_check=rc), []), True, rm)
            rc = {"state": "ROOT_NEARBY_TENSION", "refinement_mode": rm}
            self.assertIs(classify._pole(comp(0.1, False, root_check=rc), []), False, rm)
        self.assertIsNone(classify._pole(comp(0.1, None), []))

    def test_unknown_pole_blocks_the_negated_criterion(self):
        s = weak_sig()
        self.assertEqual(run(s)["label"], "WEAK_DELAYED_CORRECTION")
        s["ringing"]["stable_components"][0]["matched_mode"] = {"branch_id": "m0", "state": "SEEN_LEVEL_DEPENDENT"}
        out = run(s)
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) stable late components")["status"], NOT_RUN)
        self.assertIn("changing with resolution", row(out, "TRAPPED_RESONANCE", "(a) stable late components")["note"])
        self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "not a trapped")["status"], NOT_RUN)
        self.assertNotEqual(out["label"], "WEAK_DELAYED_CORRECTION")


# ------------------------------------------------------------------ TRAPPED (a): amplitude share
def share(osc):
    poles = [False if c["bh_qnm_like"] else classify._pole(c, []) for c in osc]
    return classify._share(osc, poles), poles


class Share(unittest.TestCase):
    """Cavity poles carry >= TRAPPED_MIN_SHARE of the stable oscillatory |a(190)| (K_SIG margin)."""

    def test_a_descriptive_spread_no_longer_decides(self):
        # BH-like |a| 0.03 -> 0.045 -> 0.04 over the levels (spread 0.015, descriptive): share 0.67, 0.57, 0.60
        osc = [comp(0.06, True), comp([0.03, 0.045, 0.04], False, bh=True)]
        (st, val, note), poles = share(osc)
        self.assertEqual(old_share(osc, poles)[0], NOT_RUN)          # the spread as an uncertainty: 'within 3 sigma'
        self.assertEqual((st, val["refinement_mode"], val["level_states"]), (PASS, ev.LEVELS, [PASS] * 3))
        # (the converged pole's own coarse / medium values sit 12 / 2.4 x 1e-9 above its fine value)
        for got, want in zip(val["share_levels"], (0.06 / 0.09, 0.06 / 0.105, 0.06 / 0.10)):
            self.assertAlmostEqual(got, want, places=6)
        self.assertLess(val["uncertainty"], 1e-6)                    # method + controls alone on the levels
        self.assertIn("method + controls", val["basis"])
        # the FAIL direction: cavity share 0.29, 0.14, 0.19 on the levels, spread 0.07 used to block it
        osc = [comp(0.02, True), comp([0.05, 0.12, 0.085], False, bh=True)]
        (st, val, _), poles = share(osc)
        self.assertEqual(old_share(osc, poles)[0], NOT_RUN)
        self.assertEqual((st, val["level_states"]), (FAIL, [FAIL] * 3))

    def test_the_size_of_the_spread_never_matters(self):
        got = []
        for sigma in (1e-15, 1e-3, 1.0, 1e6):
            (st, val, _), _ = share([comp(0.06, True), comp([0.03, 0.045, 0.04], False, bh=True, sigma=sigma)])
            got.append((st, val["share_levels"], val["uncertainty_levels"], val["level_states"]))
        self.assertTrue(all(g == got[0] for g in got), got)

    def test_negligible_spread_decides_as_before(self):
        for cavity, bh_levels, want in ((0.06, [0.04 + 2e-12, 0.04 - 1e-12, 0.04], PASS),
                                        (0.02, [0.085 + 2e-12, 0.085 - 1e-12, 0.085], FAIL)):
            osc = [comp(cavity, True), comp(bh_levels, False, bh=True)]
            (st, val, _), poles = share(osc)
            self.assertEqual((st, val["refinement_mode"]), (want, ev.LEVELS))
            self.assertEqual(old_share(osc, poles)[0], want)

    def test_a_share_that_changes_with_resolution_decides_nothing(self):
        osc = [comp(0.06, True), comp([0.09, 0.045, 0.04], False, bh=True)]     # share 0.40, 0.57, 0.60
        (st, val, note), _ = share(osc)
        self.assertEqual((st, val["level_states"]), (NOT_RUN, [FAIL, PASS, PASS]))
        self.assertIn("changes with resolution", note)

    def test_unknown_terms_decide_nothing(self):
        bh_levels = [0.03, 0.045, 0.04]
        cases = {"UNQUANTIFIED ladder": [comp(0.06, True), comp(bh_levels, False, bh=True, state="UNQUANTIFIED")],
                 "method unknown": [comp(0.06, True), comp(bh_levels, False, bh=True, method=(None, 1e-9))],
                 "controls not assessed": [comp(0.06, True), comp(bh_levels, False, bh=True, cstate="NOT_ASSESSED")],
                 "control term unknown": [comp(0.06, True), comp(bh_levels, False, bh=True, controls=(None, 1e-10))],
                 "lost in a control": [comp(0.06, True), comp(bh_levels, False, bh=True, cstate="LOST_IN_CONTROL")]}
        osc = [comp(0.06, True), comp(bh_levels, False, bh=True)]
        osc[1]["a190_im"] = None
        cases["missing ladder"] = osc
        osc = [comp(0.06, True), comp(bh_levels, False, bh=True)]
        osc[1]["a190_re"]["levels"][1] = None
        cases["a level missing"] = osc
        osc = [comp(0.06, True), comp(bh_levels, False, bh=True)]
        del osc[0]["a190_re"]["state"]
        cases["a ladder without a state"] = osc
        for name, osc in cases.items():
            (st, val, note), _ = share(osc)
            self.assertEqual(st, NOT_RUN, name)
            self.assertIsNone(val.get("level_states"), name)
        # the same component CONVERGED decides (the spread, not the component, was the obstacle)
        self.assertEqual(share([comp(0.06, True), comp(0.04, False, bh=True)])[0][0], PASS)

    def test_all_converged_decides_exactly_as_before(self):
        rng = random.Random(20261204)
        seen = set()
        for _ in range(600):
            osc = [comp(rng.uniform(1e-4, 0.1), rng.choice([True, None, False]), bh=False,
                        ref_sigma=10 ** rng.uniform(-9, -2), method=(10 ** rng.uniform(-9, -3), 1e-9),
                        controls=(10 ** rng.uniform(-10, -3), 1e-10)) for _ in range(rng.randint(1, 4))]
            if not any(c["cavity_pole"] is True for c in osc):
                osc[0]["cavity_pole"] = True
            (st, val, _), poles = share(osc)
            want, u = old_share(osc, poles)
            self.assertEqual((st, val["refinement_mode"]), (want, ev.ESTIMATE))
            self.assertEqual(val["uncertainty"], u)                       # the same terms in the same order
            seen.add(st)
        self.assertEqual(seen, {PASS, FAIL, NOT_RUN})

    def test_record_and_class_through_classify(self):
        s = trapped_sig(bh_like=comp([0.025, 0.033, 0.0304], False, bh=True, omega=BH))
        before = copy.deepcopy(s)
        out = run(s)
        self.assertEqual(s, before)                       # the records, descriptive spreads included, are untouched
        r = row(out, "TRAPPED_RESONANCE", "(a) cavity poles carry")
        self.assertEqual((r["status"], r["value"]["refinement_mode"]), (PASS, ev.LEVELS))
        self.assertEqual(len(r["value"]["share_levels"]), 3)
        self.assertEqual(out["label"], "TRAPPED_RESONANCE")
        r = row(run(trapped_sig()), "TRAPPED_RESONANCE", "(a) cavity poles carry")
        self.assertEqual((r["status"], r["value"]["refinement_mode"]), (PASS, ev.ESTIMATE))
        self.assertNotIn("share_levels", r["value"])


# ------------------------------------------------------------------ lifetime qualifier
def slow_pole(im_levels=None, im=-0.02, state="NON_ASYMPTOTIC", sigma=None, method=1e-9, controls=1e-11,
              cstate="ASSESSED"):
    """A cavity pole decaying with Im omega = ``im`` (fine level); its Im ladder on ``im_levels``, else CONVERGED."""
    c = comp(0.05, True, omega=(0.44, im))
    c["im"] = conv(im) if im_levels is None else lad(im_levels, state, sigma)
    c.update(sigma_method_im=method, sigma_controls_im=controls, controls_state=cstate)
    return c


class Lifetime(unittest.TestCase):
    """Slowest cavity pole decay time / tau_BH against LONG_LIVED_FACTOR with a K_SIG margin."""

    def test_a_descriptive_spread_no_longer_decides(self):
        c = slow_pole([-0.026, -0.018, -0.02])            # ratio 3.42, 4.94, 4.45 tau_BH: long-lived on every level
        self.assertEqual(old_lifetime(c)[0], UNRES)        # the spread 0.008 used to make it unresolved
        lt = classify._lifetime(c)
        self.assertEqual((lt["state"], lt["refinement_mode"], lt["level_states"]), (LONG, ev.LEVELS, [LONG] * 3))
        for got, im in zip(lt["levels"], (-0.026, -0.018, -0.02)):
            self.assertAlmostEqual(got, 1.0 / abs(im) / TAU, places=12)
        self.assertAlmostEqual(lt["uncertainty"], (1e-9 + 1e-11) / 0.02 ** 2 / TAU, places=15)   # no refinement term
        self.assertTrue(lt["qualifier"].startswith("long-lived (") and "every refinement level" in lt["qualifier"])
        c = slow_pole([-0.5, -0.15, -0.18], im=-0.18)       # ratio 0.18, 0.59, 0.49: short-lived on every level
        self.assertEqual(old_lifetime(c)[0], UNRES)
        self.assertEqual(classify._lifetime(c)["state"], SHORT)

    def test_the_size_of_the_spread_never_matters(self):
        got = {repr({k: v for k, v in classify._lifetime(slow_pole([-0.026, -0.018, -0.02], sigma=s)).items()})
               for s in (1e-15, 1e-3, 1e3)}
        self.assertEqual(len(got), 1, got)

    def test_negligible_spread_decides_as_before(self):
        for im, want in ((-0.02, LONG), (-0.18, SHORT)):
            c = slow_pole([im - 2e-12, im + 1e-12, im], im=im)
            self.assertEqual(classify._lifetime(c)["state"], want)
            self.assertEqual(old_lifetime(c)[0], want)

    def test_a_lifetime_that_changes_with_resolution_is_unresolved(self):
        lt = classify._lifetime(slow_pole([-0.06, -0.03, -0.02]))       # ratio 1.48, 2.97, 4.45
        self.assertEqual((lt["state"], lt["level_states"]), (UNRES, [SHORT, LONG, LONG]))
        self.assertIn("changes with resolution", lt["qualifier"])
        self.assertTrue(lt["qualifier"].startswith("lifetime unresolved ("))

    def test_unknown_terms_decide_nothing(self):
        lv = [-0.026, -0.018, -0.02]
        cases = {"UNQUANTIFIED ladder": slow_pole(lv, state="UNQUANTIFIED"),
                 "method unknown": slow_pole(lv, method=None),
                 "controls not assessed": slow_pole(lv, cstate="NOT_ASSESSED"),
                 "control term unknown": slow_pole(lv, controls=None)}
        c = slow_pole(lv)
        c["im"]["levels"][0] = float("nan")
        cases["a level not finite"] = c
        c = slow_pole(lv)
        c["im"] = None
        cases["missing ladder"] = c
        for name, c in cases.items():
            lt = classify._lifetime(c)
            self.assertEqual(lt["state"], UNQ, name)
            self.assertIsNone(lt["uncertainty"], name)
            self.assertTrue(lt["qualifier"].startswith("lifetime unquantified ("), name)

    def test_all_converged_decides_exactly_as_before(self):
        rng = random.Random(1204)
        seen = set()
        for _ in range(600):
            im = -10 ** rng.uniform(-2.7, -0.5)
            c = slow_pole(im=im, method=10 ** rng.uniform(-9, -2), controls=10 ** rng.uniform(-11, -3))
            c["im"] = conv(im, 10 ** rng.uniform(-9, -2))
            want, s = old_lifetime(c)
            lt = classify._lifetime(c)
            ratio = c["decay_time"] / TAU
            self.assertEqual(lt["refinement_mode"], ev.ESTIMATE)
            self.assertAlmostEqual(lt["uncertainty"] / s, 1.0, places=12)
            if not near_boundary(ratio - K * s - F, ratio + K * s - F, scale=ratio):
                self.assertEqual(lt["state"], want)
                seen.add(want)
        self.assertEqual(seen, {LONG, SHORT, UNRES})

    def test_trapping_record(self):
        s = trapped_sig(cavity=comp(0.1157, True, omega=(0.4404, -0.02), im=lad([-0.026, -0.018, -0.02],
                                                                                "NON_ASYMPTOTIC"),
                                    matched_mode={"branch_id": "m0", "state": "CONSISTENT"}))
        tq = run(s)["trapping"]
        self.assertEqual((tq["lifetime_state"], tq["lifetime_refinement_mode"]), (LONG, ev.LEVELS))
        self.assertEqual(len(tq["slowest_over_bh_decay_time_levels"]), 3)
        self.assertIn("NON_ASYMPTOTIC", tq["slowest_over_bh_decay_time_sigma_basis"])
        self.assertEqual(tq["slowest_sigma"]["num_state"][1], "NON_ASYMPTOTIC")      # the spread stays, labelled
        self.assertAlmostEqual(tq["slowest_sigma"]["num"][1], 0.008)
        tq = run(trapped_sig())["trapping"]
        self.assertEqual((tq["lifetime_state"], tq["lifetime_refinement_mode"]), (SHORT, ev.ESTIMATE))
        self.assertIsNone(tq["slowest_over_bh_decay_time_levels"])


class UndecidedComponentsInTheTrappingRecord(unittest.TestCase):
    """signature-rules/6: a component whose cavity-pole status is unknown (here a match to a library pole whose spread
    is unknown, SEEN_UNQUANTIFIED) that decays more slowly, or starts larger, than every confirmed pole leaves the
    slowest, or dominant, cavity pole UNDETERMINED; it is never skipped as 'not a pole'."""

    @staticmethod
    def undecided(amp, omega):
        return comp(amp, None, omega=omega, matched_mode={"branch_id": "m1", "state": "SEEN_UNQUANTIFIED",
                                                          "mode_sigma_num": None})

    def record(self, *extra, confirmed=None):
        s = trapped_sig(cavity=confirmed)
        s["ringing"]["stable_components"] += list(extra)
        return run(s, modes=("m0", "m1"))["trapping"]

    def test_slower_undecided_component(self):
        slow = (0.12, -1e-5)
        tq = self.record(self.undecided(0.001, slow),
                         confirmed=comp(0.1157, True, omega=(0.4404, -0.02),
                                        matched_mode={"branch_id": "m0", "state": "CONSISTENT"}))
        self.assertEqual((tq["slowest_state"], tq["slowest_pole"], tq["slowest_decay_time"], tq["slowest_sigma"]),
                         (classify.UNDETERMINED, None, None, None))
        self.assertEqual((tq["slowest_confirmed_pole"], tq["slowest_undecided_components"]), ([0.4404, -0.02], [list(slow)]))
        self.assertAlmostEqual(tq["slowest_confirmed_decay_time"], 50.0)
        # the slowest confirmed pole is long-lived, so the slowest cavity pole is too (a lower bound)
        self.assertEqual(tq["lifetime_state"], LONG)
        self.assertIn("slowest confirmed cavity pole", tq["qualifier"])
        self.assertTrue(tq["lifetime_of"].startswith("slowest confirmed cavity pole"))
        # the larger confirmed pole stays the dominant one
        self.assertEqual((tq["dominant_state"], tq["dominant_pole"]), ("DETERMINED", [0.4404, -0.02]))

    def test_short_lived_confirmed_pole_leaves_the_lifetime_unquantified(self):
        tq = self.record(self.undecided(0.001, (0.12, -1e-5)),
                         confirmed=comp(0.1157, True, omega=(0.4404, -0.18),
                                        matched_mode={"branch_id": "m0", "state": "CONSISTENT"}))
        self.assertEqual(tq["slowest_state"], classify.UNDETERMINED)
        self.assertEqual(tq["lifetime_state"], UNQ)
        self.assertIn("SHORT_LIVED", tq["qualifier"])

    def test_larger_undecided_component(self):
        tq = self.record(self.undecided(0.5, (0.45, -0.1)))
        self.assertEqual((tq["dominant_state"], tq["dominant_pole"], tq["dominant_sigma"]),
                         (classify.UNDETERMINED, None, None))
        self.assertEqual(tq["dominant_confirmed_pole"], [0.4404, -0.0636])
        self.assertEqual(tq["slowest_state"], "DETERMINED")       # it decays faster than the confirmed pole

    def test_decided_components_change_nothing(self):
        base = run(trapped_sig())["trapping"]
        tq = self.record(comp(0.5, False, omega=(0.12, -1e-5)))   # decided: not a cavity pole
        for k in ("dominant_pole", "slowest_pole", "lifetime_state", "qualifier"):
            self.assertEqual(tq[k], base[k], k)
        self.assertEqual((tq["dominant_state"], tq["slowest_state"]), ("DETERMINED", "DETERMINED"))


# ------------------------------------------------------------------ WEAK_DELAYED_CORRECTION: late amplitude terms
def weak_row(s):
    return row(run(s), "WEAK_DELAYED_CORRECTION", "peak + 3 sigma")


class WeakAmplitudeTerms(unittest.TestCase):
    """Every late amplitude term + K_SIG sigma below WEAK_AMPLITUDE (A_res_L, A_res_PR, every packet)."""

    def test_a_descriptive_spread_no_longer_manufactures_a_failure(self):
        a = measure([0.007, 0.0045, 0.004])             # spread 0.0025: 0.004 + 3 x 0.0025 >= 0.01 used to FAIL
        self.assertEqual(old_term(a["value"], a["sigma_total"]), NOT_BELOW)
        d = classify._below(a["value"], classify._measure_other(a), a)
        self.assertEqual((d["state"], d["refinement_mode"], d["level_states"]), (BELOW, ev.LEVELS, [BELOW] * 3))
        self.assertAlmostEqual(d["uncertainty"], 1e-9 + 1e-10)               # controls + interpolation alone
        s = weak_sig(A_res_L=a)
        r = weak_row(s)
        self.assertEqual(r["status"], PASS)
        self.assertEqual(run(s)["label"], "WEAK_DELAYED_CORRECTION")
        td = r["value"]["term_decisions"][0]
        self.assertEqual((td["name"], td["refinement_mode"], td["ladder_state"]), ("A_res_L", ev.LEVELS,
                                                                                    "NON_ASYMPTOTIC"))
        self.assertAlmostEqual(td["ladder_sigma_num"], 0.0025)               # the descriptive spread is kept
        self.assertEqual(td["level_values"], [0.007, 0.0045, 0.004])
        # a packet's a_levels alike, with its control term
        s = weak_sig()
        s["pulses"] = packets((0.004,), a_levels=[lad([0.007, 0.0045, 0.004], "NON_ASYMPTOTIC")])
        self.assertEqual(weak_row(s)["status"], PASS)

    def test_the_size_of_the_spread_never_matters(self):
        got = []
        for s in (1e-15, 1e-3, 1e3):
            d = classify._below(0.004, 1e-9, measure([0.007, 0.0045, 0.004], sigma=s))
            self.assertEqual(d.pop("ladder_sigma_num"), s)                   # kept in the record, descriptive
            got.append(d)
        self.assertTrue(all(d == got[0] for d in got), got)
        self.assertEqual(got[0]["state"], BELOW)

    def test_negligible_spread_decides_as_before(self):
        a = measure([0.004 + 2e-12, 0.004 - 1e-12, 0.004])
        d = classify._below(a["value"], classify._measure_other(a), a)
        self.assertEqual((d["state"], d["refinement_mode"]), (BELOW, ev.LEVELS))
        self.assertEqual(old_term(a["value"], a["sigma_total"]), BELOW)

    def test_a_term_that_changes_with_resolution_decides_nothing(self):
        a = measure([0.0125, 0.0085, 0.009])           # the coarse level is above WEAK_AMPLITUDE, the others below
        self.assertEqual(old_term(a["value"], a["sigma_total"]), NOT_BELOW)          # used to FAIL the class
        d = classify._below(a["value"], classify._measure_other(a), a)
        self.assertEqual((d["state"], d["level_states"]), (ev.LEVEL_DEPENDENT, [NOT_BELOW, BELOW, BELOW]))
        r = weak_row(weak_sig(A_res_L=a))
        self.assertEqual(r["status"], NOT_RUN)
        self.assertIn("changes with resolution", r["note"])

    def test_a_term_fails_only_when_decisively_at_or_above_the_threshold(self):
        # each used to FAIL the class (old_term NOT_BELOW): the fine value or its K_SIG band reaches W
        cases = {"fine level above, coarser below": (measure([0.008, 0.0095, 0.0105]), ev.LEVEL_DEPENDENT,
                                                     "changes with resolution"),
                 "above, ladder UNQUANTIFIED": (measure([0.02, 0.02, 0.02], state="UNQUANTIFIED"), None, "no decision"),
                 "above, controls not assessed": (measure(0.02, cstate="NOT_ASSESSED"), None, "no decision"),
                 "below, band reaches W": (measure(0.009, controls=4e-4), STRADDLES, "straddles"),
                 "above, band reaches below W": (measure(0.0105, controls=4e-4), STRADDLES, "straddles")}
        for name, (a, state, note) in cases.items():
            self.assertEqual(old_term(a["value"], a["sigma_total"] if a["sigma_total"] is not None else 0.0),
                             NOT_BELOW, name)
            self.assertEqual(classify._below(a["value"], classify._measure_other(a), a)["state"], state, name)
            r = weak_row(weak_sig(A_res_L=a))
            self.assertEqual(r["status"], NOT_RUN, name)
            self.assertIn(note, r["note"], name)
        # decisively above, on the estimate or on every level: the class fails
        for a in (measure(0.02), measure([0.0204, 0.0201, 0.02]), measure(0.0105, controls=1e-4)):
            self.assertEqual(classify._below(a["value"], classify._measure_other(a), a)["state"], NOT_BELOW)
            r = weak_row(weak_sig(A_res_L=a))
            self.assertEqual(r["status"], FAIL)
            self.assertIn("decisively not weak", r["note"])
        # a decisive failure elsewhere still fails, whatever the undecided terms
        s = weak_sig(A_res_L=measure(0.009, controls=4e-4))
        s["pulses"] = packets((0.30,))
        self.assertEqual(weak_row(s)["status"], FAIL)

    def test_a_packet_carries_the_method_term_the_atlas_states(self):
        """A packet's term carries its method term (|analytic - crest envelope|) besides its control term, as
        atlas._amp_terms states them: unknown, it decides nothing; large enough to reach W, the band straddles."""
        s = weak_sig()
        self.assertEqual(weak_row(s)["status"], PASS)
        d = [x for x in classify._late_amplitude_terms(s) if x[0].startswith("packet")][0][2]
        num = s["pulses"]["pulses"][0]["a_levels"]["sigma_num"]       # the CONVERGED estimate (ESTIMATE mode)
        self.assertAlmostEqual(d["uncertainty"], num + 1e-7 + 1e-6 * 0.005, places=15)
        s["pulses"] = packets(meth=None)
        r = weak_row(s)
        self.assertEqual(r["status"], NOT_RUN)
        self.assertIn("no decision", r["note"])
        s["pulses"] = packets(amps=(0.0095,), meth=3e-4)          # 0.0095 + 3 x 3e-4 >= 0.01 > 0.0095 - 9e-4
        r = weak_row(s)
        self.assertEqual(r["status"], NOT_RUN)
        self.assertIn("straddles", r["note"])
        s["pulses"] = packets(amps=(0.0095,), meth=1e-4)          # 0.0095 + 3e-4 < 0.01
        self.assertEqual(weak_row(s)["status"], PASS)

    def test_unknown_terms_decide_nothing(self):
        cases = {"UNQUANTIFIED ladder": weak_sig(A_res_L=measure([0.004, 0.004, 0.004], state="UNQUANTIFIED")),
                 "controls not assessed": weak_sig(A_res_L=measure([0.007, 0.0045, 0.004], cstate="NOT_ASSESSED")),
                 "interpolation not assessed": weak_sig(A_res_PR=measure(0.004, istate="NOT_ASSESSED")),
                 "lost in a control": weak_sig(A_res_PR=measure(0.004, cstate="LOST_IN_CONTROL"))}
        s = weak_sig()
        s["pulses"] = packets((0.004,), a_levels=[lad([0.007, 0.0045, 0.004], "NON_ASYMPTOTIC")], rel=None)
        cases["packet control unknown"] = s
        s = weak_sig()
        del s["pulses"]["pulses"][0]["a_levels"]                   # count unstable: no packet ladder
        cases["packet ladder missing"] = s
        s = weak_sig(A_res_L=measure([0.007, 0.0045, 0.004]))
        s["amplitudes"]["A_res_L"]["levels"][0] = None
        cases["a level missing"] = s
        for name, s in cases.items():
            r = weak_row(s)
            self.assertEqual(r["status"], NOT_RUN, name)
            self.assertIn("no decision", r["note"], name)
        s = cases["packet control unknown"]                     # a decisive failure elsewhere still fails
        s["amplitudes"]["A_res_L"] = measure(0.05)
        self.assertEqual(weak_row(s)["status"], FAIL)

    def test_all_converged_decides_exactly_as_before(self):
        rng = random.Random(4)
        seen = set()
        for _ in range(800):
            v = 10 ** rng.uniform(-4, -1.5)
            a = {**measure(v), **conv(v, 10 ** rng.uniform(-9, -2))}
            a.update(value=v, sigma_controls=10 ** rng.uniform(-10, -3), sigma_interp=10 ** rng.uniform(-11, -3))
            a["sigma_total"] = ev.combine(a["sigma_num"], a["sigma_controls"], a["sigma_interp"])
            d = classify._below(v, classify._measure_other(a), a)
            self.assertEqual(d["refinement_mode"], ev.ESTIMATE)
            self.assertAlmostEqual(d["uncertainty"] / a["sigma_total"], 1.0, places=12)
            want = sym_term(v, a["sigma_total"])
            if not near_boundary(v + K * a["sigma_total"] - W, v - K * a["sigma_total"] - W):
                self.assertEqual(d["state"], want)
                seen.add(want)
                if want == BELOW:                    # a pass is exactly the old pass; only failures changed
                    self.assertEqual(old_term(v, a["sigma_total"]), BELOW)
        self.assertEqual(seen, {BELOW, NOT_BELOW, STRADDLES})

    def test_stored_terms_keep_their_shape(self):
        r = weak_row(weak_sig(A_res_L=measure([0.007, 0.0045, 0.004])))
        terms = r["value"]["terms [name, value, sigma]"]
        self.assertEqual([t[0] for t in terms], ["A_res_L", "A_res_PR", "packet at 172.7 M"])
        self.assertTrue(all(len(t) == 3 for t in terms))
        self.assertEqual([d["refinement_mode"] for d in r["value"]["term_decisions"]],
                         [ev.LEVELS, ev.ESTIMATE, ev.ESTIMATE])


# ------------------------------------------------------------------ BH-likeness: STELLAR's only-BH row, TRAPPED (a)
BASE = rules.BH_QNM_LIKE_REL * abs(complex(*BH))  # radius of the registered disc around the BH mode (3.84e-4)
LD = (8e-4, 5e-4, 4.5e-4)      # offsets (coarse, medium, fine): the coarse level beyond the widened 6e-4, the others in
IN = (5.5e-4, 5e-4, 4.5e-4)    # every level within the widened acceptance (the fine value outside the disc)
OUT = (9e-4, 8e-4, 7e-4)       # every level beyond it
CONSISTENT = {"branch_id": "m0", "state": "CONSISTENT"}


def near_bh(offsets, part="re", method=2e-4, state="NON_ASYMPTOTIC", sigma=None, amp=0.0304, pole=False, **kw):
    """A stable oscillatory component at the Schwarzschild n = 0 mode shifted along ``part`` (Re or Im omega) by
    ``offsets`` on (coarse, medium, fine), that ladder in ``state``, the other part at the BH value (CONVERGED).  The
    method spread of ``part`` is ``method``: K_SIG x 2e-4 = 6e-4 exceeds BASE, so that axis of the acceptance is
    widened to 6e-4 (ringing.tolerance).  bh_qnm_like as signatures._ringing writes it (ringing.is_bh_like)."""
    k = 0 if part == "re" else 1
    omega = list(BH)
    omega[k] += offsets[2]
    c = comp(amp, pole, omega=tuple(omega), **kw)
    c[part] = lad([BH[k] + x for x in offsets], state, sigma)
    c[f"sigma_method_{part}"] = method
    c["bh_qnm_like"] = ringing.is_bh_like(c)
    return c


def stellar_sig(*components):
    """BS 0.22-like: no cavity, one prompt packet, the late ringing ``components`` (default: the BH-like component
    alone), the non-recovery of other poles calibrated by injection, BH_DEFICIT confirmed -> STELLAR_RESPONSE."""
    s = weak_sig(A_res_L=measure(0.030), A_res_PR=measure(0.41))
    s["onset"] = {"t_c": {"4": None, "6": None, "8": None}}
    s["ringing"].update(stable_components=list(components) or [comp(0.0304, False, bh=True, omega=BH)],
                        bs_recoverability=[{"omega": [w, -0.01], "state": "CALIBRATED", "A_thr_over_A_ref": 3.16e-5}
                                           for w in (0.25, 0.35, 0.5)])
    for sp in s["spectral"].values():
        sp["n_peaks_associated_with_verified_modes"] = 0
        sp["peaks"][0]["omega"] = 0.3733                            # the BH line only
    s["pulses"] = packets((0.412,))
    s["pulses"].update(first_pulse_after_onset=None, t_onset_reference=None)
    s["warnings"] = {"BH_DEFICIT_L": {"state": "CONFIRMED"}, "PRE_ONSET": {"state": "NOT_APPLICABLE"}}
    return s


def stellar_row(s):
    return row(run(s, "BS", ()), "STELLAR_RESPONSE", "only oscillatory late component")


def trapped_with(*components):
    s = trapped_sig()
    s["ringing"]["stable_components"] = list(components)
    return s


def old_only_bh(comps):
    """STELLAR's only-BH row before this change, on the stellar_sig fixture (every other row passing): an oscillatory
    component without the bh_qnm_like flag was 'another oscillatory stable component'."""
    if any(not c.get("non_oscillatory") and not c.get("bh_qnm_like") for c in comps):
        return FAIL
    return PASS if any(c.get("bh_qnm_like") for c in comps) else NOT_RUN


class BHLikeness(unittest.TestCase):
    """BH-likeness is decided in ringing (likeness: on the estimate, or on every refinement level for a
    NON_ASYMPTOTIC ladder, LEVEL_DEPENDENT when the levels disagree), stored as bh_qnm_like_state beside the boolean
    bh_qnm_like (True exactly when WITHIN).  classify reads a LEVEL_DEPENDENT state as undecided, so it neither fails
    STELLAR's only-BH row nor makes a cavity pole of TRAPPED (a)."""

    def test_the_tri_state(self):
        for part in ("re", "im"):
            c = near_bh(LD, part)
            tol = ringing.tolerance(c, complex(*BH))
            self.assertEqual((tol[f"state_{part}"], tol[f"basis_{part}"]),
                             (ev.LEVEL_DEPENDENT, "K_SIG_SIGMA_COMPLETE_LEVELS"), part)
            self.assertGreater(abs(complex(*c["omega"]) - complex(*BH)), BASE)     # outside the disc
            self.assertIs(c["bh_qnm_like"], False, part)                         # 'not shown' ...
            self.assertIsNone(classify._bh_likeness(c), part)                    # ... it changes with resolution
            self.assertIs(classify._bh_likeness(near_bh(IN, part)), True, part)
            self.assertIs(classify._bh_likeness(near_bh(OUT, part)), False, part)   # BEYOND on every level
        # no effective widening (K_SIG u below the disc radius): the registered disc (a test with no uncertainty
        # term) is applied on each refinement level of the NON_ASYMPTOTIC ladder; levels on both sides of its radius
        # leave BH-likeness undecided, every level outside is decided
        c = near_bh((8e-4, 3e-4, 4.5e-4), method=1e-9)
        tol = ringing.tolerance(c, complex(*BH))
        self.assertEqual((tol["state_re"], tol["basis_re"]), (ev.LEVEL_DEPENDENT, "RELATIVE"))
        self.assertIsNone(classify._bh_likeness(c))
        self.assertIs(classify._bh_likeness(near_bh((8e-4, 5e-4, 4.5e-4), method=1e-9)), False)
        # the stored decision is read when present (signatures writes it)
        c = near_bh(OUT)
        self.assertIs(classify._bh_likeness({**c, "bh_qnm_like_state": ev.LEVEL_DEPENDENT}), None)
        self.assertIs(classify._bh_likeness({**c, "bh_qnm_like_state": ev.BEYOND}), False)
        # an axis BEYOND decides, whatever the other one
        c = near_bh(LD)
        c["omega"][1] = BH[1] + OUT[2]
        c.update(im=lad([BH[1] + x for x in OUT], "NON_ASYMPTOTIC"), sigma_method_im=2e-4)
        c["bh_qnm_like"] = ringing.is_bh_like(c)
        self.assertEqual(ringing.tolerance(c, complex(*BH))["state_im"], ev.BEYOND)
        self.assertIs(classify._bh_likeness(c), False)
        # a tail approximant is never BH-like; a True flag stands
        self.assertIs(classify._bh_likeness(near_bh(LD, non_oscillatory=True)), False)
        self.assertIs(classify._bh_likeness(near_bh(LD, tail_like=True)), False)
        c = near_bh(OUT)
        c["bh_qnm_like"] = True
        self.assertIs(classify._bh_likeness(c), True)

    def test_stellar_a_level_dependent_bh_likeness_decides_nothing(self):
        self.assertEqual(run(stellar_sig(), "BS", ())["label"], "STELLAR_RESPONSE")     # the fixture passes
        c = near_bh(LD)
        s = stellar_sig(c)
        self.assertEqual(old_only_bh(s["ringing"]["stable_components"]), FAIL)          # it used to fail the class
        out = run(s, "BS", ())
        r = row(out, "STELLAR_RESPONSE", "only oscillatory late component")
        self.assertEqual(r["status"], NOT_RUN)
        self.assertIn("is not decided", r["note"])
        self.assertIn("['LEVEL_DEPENDENT']", r["note"])
        self.assertEqual((r["value"]["bh_likeness_undecided"], r["value"]["other_oscillatory"]),
                         ([[c["omega"], ev.LEVEL_DEPENDENT]], []))
        self.assertEqual((out["class_status"]["STELLAR_RESPONSE"], out["label"]), ("UNDETERMINED", "INCONCLUSIVE"))
        # the outcome does change with resolution: within on every level the component is the BH mode, beyond on
        # every level it is another component
        out = run(stellar_sig(near_bh(IN)), "BS", ())
        self.assertEqual((row(out, "STELLAR_RESPONSE", "only oscillatory")["status"], out["label"]),
                         (PASS, "STELLAR_RESPONSE"))
        r = stellar_row(stellar_sig(near_bh(OUT)))
        self.assertEqual((r["status"], r["note"]), (FAIL, "another oscillatory stable component"))
        for part in ("re", "im"):                                                     # either axis
            self.assertEqual(stellar_row(stellar_sig(near_bh(LD, part)))["status"], NOT_RUN, part)

    def test_the_size_of_the_spread_never_matters(self):
        got = set()
        for sigma in (1e-15, 1e-3, 1.0, 1e3):
            c = near_bh(LD, sigma=sigma)
            r = stellar_row(stellar_sig(c))
            got.add((classify._bh_likeness(c), r["status"], r["note"]))
        self.assertEqual(len(got), 1, got)
        self.assertEqual(next(iter(got))[:2], (None, NOT_RUN))
        self.assertEqual({stellar_row(stellar_sig(near_bh(IN, sigma=s)))["status"] for s in (1e-15, 1e3)}, {PASS})

    def test_a_decided_other_component_still_fails(self):
        bh = comp(0.0304, False, bh=True, omega=BH)
        self.assertEqual(stellar_row(stellar_sig(bh, near_bh(LD)))["status"], NOT_RUN)   # the BH mode and an undecided
        r = stellar_row(stellar_sig(bh, near_bh(LD), comp(0.004, False, omega=(0.52, -0.05))))
        self.assertEqual((r["status"], r["value"]["other_oscillatory"]), (FAIL, [[0.52, -0.05]]))
        self.assertEqual(len(r["value"]["bh_likeness_undecided"]), 1)                     # recorded beside it

    def test_negligible_spread_decides_as_before(self):
        for fine, want in ((4.5e-4, PASS), (7e-4, FAIL)):
            lv = (fine + 2e-12, fine - 1e-12, fine)
            na, cv = near_bh(lv), near_bh(lv, state="CONVERGED", sigma=1e-12)
            self.assertEqual(ringing.tolerance(na, complex(*BH))["refinement_mode"][0], ev.LEVELS)
            self.assertIs(classify._bh_likeness(na), want == PASS)
            self.assertIs(classify._bh_likeness(cv), want == PASS)
            self.assertEqual(stellar_row(stellar_sig(na))["status"], want)
            self.assertEqual(stellar_row(stellar_sig(cv))["status"], want)
            self.assertEqual(old_only_bh([na]), want)

    def test_unknown_terms_leave_it_undecided(self):
        """re-audit F3/I4-F3: an unknown term (a missing method term, a lost control) can only widen an axis, so it
        never makes a component BEYOND (it used to: the fine value was tested against the bare disc, and STELLAR's
        only-BH row FAILED on a component that might be the BH mode); missing levels decide nothing.  Both are
        UNQUANTIFIED, read by classify as undecided.  An UNQUANTIFIED ladder with three finite levels and known other
        terms is decided on its levels like a NON_ASYMPTOTIC one (here LEVEL_DEPENDENT)."""
        cases = {"method unknown": near_bh(LD, method=None), "lost in a control": near_bh(LD, cstate="LOST_IN_CONTROL")}
        c = near_bh(LD)
        c["re"]["levels"][0] = None
        c["bh_qnm_like"] = ringing.is_bh_like(c)
        cases["a level missing"] = c
        c = near_bh(LD)
        c["re"] = None
        c["bh_qnm_like"] = ringing.is_bh_like(c)
        cases["missing ladder"] = c
        for name, c in cases.items():
            self.assertGreater(abs(complex(*c["omega"]) - complex(*BH)), BASE, name)   # outside the bare disc
            self.assertEqual(ringing.bh_likeness_state(c), ev.UNQUANTIFIED, name)
            self.assertIs(c["bh_qnm_like"], False, name)                              # not shown BH-like ...
            self.assertIsNone(classify._bh_likeness(c), name)                         # ... nor shown not to be
            r = stellar_row(stellar_sig(c))
            self.assertEqual(r["status"], NOT_RUN, name)                              # used to be FAIL
            self.assertEqual(r["value"]["bh_likeness_undecided"], [[c["omega"], ev.UNQUANTIFIED]], name)
            self.assertIn("['UNQUANTIFIED']", r["note"], name)
        uq = near_bh(LD, state="UNQUANTIFIED")
        self.assertEqual(ringing.tolerance(uq, complex(*BH))["refinement_mode"][0], ev.LEVELS)
        self.assertEqual(ringing.bh_likeness_state(uq), ev.LEVEL_DEPENDENT)
        self.assertIsNone(classify._bh_likeness(uq))
        # every level inside the radius: BH-like whatever the unknown term (it can only widen the tolerance)
        inside = near_bh((3e-4, 2e-4, 1e-4), method=None)
        self.assertEqual(ringing.tolerance(inside, complex(*BH))["basis_re"], "UNKNOWN_TERM")
        self.assertIs(inside["bh_qnm_like"], True)
        self.assertIs(classify._bh_likeness(inside), True)
        # a known axis beyond its tolerance still decides, whatever the unknown one
        c = near_bh(LD, method=None)
        c["omega"][1] = BH[1] + OUT[2]
        c.update(im=lad([BH[1] + x for x in OUT], "NON_ASYMPTOTIC"), sigma_method_im=2e-4)
        self.assertEqual(ringing.bh_likeness_state(c), ev.BEYOND)
        self.assertIs(classify._bh_likeness(c), False)
        self.assertEqual(stellar_row(stellar_sig(c))["status"], FAIL)

    def test_trapped_a_reads_an_undecided_component_as_an_unknown_pole(self):
        c = near_bh(LD, pole=True, matched_mode=CONSISTENT)
        self.assertIs(classify._pole(c, []), True)      # the old reading counted it as a non-BH cavity pole: (a) PASS
        out = run(trapped_with(c))
        r = row(out, "TRAPPED_RESONANCE", "(a) stable late components")
        self.assertEqual((r["status"], r["value"]), (NOT_RUN, [[c["omega"], None]]))
        self.assertIn("BH-likeness", r["note"])
        self.assertEqual(row(out, "WEAK_DELAYED_CORRECTION", "not a trapped")["status"], NOT_RUN)
        self.assertNotEqual(out["label"], "TRAPPED_RESONANCE")
        # the outcome does change with resolution: BH-like on every level it is no cavity pole, beyond on every level
        # it is one
        for lv, want in ((IN, FAIL), (OUT, PASS)):
            out = run(trapped_with(near_bh(lv, pole=True, matched_mode=CONSISTENT)))
            self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) stable late components")["status"], want, lv)

    def test_an_undecided_component_counts_both_ways_in_the_share(self):
        cav = comp(0.1157, True, omega=(0.4404, -0.0636), matched_mode=CONSISTENT)
        und = near_bh(LD, pole=True, matched_mode=CONSISTENT, amp=0.2)
        self.assertEqual(old_share([cav, und], [True, True])[0], PASS)          # the old reading: share 1
        out = run(trapped_with(cav, und))
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) stable late components")["status"], PASS)  # cav decides
        r = row(out, "TRAPPED_RESONANCE", "(a) cavity poles carry")
        self.assertEqual(r["status"], NOT_RUN)
        self.assertAlmostEqual(r["value"]["share"], 0.1157 / 0.3157)
        self.assertAlmostEqual(r["value"]["share_counting_unknown_as_poles"], 1.0)
        for lv, want in ((IN, FAIL), (OUT, PASS)):                                 # each alternative decides
            r = row(run(trapped_with(cav, near_bh(lv, pole=True, matched_mode=CONSISTENT, amp=0.2))),
                    "TRAPPED_RESONANCE", "(a) cavity poles carry")
            self.assertEqual(r["status"], want, lv)
        # a small undecided component cannot move the share across the threshold: the decision stands
        r = row(run(trapped_with(cav, near_bh(LD, pole=True, matched_mode=CONSISTENT))),
                "TRAPPED_RESONANCE", "(a) cavity poles carry")
        self.assertEqual(r["status"], PASS)

    def test_an_undecided_component_without_a_pole_is_no_pole_either_way(self):
        out = run(trapped_with(near_bh(LD, pole=False)))
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) stable late components")["status"], FAIL)
        out = run(trapped_with(near_bh(LD, pole=None)))
        self.assertEqual(row(out, "TRAPPED_RESONANCE", "(a) stable late components")["status"], NOT_RUN)

    def test_all_converged_decides_exactly_as_before(self):
        rng = random.Random(2026)
        seen, widened = set(), 0
        for _ in range(300):
            c = comp(0.0304, True, omega=(BH[0] + rng.uniform(-1.2e-3, 1.2e-3), BH[1] + rng.uniform(-1.2e-3, 1.2e-3)),
                     matched_mode=CONSISTENT)
            for k, part in enumerate(("re", "im")):
                c[part] = conv(c["omega"][k], 10 ** rng.uniform(-9, -3.5))
                c[f"sigma_method_{part}"] = 10 ** rng.uniform(-9, -3.5)
            c["bh_qnm_like"] = ringing.is_bh_like(c)
            tol = ringing.tolerance(c, complex(*BH))
            widened += tol["basis_re"] != "RELATIVE" or tol["basis_im"] != "RELATIVE"
            self.assertIs(classify._bh_likeness(c), c["bh_qnm_like"])
            self.assertEqual(stellar_row(stellar_sig(c))["status"], old_only_bh([c]))
            a2 = classify._trapped_a({"status": "OK", "floor_state": "COMPLETE", "fit_relative_residual": 1e-10,
                                      "stable_components": [c], "mode_comparison": []})[1]["status"]
            self.assertEqual(a2, FAIL if c["bh_qnm_like"] else PASS)
            seen.add(c["bh_qnm_like"])
        self.assertEqual(seen, {True, False})
        self.assertGreater(widened, 30)


if __name__ == "__main__":
    unittest.main()
