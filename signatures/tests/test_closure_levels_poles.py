"""One rule for pole decisions (ringing.py, rootcheck.py, controls.py): a NON_ASYMPTOTIC sigma_num is a descriptive level
spread, kept in the record, never an uncertainty.  A comparison of a laddered value is decided by evidence.decide: on
the CONVERGED estimates (ESTIMATE, as before), or on each refinement level with the other terms only (LEVELS), where an
outcome that changes with resolution decides nothing (LEVEL_DEPENDENT); an UNQUANTIFIED ladder or an unknown term
decides nothing.

Per converted site: (a) an inflated descriptive spread that made values agree under the retired rule no longer does;
(b) a negligible spread gives the same decision on the levels as an estimate would; (c) a level-dependent outcome
decides nothing; (d) an UNQUANTIFIED ladder or an unknown term decides nothing; (e) all-CONVERGED inputs decide exactly
as the retired rule did (reference implementations of that rule below, random synthetic inputs)."""
import math
import types
import unittest
from unittest import mock

import numpy as np

from eco_signatures import controls, evidence, ringing, rootcheck, rules, signatures

K = rules.K_SIG
W = complex(0.40, -0.05)
BH = ringing.BH_QNM
BASE = rules.BH_QNM_LIKE_REL * abs(BH)


# ------------------------------------------------------------------ synthetic inputs
def lad(state, sigma, levels):
    return {"state": state, "sigma_num": sigma, "levels": list(levels), "p_obs": 4.0 if state == "CONVERGED" else None,
            "reason": "synthetic", "sigma_kind": evidence.SIGMA_KIND.get(state)}


def conv(fine, sigma=1e-8):
    """A CONVERGED ladder (the levels repeat the fine value: they are not used by an ESTIMATE decision)."""
    return lad("CONVERGED", sigma, [fine] * 3)


def nona(fine, coarse_off=0.0, medium_off=0.0, spread=1e-3):
    """A NON_ASYMPTOTIC ladder: levels (fine + coarse_off, fine + medium_off, fine), sigma_num the descriptive spread
    (inflated by default, as a spread can be)."""
    return lad("NON_ASYMPTOTIC", spread, [fine + coarse_off, fine + medium_off, fine])


def comp(w, re=None, im=None, meth=(1e-7, 1e-7), ctl=(1e-9, 1e-9), cs="ASSESSED", amp=0.1, **kw):
    """A stable component as signatures._ringing stores it (CONVERGED ladders with sigma 1e-8 by default)."""
    w = complex(w)
    c = {"omega": [w.real, w.imag], "re": re or conv(w.real), "im": im or conv(w.imag),
         "sigma_method_re": meth[0], "sigma_method_im": meth[1], "sigma_controls_re": ctl[0],
         "sigma_controls_im": ctl[1], "controls_state": cs, "tail_like": w.real < rules.TAIL_RE_MAX,
         "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0],
         "amplitude_at_start_over_A_ref": amp, "non_oscillatory": w.real < rules.TAIL_RE_MAX, "bh_qnm_like": False,
         "matched_mode": None, "verified_mode": None, "unlisted": True, "cavity_pole": True, "root_check": None}
    c.update(kw)
    return c


def mode(w, sigma=1e-12, bid="m"):
    return types.SimpleNamespace(omega=complex(w), sigma_num=sigma, branch_id=bid, family="x")


def one_row(c, m):
    return ringing.compare_with_modes([c], [m])[0]


def fake_modes(roots, evidence_state="VERIFIED_BY_VARIATION", sigma=1e-12):
    """Pole-solver stand-in: ``roots`` maps a family ("single", "even", "odd") to its root (absent: no convergence)."""
    m = types.SimpleNamespace(TOLERANCE={"GS": 1e-10, "WH": 1e-10}, CONTOUR_VARIANTS=())
    m.gs_residual = lambda z, value, **kw: ("single", z)
    m.wh_residual = lambda z, value, fam, **kw: (fam, z)

    def solve(res, seed, tol):
        r = roots.get(res(seed)[0])
        return (seed if r is None else complex(r)), 1.0, r is not None
    m.solve = solve
    m.variation = lambda res, w, tol, variants: {"evidence": evidence_state, "sigma_num": sigma}
    return m


def check(model, c, roots, **k):
    with mock.patch.object(rootcheck, "_modes", lambda: fake_modes(roots, **k)):
        return rootcheck.check_component(model, 0.44, c)


def measure(v, state="CONVERGED", sigma=None, levels=None, ctl=1e-9, interp=1e-10):
    """An amplitude measure as measures.per_level writes it."""
    return {"value": v, "state": state, "sigma_num": 1e-6 * v if sigma is None else sigma,
            "p_obs": 4.0 if state == "CONVERGED" else None, "levels": list(levels) if levels else [v] * 3,
            "sigma_kind": evidence.SIGMA_KIND.get(state), "controls_state": "ASSESSED", "sigma_controls": ctl,
            "interp_state": "ASSESSED", "sigma_interp": interp}


def sig(model, comps, amps=None, pulses=None):
    a = {"A_res_L": measure(0.1), "A_res_PR": measure(0.2), "E_res_frac_L": measure(0.01), "A_ref": measure(0.6),
         "controls": {"state": "ASSESSED", "sum_abs": {"A_res_L": 1e-9, "A_res_PR": 1e-9}}}
    a.update(amps or {})
    return {"model": model, "class": {"label": "X"}, "ringing": {"stable_components": comps}, "amplitudes": a,
            "onset": {"measured": {"0.001": {"value": 140.0}}},
            "pulses": {"pulses": pulses or [], "search_state": "COMPLETE"}, "windows": {}, "warnings": {},
            "delays": {"tau_corr": {"tau_corr_at_omega_c": 200.0, "omega_c": 0.37}}}


# ------------------------------------------------------------------ the retired rule (references for (a) and (e))
def old_ringing_sigma(c, part):
    """ringing.component_sigma before: the ladder's sigma_num whatever its state, + method (+ controls if ASSESSED)."""
    cs = c.get("controls_state")
    if cs == "LOST_IN_CONTROL":
        return None
    num, meth = c[part]["sigma_num"], c.get(f"sigma_method_{part}")
    if cs == "ASSESSED":
        return evidence.combine(num, meth, c.get(f"sigma_controls_{part}"))
    return evidence.combine(num, meth)


def old_mode_state(c, m):
    d = complex(*c["omega"]) - m.omega
    s = [evidence.combine(old_ringing_sigma(c, p), m.sigma_num) for p in ("re", "im")]
    if None in s:
        return "SEEN_UNQUANTIFIED", None
    return ("CONSISTENT" if abs(d.real) <= K * s[0] and abs(d.imag) <= K * s[1] else "TENSION"), s


def old_within(c, omega, rel=rules.BH_QNM_LIKE_REL, use_sigma=True):
    base = rel * abs(omega)
    tol = {}
    for p in ("re", "im"):
        s = old_ringing_sigma(c, p) if use_sigma else None
        tol[p] = base if s is None else max(base, K * s)
    d = complex(*c["omega"]) - omega
    if abs(d) < base:
        return True
    return (tol["re"] > base or tol["im"] > base) and abs(d.real) <= tol["re"] and abs(d.imag) <= tol["im"]


def old_rc_sigma(c, part, controls_term=True):
    """rootcheck.component_sigma before (controls only when ASSESSED; ``controls_term`` False: refinement + method)."""
    ctl = c.get(f"sigma_controls_{part}") if c.get("controls_state") == "ASSESSED" else None
    return evidence.combine(c[part]["sigma_num"], c.get(f"sigma_method_{part}"), *((ctl,) if controls_term else ()))


def old_root_state(c, root, s):
    """rootcheck.check_component before, for one converged, verified family: (state, basis)."""
    d = complex(root) - complex(*c["omega"])
    full = [old_rc_sigma(c, p) for p in ("re", "im")]
    if None not in full:
        ok = abs(d.real) <= K * (full[0] + s) and abs(d.imag) <= K * (full[1] + s)
        return ("CONFIRMED_POLE" if ok else "ROOT_NEARBY_TENSION"), "COMPLETE"
    known = [old_rc_sigma(c, p, False) for p in ("re", "im")]
    if c.get("controls_state") == "NOT_ASSESSED" and None not in known:
        ok = abs(d.real) <= K * (known[0] + s) and abs(d.imag) <= K * (known[1] + s)
        return ("CONFIRMED_POLE" if ok else "ROOT_FOUND_COMPARISON_UNQUANTIFIED"), "REFINEMENT_ONLY"
    return "ROOT_FOUND_COMPARISON_UNQUANTIFIED", None


def old_pair(c, b):
    """controls._compare_pair before: (state, combined_sigma or known-terms sigma, known_terms state)."""
    d = complex(*b["omega"]) - complex(*c["omega"])
    within = lambda s: abs(d.real) <= K * s[0] and abs(d.imag) <= K * s[1]
    full = [[old_rc_sigma(x, p) for x in (c, b)] for p in ("re", "im")]
    if any(None in f for f in full):
        known = [evidence.combine(c[p]["sigma_num"], c[f"sigma_method_{p}"], b[p]["sigma_num"], b[f"sigma_method_{p}"])
                 for p in ("re", "im")]
        return "UNQUANTIFIED", known, ("WITHIN" if within(known) else "OUTSIDE")
    s = [f[0] + f[1] for f in full]
    nonconv = any(x[p]["state"] != "CONVERGED" for x in (c, b) for p in ("re", "im"))
    return ("DESCRIPTIVE" if nonconv else "UNCHANGED" if within(s) else "CHANGED"), s, ("WITHIN" if within(s) else
                                                                                          "OUTSIDE")


def rand_conv(rng, w, cs):
    """A random all-CONVERGED component near w (sigma terms log-uniform over five decades)."""
    lg = lambda: float(10 ** rng.uniform(-10, -5))
    return comp(w, re=conv(w.real, lg()), im=conv(w.imag, lg()), meth=(lg(), lg()), ctl=(lg(), lg()), cs=cs)


# ------------------------------------------------------------------ ringing: component terms
class ComponentSigma(unittest.TestCase):
    def test_only_a_converged_ladder_gives_a_sigma(self):
        c = comp(W)
        s, b = ringing.component_sigma(c, "re")
        self.assertEqual(b, "COMPLETE")
        self.assertEqual(s, old_ringing_sigma(c, "re"))                        # same terms, same order
        self.assertEqual(ringing.component_terms(c, "re"), (1e-7 + 1e-9, "COMPLETE"))
        na = comp(W, re=nona(W.real))
        self.assertEqual(ringing.component_sigma(na, "re"), (None, "LEVELS"))  # the spread is never summed
        self.assertEqual(ringing.component_terms(na, "re"), (1e-7 + 1e-9, "COMPLETE"))
        self.assertEqual(ringing.component_sigma(comp(W, re=lad("UNQUANTIFIED", None, [0.4] * 3)), "re"),
                         (None, evidence.UNQUANTIFIED))
        self.assertEqual(ringing.component_sigma(comp(W, cs="LOST_IN_CONTROL"), "re"), (None, "LOST_IN_CONTROL"))
        self.assertEqual(ringing.component_terms(comp(W, cs="NOT_ASSESSED"), "im"), (1e-7, "REFINEMENT_ONLY"))
        self.assertEqual(ringing.component_terms(comp(W, meth=(None, 1e-7)), "re"), (None, evidence.UNQUANTIFIED))
        self.assertEqual(ringing.component_terms(comp(W, ctl=(1e-9, None)), "im"), (None, evidence.UNQUANTIFIED))


# ------------------------------------------------------------------ ringing.compare_with_modes
class ModeComparison(unittest.TestCase):
    def test_a_inflated_spread_no_longer_makes_a_match_consistent(self):
        # every level of Re lies 1e-4 from the pole; the method/control/pole terms are ~1e-7: a tension.  The retired
        # rule added the 1e-3 descriptive spread to the uncertainty and called it CONSISTENT
        c = comp(W + 1e-4, re=nona(W.real + 1e-4, 2e-9, -1e-9, spread=1e-3))
        m = mode(W)
        self.assertEqual(old_mode_state(c, m)[0], "CONSISTENT")
        r = one_row(c, m)
        self.assertEqual((r["state"], r["refinement_mode"], r["basis"]), ("TENSION", ["LEVELS", "ESTIMATE"], "COMPLETE"))
        self.assertAlmostEqual(r["combined_sigma"][0], 1e-7 + 1e-9 + 1e-12, delta=1e-22)   # no refinement term
        self.assertEqual(len(r["level_differences"]["re"]), 3)
        self.assertIsNone(r["level_differences"]["im"])
        self.assertEqual(c["re"]["sigma_num"], 1e-3)                                      # the record is kept

    def test_b_negligible_spread_decides_as_an_estimate_would(self):
        for off, want in ((1e-7, "CONSISTENT"), (1e-5, "TENSION")):
            est = one_row(comp(W + off, re=conv(W.real + off, 1e-12)), mode(W))
            lev = one_row(comp(W + off, re=nona(W.real + off, 1e-13, -1e-13, spread=1e-13)), mode(W))
            self.assertEqual((est["state"], lev["state"]), (want, want), off)
            self.assertEqual(lev["refinement_mode"], ["LEVELS", "ESTIMATE"])

    def test_c_level_dependent_match_decides_nothing(self):
        # coarse level 1e-5 from the pole (beyond 3 x ~1e-7), medium and fine within: changes with resolution
        c = comp(W, re=nona(W.real, 1e-5, 1e-8))
        r = one_row(c, mode(W))
        self.assertEqual(r["state"], "SEEN_LEVEL_DEPENDENT")
        self.assertNotIn(r["state"], ("CONSISTENT", "TENSION"))
        self.assertEqual(r["basis"], "COMPLETE")
        # downstream: a level-dependent match is not a verified pole and not 'not a pole'
        c.update(matched_mode={"branch_id": "m", "state": r["state"], "basis": r["basis"]}, unlisted=False)
        self.assertIsNone(signatures._cavity_pole(c, True)[0])
        # BEYOND on another axis still decides: a tension
        c2 = comp(W + 1e-4j, re=nona(W.real, 1e-5, 1e-8))
        self.assertEqual(one_row(c2, mode(W))["state"], "TENSION")

    def test_d_unquantified_ladder_or_unknown_term_decides_nothing(self):
        cases = [(comp(W, re=lad("UNQUANTIFIED", None, [W.real] * 3)), "re.sigma_num"),
                 (comp(W, im=lad("NON_ASYMPTOTIC", 1e-6, [W.imag, math.nan, W.imag])), "im.levels"),
                 (comp(W, re=nona(W.real), meth=(None, 1e-7)), "sigma_method_re"),
                 (comp(W, re=nona(W.real), ctl=(None, 1e-9)), "sigma_controls_re"),
                 (comp(W, re=nona(W.real), cs="LOST_IN_CONTROL"), "LOST_IN_CONTROL")]
        for c, why in cases:
            r = one_row(c, mode(W))
            self.assertEqual(r["state"], "SEEN_UNQUANTIFIED", why)
            self.assertIn(why, r["missing"])
            self.assertIsNone(r["combined_sigma"])
        r = one_row(comp(W, re=nona(W.real)), mode(W, sigma=None))
        self.assertEqual((r["state"], r["missing"]), ("SEEN_UNQUANTIFIED", ["mode.sigma_num"]))
        # a NON_ASYMPTOTIC ladder with its levels is not missing
        self.assertEqual(one_row(comp(W, re=nona(W.real, 1e-9, 1e-9)), mode(W))["state"], "CONSISTENT")

    def test_e_all_converged_decide_as_before(self):
        rng = np.random.default_rng(11)
        for k in range(400):
            cs = ("ASSESSED", "NOT_ASSESSED", None)[k % 3]
            c = rand_conv(rng, W, cs)
            m = mode(W, float(10 ** rng.uniform(-12, -6)))
            s_old = old_mode_state(c, m)[1]
            d = complex(K * s_old[0] * rng.uniform(-2, 2), K * s_old[1] * rng.uniform(-2, 2))
            c["omega"] = [(W + d).real, (W + d).imag]
            c["re"]["levels"], c["im"]["levels"] = [c["omega"][0]] * 3, [c["omega"][1]] * 3
            r = one_row(c, m)
            st, s = old_mode_state(c, m)
            self.assertEqual(r["state"], st, (k, d))
            self.assertEqual(r["refinement_mode"], ["ESTIMATE", "ESTIMATE"])
            self.assertEqual(r["basis"], "COMPLETE" if cs == "ASSESSED" else "REFINEMENT_ONLY")
            for a, b in zip(r["combined_sigma"], s):
                self.assertLessEqual(abs(a - b), 1e-12 * b)
            self.assertEqual(r["level_differences"], {"re": None, "im": None})


# ------------------------------------------------------------------ ringing.tolerance / is_bh_like / find
class BHLikeness(unittest.TestCase):
    def test_a_inflated_spread_no_longer_widens_the_tolerance(self):
        # 2e-3 from the BH mode in Re on every level (outside the 3.8e-4 disc); method 1e-7: not BH-like.  The retired
        # rule widened Re to 3 x (1e-3 spread + ...) and called it BH-like
        off = BH + 2e-3
        c = comp(off, re=nona(off.real, 1e-9, -1e-9, spread=1e-3), cs=None)
        self.assertTrue(old_within(c, BH))
        self.assertFalse(ringing.is_bh_like(c))
        self.assertIsNone(ringing.find([c], BH))
        tol = ringing.tolerance(c, BH)
        self.assertEqual((tol["basis_re"], tol["state_re"], tol["re"]), ("RELATIVE", "BEYOND", BASE))
        self.assertEqual(tol["refinement_mode"], ["LEVELS", "ESTIMATE"])
        self.assertFalse(ringing.bh_like([c])["within_tolerance"])

    def test_b_negligible_spread_widens_like_an_estimate(self):
        # the method term (1e-3) widens Re to 3e-3: BH-like either way
        off = BH + 2e-3
        est = comp(off, re=conv(off.real, 1e-12), meth=(1e-3, 1e-7), cs=None)
        lev = comp(off, re=nona(off.real, 1e-13, -1e-13, spread=1e-13), meth=(1e-3, 1e-7), cs=None)
        self.assertTrue(ringing.is_bh_like(est) and ringing.is_bh_like(lev))
        tol = ringing.tolerance(lev, BH)
        self.assertEqual(tol["basis_re"], "K_SIG_SIGMA_REFINEMENT_ONLY_LEVELS")
        self.assertEqual(ringing.tolerance(est, BH)["basis_re"], "K_SIG_SIGMA_REFINEMENT_ONLY_ESTIMATE")
        self.assertIs(ringing.find([lev], BH), lev)

    def test_c_level_dependent_acceptance_decides_nothing(self):
        # widened Re tolerance 3e-3: the fine and medium levels lie within, the coarse level (4.5e-3) beyond
        off = BH + 2e-3
        c = comp(off, re=nona(off.real, 2.5e-3, 0.0), meth=(1e-3, 1e-7), cs=None)
        tol = ringing.tolerance(c, BH)
        self.assertEqual(tol["state_re"], evidence.LEVEL_DEPENDENT)
        self.assertEqual(len(tol["level_differences"]["re"]), 3)
        self.assertFalse(ringing.is_bh_like(c))
        self.assertIsNone(ringing.find([c], BH))
        # the registered disc needs no sigma, but a NON_ASYMPTOTIC ladder is decided on each of its levels: inside
        # the disc on every level is BH-like whatever the descriptive spread; a coarse level far outside makes
        # BH-likeness change with resolution (LEVEL_DEPENDENT: not decisive, so not BH-like and not 'another pole')
        w = BH * (1 + 1e-5)
        inside = comp(w, re=nona(w.real, 1e-5, 0.0, spread=1e2), cs=None)
        self.assertTrue(ringing.is_bh_like(inside))
        self.assertEqual(ringing.bh_likeness_state(inside), evidence.WITHIN)
        straddle = comp(w, re=nona(w.real, 1e-2, 0.0), cs=None)
        self.assertFalse(ringing.is_bh_like(straddle))
        self.assertEqual(ringing.bh_likeness_state(straddle), evidence.LEVEL_DEPENDENT)
        lk = ringing.likeness(straddle, BH)
        self.assertEqual((lk["refinement_mode"], lk["accepted"]), (evidence.LEVELS, [False, True, True]))
        # every level outside, no widening: BEYOND
        far = comp(BH + 2e-3, re=nona((BH + 2e-3).real, 1e-4, 0.0), cs=None)
        self.assertEqual(ringing.bh_likeness_state(far), evidence.BEYOND)

    def test_d_unknown_terms_never_widen_nor_reject(self):
        """An unknown term (a missing method term, a lost control) or a missing level leaves an axis's tolerance open
        above the disc radius (a non-negative term can only widen it): basis UNKNOWN_TERM, never a known widening and
        never BEYOND (re-audit F3/I4-F3).  An UNQUANTIFIED ladder with three finite levels and known other terms is
        decided on its levels against those terms alone (never more decisively than a NON_ASYMPTOTIC ladder)."""
        off = BH + 2e-3
        c = comp(off, re=lad("UNQUANTIFIED", None, [off.real] * 3), meth=(1e-3, 1e-7), cs=None)
        tol = ringing.tolerance(c, BH)
        self.assertEqual((tol["basis_re"], tol["refinement_mode"][0], tol["state_re"]),
                         ("K_SIG_SIGMA_REFINEMENT_ONLY_LEVELS", evidence.LEVELS, evidence.WITHIN))
        self.assertAlmostEqual(tol["re"], rules.K_SIG * 1e-3, delta=1e-15)
        self.assertTrue(ringing.is_bh_like(c))
        for c in (comp(off, re=nona(off.real), meth=(None, 1e-7), cs=None),
                  comp(off, re=lad("NON_ASYMPTOTIC", 1e-3, [off.real, None, off.real]), meth=(1e-3, 1e-7), cs=None),
                  comp(off, re=nona(off.real), meth=(1e-3, 1e-7), cs="LOST_IN_CONTROL"),
                  comp(off, re=lad("UNQUANTIFIED", None, [off.real] * 3), meth=(None, 1e-7), cs=None)):
            tol = ringing.tolerance(c, BH)
            self.assertEqual((tol["re"], tol["basis_re"], tol["state_re"]), (BASE, "UNKNOWN_TERM", None))
            lk = ringing.likeness(c, BH)
            self.assertEqual((lk["state"], lk["widened"]), (evidence.UNQUANTIFIED, False))
            self.assertFalse(ringing.is_bh_like(c))
            self.assertNotEqual(ringing.bh_likeness_state(c), evidence.BEYOND)
        # every value inside the radius: WITHIN whatever the unknown term
        ins = BH + 1e-4
        c = comp(ins, re=nona(ins.real), meth=(None, 1e-7), cs=None)
        self.assertEqual((ringing.tolerance(c, BH)["basis_re"], ringing.tolerance(c, BH)["state_re"]),
                         ("UNKNOWN_TERM", evidence.WITHIN))
        self.assertTrue(ringing.is_bh_like(c))
        # inside the radius on each axis but outside the disc, with the Re term unknown: an UNKNOWN_TERM axis is never
        # a known widening (it used to count as one when its values lay within the radius), so undecided
        sq = BH + complex(3.5e-4, 3.5e-4)
        self.assertTrue(abs(sq - BH) > BASE > 3.5e-4)
        c = comp(sq, re=nona(sq.real), meth=(None, 1e-7), cs=None)
        lk = ringing.likeness(c, BH)
        self.assertEqual((lk["tolerance"]["basis_re"], lk["tolerance"]["state_re"]), ("UNKNOWN_TERM", evidence.WITHIN))
        self.assertEqual((lk["widened"], lk["state"]), (False, evidence.UNQUANTIFIED))
        self.assertFalse(ringing.is_bh_like(c))
        # a known axis beyond its tolerance decides, whatever the unknown one
        far_im = BH + complex(2e-3, 5e-3)
        self.assertEqual(ringing.bh_likeness_state(comp(far_im, re=nona(far_im.real), meth=(None, 1e-7), cs=None)),
                         evidence.BEYOND)
        # use_sigma False: the disc alone
        lev = comp(off, re=nona(off.real, 0.0, 0.0), meth=(1e-3, 1e-7), cs=None)
        self.assertIsNone(ringing.find([lev], BH, use_sigma=False))
        self.assertEqual(ringing.near([lev], BH, use_sigma=False)["state"], "NOT_FOUND")

    def test_the_stored_state_and_its_readers(self):
        """signatures stores bh_qnm_like_state (WITHIN / BEYOND / LEVEL_DEPENDENT) beside the flag (True exactly when
        WITHIN); a level-dependent component is neither the subtracted mode nor an object pole in controls."""
        from eco_signatures import controls
        w = BH * (1 + 1e-5)
        straddle = comp(w, re=nona(w.real, 1e-2, 0.0), cs=None, unlisted=True, cavity_pole=None)
        straddle["bh_qnm_like_state"] = ringing.bh_likeness_state(straddle)
        straddle["bh_qnm_like"] = straddle["bh_qnm_like_state"] == evidence.WITHIN
        self.assertEqual(controls.category(straddle, "GS"), "bh_likeness_undecided")
        inside = comp(w, cs=None, unlisted=False, cavity_pole=False)
        inside["bh_qnm_like_state"] = ringing.bh_likeness_state(inside)
        inside["bh_qnm_like"] = inside["bh_qnm_like_state"] == evidence.WITHIN
        self.assertEqual(controls.category(inside, "GS"), "subtracted_bh_mode")
        far = comp(BH + 0.1, cs=None, unlisted=True)
        far["bh_qnm_like_state"] = ringing.bh_likeness_state(far)
        self.assertEqual(far["bh_qnm_like_state"], evidence.BEYOND)
        self.assertEqual(controls.category(far, "GS"), "object_pole")
        # a verified pole identifies it (cavity_pole True: a CONSISTENT match or a confirmed root), as in
        # signatures._cavity_pole, whatever its BH-likeness
        self.assertEqual(controls.category({**straddle, "cavity_pole": True}, "GS"), "object_pole")
        self.assertEqual(controls.category(straddle, "BS"), "bh_likeness_undecided")
        # an unknown term (here a lost control) outside the disc: UNQUANTIFIED, undecided alike (re-audit F3/I4-F3; it
        # used to be BEYOND and so an object pole of GS, or another component of BS)
        lost = comp(BH + 2e-3, re=nona((BH + 2e-3).real), cs="LOST_IN_CONTROL", unlisted=True, cavity_pole=None,
                    root_check=None)
        lost["bh_qnm_like_state"] = ringing.bh_likeness_state(lost)
        lost["bh_qnm_like"] = lost["bh_qnm_like_state"] == evidence.WITHIN
        self.assertEqual(lost["bh_qnm_like_state"], evidence.UNQUANTIFIED)
        for model in ("GS", "WH", "BS"):
            self.assertEqual(controls.category(lost, model), "bh_likeness_undecided", model)
        # signatures._cavity_pole: neither the subtracted mode nor a pole, unless a verified root identifies it
        cp, why = signatures._cavity_pole(lost, True)
        self.assertIsNone(cp)
        self.assertIn("is not decided (an unknown term or missing refinement levels", why)
        cp, why = signatures._cavity_pole(straddle, True)
        self.assertIsNone(cp)
        self.assertIn("changes with resolution", why)
        confirmed = {"state": "CONFIRMED_POLE", "basis": "COMPLETE"}
        self.assertIs(signatures._cavity_pole({**lost, "root_check": confirmed}, True)[0], True)
        self.assertIs(signatures._cavity_pole({**lost, "root_check": None}, False)[0], False)     # no cavity at all

    def test_e_all_converged_decide_as_before(self):
        rng = np.random.default_rng(12)
        for k in range(600):
            cs = ("ASSESSED", "NOT_ASSESSED", None)[k % 3]
            d = complex(*(BASE * rng.uniform(-4, 4, 2)))
            w = BH + d
            lg = lambda: float(BASE * 10 ** rng.uniform(-3, 0.3))
            c = comp(w, re=conv(w.real, lg()), im=conv(w.imag, lg()), meth=(lg(), lg()), ctl=(lg(), lg()), cs=cs)
            self.assertEqual(ringing.is_bh_like(c), old_within(c, BH), (k, d))
            self.assertEqual(ringing.bh_likeness_state(c), evidence.WITHIN if old_within(c, BH) else evidence.BEYOND)
            self.assertEqual(ringing._within(c, BH, rules.BH_QNM_LIKE_REL, False), old_within(c, BH, use_sigma=False))
            tol = ringing.tolerance(c, BH)
            for p in ("re", "im"):
                s = old_ringing_sigma(c, p)
                self.assertLessEqual(abs(tol[p] - max(BASE, K * s)), 1e-12 * tol[p])


# ------------------------------------------------------------------ rootcheck
class RootCheck(unittest.TestCase):
    def test_a_inflated_spread_no_longer_confirms_a_pole(self):
        # the root lies 1e-4 from every refinement level of Re (terms ~1e-7): a tension.  The retired rule summed the
        # 1e-3 descriptive spread and confirmed the pole
        c = comp(W, re=nona(W.real, 1e-9, -1e-9, spread=1e-3))
        root = W + 1e-4
        self.assertEqual(old_root_state(c, root, 1e-12), ("CONFIRMED_POLE", "COMPLETE"))
        r = check("GS", c, {"single": root})
        self.assertEqual((r["state"], r["basis"], r["refinement_mode"]),
                         ("ROOT_NEARBY_TENSION", "COMPLETE", ["LEVELS", "ESTIMATE"]))
        self.assertEqual(r["axis_states"], ["BEYOND", "WITHIN"])
        self.assertAlmostEqual(r["component_sigma"][0], 1e-7 + 1e-9, delta=1e-22)       # method + controls
        self.assertEqual(r["component_levels"]["re"], c["re"]["levels"])
        self.assertEqual(len(r["level_differences"]["re"]), 3)
        self.assertIsNone(r["level_differences"]["im"])
        # with the controls NOT_ASSESSED the known terms decide BEYOND: no verdict (it used to confirm)
        c = comp(W, re=nona(W.real, 1e-9, -1e-9, spread=1e-3), cs="NOT_ASSESSED")
        self.assertEqual(old_root_state(c, root, 1e-12), ("CONFIRMED_POLE", "REFINEMENT_ONLY"))
        r = check("GS", c, {"single": root})
        self.assertEqual((r["state"], r["basis"], r["known_terms_state"]),
                         ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", "REFINEMENT_ONLY", "TENSION"))
        self.assertEqual(r["component_sigma"], [None, None])
        self.assertAlmostEqual(r["component_sigma_known_terms"][0], 1e-7, delta=1e-22)

    def test_a_inflated_spread_no_longer_hides_another_family(self):
        # the odd parity converges 1e-4 away (every level beyond): another pole of that parity, not an ambiguity
        c = comp(W, re=nona(W.real, 1e-9, -1e-9, spread=1e-3))
        r = check("WH", c, {"even": W + 1e-9, "odd": W + 1e-4})
        self.assertEqual((r["state"], r["family"], r["basis"]), ("CONFIRMED_POLE", "even", "COMPLETE"))
        self.assertEqual([o["family"] for o in r["other_family_roots"]], ["odd"])
        self.assertTrue(rootcheck._decisively_apart({"root": [(W + 1e-4).real, W.imag], "evidence": rootcheck.VERIFIED,
                                                     "sigma_num": 1e-12}, c))

    def test_b_negligible_spread_decides_as_an_estimate_would(self):
        for off, want in ((1e-7, "CONFIRMED_POLE"), (1e-5, "ROOT_NEARBY_TENSION")):
            est = check("GS", comp(W, re=conv(W.real, 1e-13)), {"single": W + off})
            lev = check("GS", comp(W, re=nona(W.real, 1e-13, -1e-13, spread=1e-13)), {"single": W + off})
            self.assertEqual((est["state"], lev["state"]), (want, want), off)
            self.assertEqual((est["basis"], lev["basis"]), ("COMPLETE", "COMPLETE"))
        lev = check("GS", comp(W, re=nona(W.real, 1e-13, 0.0, spread=1e-13), cs="NOT_ASSESSED"), {"single": W + 1e-7})
        self.assertEqual((lev["state"], lev["basis"], lev["known_terms_state"]),
                         ("CONFIRMED_POLE", "REFINEMENT_ONLY", "CONSISTENT"))

    def test_c_level_dependent_root_decides_nothing(self):
        c = comp(W, re=nona(W.real, 1e-5, 1e-8))          # coarse level 1e-5 from the root, medium and fine within
        r = check("GS", c, {"single": W})
        self.assertEqual((r["state"], r["basis"], r["axis_states"]),
                         ("ROOT_FOUND_LEVEL_DEPENDENT", "COMPLETE", [evidence.LEVEL_DEPENDENT, "WITHIN"]))
        self.assertIsNone(signatures._cavity_pole({**c, "root_check": r}, True)[0])   # undecided, not a pole either
        r = check("GS", {**c, "controls_state": "NOT_ASSESSED"}, {"single": W})
        self.assertEqual((r["state"], r["basis"], r["known_terms_state"]),
                         ("ROOT_FOUND_LEVEL_DEPENDENT", "REFINEMENT_ONLY", evidence.LEVEL_DEPENDENT))
        # a level-dependent far root cannot separate a parity: still ambiguous
        self.assertEqual(check("WH", c, {"even": W, "odd": W + 1e-8})["state"], "AMBIGUOUS_FAMILY")
        far = comp(W, re=nona(W.real, -2e-5, 0.0))         # Re levels (W - 2e-5, W, W)
        far_root = {"root": [W.real + 1e-5, W.imag], "evidence": rootcheck.VERIFIED, "sigma_num": 1e-12}
        self.assertTrue(rootcheck._decisively_apart(far_root, far))      # 3e-5, 1e-5, 1e-5 away: beyond on every level
        at_coarse = {**far_root, "root": [W.real - 2e-5, W.imag]}        # at the coarse level, 2e-5 from the others
        self.assertEqual(rootcheck.decide_part(far, "re", W.real - 2e-5, 1e-12)["level_states"],
                         ["WITHIN", "BEYOND", "BEYOND"])
        self.assertFalse(rootcheck._decisively_apart(at_coarse, far))

    def test_d_unquantified_ladder_or_unknown_term_decides_nothing(self):
        unq = comp(W, re=lad("UNQUANTIFIED", None, [W.real] * 3))
        r = check("GS", unq, {"single": W})
        self.assertEqual((r["state"], r["basis"]), ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", None))
        self.assertIn("component.re.refinement", r["missing"])
        nolev = comp(W, re=lad("NON_ASYMPTOTIC", 1e-8, [W.real, math.nan, W.real]))
        self.assertIn("component.re.refinement", check("GS", nolev, {"single": W})["missing"])
        self.assertEqual(rootcheck.unknown_terms(comp(W, re=nona(W.real)), "re"), [])   # decided on the levels
        self.assertIsNone(rootcheck.sigma_terms(comp(W, re=nona(W.real)), "re")["refinement"])
        self.assertIsNone(rootcheck.component_sigma(comp(W, re=nona(W.real)), "re"))
        r = check("GS", comp(W, re=nona(W.real), meth=(None, 1e-7)), {"single": W})
        self.assertEqual(r["state"], "ROOT_FOUND_COMPARISON_UNQUANTIFIED")
        self.assertIn("component.re.method", r["missing"])
        r = check("GS", comp(W, re=nona(W.real)), {"single": W}, evidence_state="UNQUANTIFIED", sigma=None)
        self.assertEqual(r["state"], "ROOT_FOUND_COMPARISON_UNQUANTIFIED")
        r = check("GS", comp(W, re=nona(W.real), cs="LOST_IN_CONTROL"), {"single": W})
        self.assertEqual((r["state"], r["basis"]), ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", None))
        r = check("GS", comp(W, re=nona(W.real), cs="NOT_APPLICABLE"), {"single": W})
        self.assertEqual((r["state"], r["basis"]), ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", None))
        # an unknown term never separates a parity
        self.assertEqual(check("WH", unq, {"even": W, "odd": W + 0.3})["state"], "AMBIGUOUS_FAMILY")

    def test_e_all_converged_decide_as_before(self):
        rng = np.random.default_rng(13)
        for k in range(400):
            cs = ("ASSESSED", "NOT_ASSESSED")[k % 2]
            c = rand_conv(rng, W, cs)
            s_root = float(10 ** rng.uniform(-13, -7))
            u = [old_rc_sigma(c, p, cs == "ASSESSED") + s_root for p in ("re", "im")]
            root = W + complex(K * u[0] * rng.uniform(-2, 2), K * u[1] * rng.uniform(-2, 2))
            r = check("GS", c, {"single": root}, sigma=s_root)
            self.assertEqual((r["state"], r["basis"]), old_root_state(c, root, s_root), k)
            self.assertEqual(r["refinement_mode"], ["ESTIMATE", "ESTIMATE"])
            self.assertEqual(r["component_sigma"], [old_rc_sigma(c, p) for p in ("re", "im")])
            self.assertNotIn("level_differences", r)


# ------------------------------------------------------------------ controls._compare_pair (through controls.compare)
class ControlPairs(unittest.TestCase):
    def pole(self, e, c):
        return controls.compare(sig("GS", [e]), sig("GS", [c]))["poles"][0]

    def test_a_inflated_spread_no_longer_makes_a_pair_agree(self):
        # every level of the control lies 1e-6 from the E0 level of the same resolution (terms ~2e-9): changed.  The
        # retired rule summed the 1e-3 spread (DESCRIPTIVE with a WITHIN verdict; WITHIN within the known terms)
        e = comp(W, re=nona(W.real, 1e-9, -1e-9, spread=1e-3), meth=(1e-9, 1e-9), ctl=(1e-11, 1e-11))
        c = comp(W + 1e-6, re=conv(W.real + 1e-6, 1e-12), meth=(1e-9, 1e-9), ctl=(1e-11, 1e-11))
        c["re"]["levels"] = [W.real + 1e-6 + 1e-9, W.real + 1e-6 - 1e-9, W.real + 1e-6]
        self.assertEqual(old_pair(e, c)[::2], ("DESCRIPTIVE", "WITHIN"))
        p = self.pole(e, c)
        self.assertEqual((p["state"], p["refinement_mode"]), ("CHANGED", ["LEVELS", "ESTIMATE"]))
        self.assertAlmostEqual(p["combined_sigma"][0], 2e-9 + 2e-11, delta=1e-24)
        self.assertNotIn("descriptive_comparison", p)
        self.assertEqual(p["not_converged"], ["e0.re"])
        # the known-terms record (controls NOT_ASSESSED on the control side) is decided the same way
        c_na = {**c, "controls_state": "NOT_ASSESSED"}
        self.assertEqual(old_pair(e, c_na)[::2], ("UNQUANTIFIED", "WITHIN"))
        p = self.pole(e, c_na)
        self.assertEqual((p["state"], p["known_terms"]["state"]), ("UNQUANTIFIED", "OUTSIDE"))
        self.assertEqual(p["known_terms"]["refinement_mode"], ["LEVELS", "ESTIMATE"])
        self.assertAlmostEqual(p["known_terms"]["combined_sigma"][0], 2e-9, delta=1e-24)

    def test_b_negligible_spread_decides_as_an_estimate_would(self):
        for off, want in ((1e-9, "UNCHANGED"), (1e-7, "CHANGED")):
            e_est = comp(W, re=conv(W.real, 1e-14), meth=(1e-9, 1e-9), ctl=(1e-11, 1e-11))
            e_lev = comp(W, re=nona(W.real, 1e-14, -1e-14, spread=1e-14), meth=(1e-9, 1e-9), ctl=(1e-11, 1e-11))
            c = comp(W + off, meth=(1e-9, 1e-9), ctl=(1e-11, 1e-11))
            self.assertEqual((self.pole(e_est, c)["state"], self.pole(e_lev, c)["state"]), (want, want), off)

    def test_c_level_dependent_pair_decides_nothing(self):
        e = comp(W, re=nona(W.real, 1e-7, 1e-10), meth=(1e-9, 1e-9), ctl=(1e-11, 1e-11))
        c = comp(W, meth=(1e-9, 1e-9), ctl=(1e-11, 1e-11))
        out = controls.compare(sig("GS", [e]), sig("GS", [c]))
        p = out["poles"][0]
        self.assertEqual(p["state"], evidence.LEVEL_DEPENDENT)
        self.assertEqual(p["axis_states"], [evidence.LEVEL_DEPENDENT, "WITHIN"])
        self.assertEqual((out["object_poles"]["level_dependent"], out["object_poles"]["unchanged"],
                          out["object_poles"]["changed"]), (1, 0, 0))
        p = self.pole(e, {**c, "controls_state": "NOT_ASSESSED"})
        self.assertEqual((p["state"], p["known_terms"]["state"]), ("UNQUANTIFIED", evidence.LEVEL_DEPENDENT))
        # a pole moved beyond the matching gate whose comparison changes with resolution: MOVED, comparison
        # LEVEL_DEPENDENT (not CHANGED)
        e = comp(W, re=nona(W.real, -0.01, 0.0), meth=(2.5e-3, 1e-7))
        moved = W.real * 1.03 + 1j * W.imag
        c = comp(moved, meth=(2.5e-3, 1e-7))
        p = self.pole(e, c)
        self.assertEqual((p["state"], p["comparison_state"]), ("MOVED", evidence.LEVEL_DEPENDENT))

    def test_d_unquantified_ladder_or_unknown_term_decides_nothing(self):
        c = comp(W + 1e-9)
        for e, why in ((comp(W, re=lad("UNQUANTIFIED", None, [W.real] * 3)), "e0.re.refinement"),
                       (comp(W, re=lad("NON_ASYMPTOTIC", 1e-8, [W.real, math.inf, W.real])), "e0.re.refinement"),
                       (comp(W, re=nona(W.real), meth=(None, 1e-7)), "e0.re.method")):
            p = self.pole(e, c)
            self.assertEqual(p["state"], "UNQUANTIFIED", why)
            self.assertIn(why, p["missing"])
            self.assertNotIn("known_terms", p)                     # a non-controls term is unknown
        # a CONVERGED side without its levels cannot join a LEVELS decision
        c_nolev = comp(W + 1e-9)
        del c_nolev["re"]["levels"]
        p = self.pole(comp(W, re=nona(W.real, 1e-10, 0.0)), c_nolev)
        self.assertEqual((p["state"], p["missing"]), ("UNQUANTIFIED", ["control.re.levels"]))
        # NON_ASYMPTOTIC with its levels is not missing
        p = self.pole(comp(W, re=nona(W.real, 1e-10, 0.0)), c)
        self.assertEqual(p["state"], "UNCHANGED")
        self.assertNotIn("missing", p)

    def test_e_all_converged_decide_as_before(self):
        rng = np.random.default_rng(14)
        for k in range(400):
            cs = ("ASSESSED", "NOT_ASSESSED")[k % 2]
            e = rand_conv(rng, W, "ASSESSED")
            c = rand_conv(rng, W, cs)
            st, s, kt = old_pair(e, c)
            d = complex(K * s[0] * rng.uniform(-2, 2), K * s[1] * rng.uniform(-2, 2))
            c["omega"] = [(W + d).real, (W + d).imag]
            st, s, kt = old_pair(e, c)
            p = controls._compare_pair(e, c)
            self.assertEqual(p["state"], st, k)
            got = p["combined_sigma"] if st != "UNQUANTIFIED" else p["known_terms"]["combined_sigma"]
            for a, b in zip(got, s):
                self.assertLessEqual(abs(a - b), 1e-12 * b)
            if st == "UNQUANTIFIED":
                self.assertEqual(p["known_terms"]["state"], kt, k)
                self.assertEqual(p["known_terms"]["refinement_mode"], ["ESTIMATE", "ESTIMATE"])
            self.assertEqual(p["refinement_mode"], ["ESTIMATE", "ESTIMATE"])         # recorded on every row

    def test_rows_that_decide_nothing_record_their_refinement_mode(self):
        """A row UNQUANTIFIED for an unknown term records each axis's refinement mode (ESTIMATE / LEVELS, None where the
        refinement term is unknown) and no level differences, and still no combined_sigma (readers fall back to
        ``known_terms``, which keeps the known-terms decision's own record); decided rows keep the decision's record."""
        na_e = comp(W, re=nona(W.real, 1e-9, -1e-9))
        # controls NOT_ASSESSED on the control side: decided within the known terms only, the Re axis on the levels
        p = controls._compare_pair(na_e, comp(W, cs="NOT_ASSESSED"))
        self.assertEqual((p["state"], p["refinement_mode"], p["level_differences"]),
                         ("UNQUANTIFIED", ["LEVELS", "ESTIMATE"], {"re": None, "im": None}))
        self.assertNotIn("combined_sigma", p)
        self.assertEqual((p["known_terms"]["state"], p["known_terms"]["refinement_mode"]),
                         ("WITHIN", ["LEVELS", "ESTIMATE"]))
        self.assertEqual(len(p["known_terms"]["level_differences"]["re"]), 3)
        # an UNQUANTIFIED control ladder: no refinement mode on that axis, no known-terms block
        p = controls._compare_pair(na_e, comp(W, re=lad("UNQUANTIFIED", None, [W.real] * 3)))
        self.assertEqual((p["state"], p["refinement_mode"], p["level_differences"]),
                         ("UNQUANTIFIED", [None, "ESTIMATE"], {"re": None, "im": None}))
        self.assertNotIn("known_terms", p)
        # a CONVERGED side without the levels that the other side's LEVELS decision needs
        nolev = comp(W)
        del nolev["re"]["levels"]
        p = controls._compare_pair(na_e, nolev)
        self.assertEqual((p["missing"], p["refinement_mode"]), (["control.re.levels"], [None, "ESTIMATE"]))
        # all CONVERGED, a side LOST_IN_CONTROL
        p = controls._compare_pair(comp(W), comp(W, cs="LOST_IN_CONTROL"))
        self.assertEqual((p["state"], p["refinement_mode"], p["level_differences"]),
                         ("UNQUANTIFIED", ["ESTIMATE", "ESTIMATE"], {"re": None, "im": None}))
        # a decided row keeps the decision's record
        p = controls._compare_pair(na_e, comp(W))
        self.assertEqual((p["state"], p["refinement_mode"]), ("UNCHANGED", ["LEVELS", "ESTIMATE"]))
        self.assertEqual(len(p["level_differences"]["re"]), 3)
        self.assertIsNone(p["level_differences"]["im"])
        # a MOVED pole whose comparison is UNQUANTIFIED carries the same record
        moved = W.real * 1.03 + 1j * W.imag
        e = comp(W, re=nona(W.real, -0.01, 0.0), meth=(2.5e-3, 1e-7))
        p = self.pole(e, comp(moved, meth=(2.5e-3, 1e-7), cs="NOT_ASSESSED"))
        self.assertEqual((p["state"], p["comparison_state"], p["refinement_mode"], p["level_differences"]),
                         ("MOVED", "UNQUANTIFIED", ["LEVELS", "ESTIMATE"], {"re": None, "im": None}))

    def test_row_records_follow_the_ladders(self):
        """Every compared row over random ladder and controls states: ``refinement_mode`` is each axis's
        evidence.refinement_mode of its two ladders; a decided row has level differences exactly on its LEVELS axes and
        a combined_sigma; a row UNQUANTIFIED for an unknown term has neither."""
        rng = np.random.default_rng(15)

        def ladder(v):
            kind = rng.choice(["conv", "na", "na_nolev", "unq", "conv_nolev"], p=[0.4, 0.4, 0.2 / 3, 0.2 / 3, 0.2 / 3])
            if kind == "conv":
                return conv(v, 1e-9)
            if kind == "na":
                return nona(v, float(rng.uniform(-1e-7, 1e-7)), float(rng.uniform(-1e-7, 1e-7)))
            if kind == "na_nolev":
                return lad("NON_ASYMPTOTIC", 1e-6, [v, math.nan, v])
            if kind == "unq":
                return lad("UNQUANTIFIED", None, [v] * 3)
            x = conv(v, 1e-9)
            del x["levels"]
            return x
        n = {"decided": 0, "undecided": 0}
        for k in range(400):
            wc = W + complex(*rng.uniform(-5e-7, 5e-7, 2))
            cs = [str(x) for x in rng.choice(["ASSESSED", "NOT_ASSESSED", "LOST_IN_CONTROL"], 2, p=[0.7, 0.15, 0.15])]
            e = comp(W, re=ladder(W.real), im=ladder(W.imag), cs=cs[0])
            c = comp(wc, re=ladder(wc.real), im=ladder(wc.imag), cs=cs[1])
            p = controls._compare_pair(e, c)
            modes = [evidence.refinement_mode(e[q], c[q]) for q in ("re", "im")]
            self.assertEqual(p["refinement_mode"], modes, k)
            self.assertEqual(set(p["level_differences"]), {"re", "im"}, k)
            if "missing" in p:
                self.assertEqual(p["state"], "UNQUANTIFIED", k)
                self.assertEqual(p["level_differences"], {"re": None, "im": None}, k)
                self.assertNotIn("combined_sigma", p, k)
                n["undecided"] += 1
            else:
                self.assertIn(p["state"], ("UNCHANGED", "CHANGED", evidence.LEVEL_DEPENDENT), k)
                self.assertNotIn(None, modes, k)
                for i, q in enumerate(("re", "im")):
                    self.assertEqual(p["level_differences"][q] is not None, modes[i] == evidence.LEVELS, (k, q))
                self.assertEqual(len(p["combined_sigma"]), 2, k)
                n["decided"] += 1
        self.assertGreater(min(n.values()), 20, n)


# ------------------------------------------------------------------ controls: descriptive records
class ControlRecords(unittest.TestCase):
    def test_amplitude_ratio_uncertainty_uses_estimates_only(self):
        # (a) the NON_ASYMPTOTIC side's spread (0.05) used to enter the relative uncertainty and the lower bound
        e = sig("GS", [], amps={"A_res_PR": measure(0.2, "NON_ASYMPTOTIC", 5e-2, [0.21, 0.19, 0.2])})
        c = sig("GS", [], amps={"A_res_PR": measure(0.3, levels=[0.3, 0.3, 0.3])})
        r = controls.compare(e, c)["amplitude_ratios"]["A_res_PR"]
        self.assertIsNone(r["relative_uncertainty"])
        self.assertNotIn("relative_uncertainty_lower_bound", r)
        self.assertEqual(r["refinement_mode"], evidence.LEVELS)
        self.assertEqual(r["value_levels"], [0.3 / 0.21, 0.3 / 0.19, 0.3 / 0.2])
        self.assertTrue(r["descriptive"])
        self.assertEqual(r["sides"]["e0"]["sigma_num"], 5e-2)                  # kept, labelled
        self.assertEqual(r["sides"]["e0"]["sigma_kind"], "DESCRIPTIVE_SPREAD")
        self.assertTrue(any(m.startswith("e0.sigma_num (NON_ASYMPTOTIC") for m in r["missing"]))
        # (d) an UNQUANTIFIED side: no uncertainty, no level values
        e = sig("GS", [], amps={"A_res_PR": {**measure(0.2), "state": "UNQUANTIFIED", "sigma_num": None}})
        r = controls.compare(e, c)["amplitude_ratios"]["A_res_PR"]
        self.assertIsNone(r["relative_uncertainty"])
        self.assertIsNone(r["refinement_mode"])
        self.assertNotIn("value_levels", r)
        # (e) all CONVERGED: the same relative uncertainty as before
        r = controls.compare(sig("GS", []), c)["amplitude_ratios"]["A_res_PR"]
        want = (2e-7 + 1e-9 + 1e-10) / 0.2 + (3e-7 + 1e-9 + 1e-10) / 0.3
        self.assertAlmostEqual(r["relative_uncertainty"], want, delta=1e-20)
        self.assertEqual(r["refinement_mode"], evidence.ESTIMATE)
        self.assertNotIn("value_levels", r)

    def test_qh_first_packet_shift_sigma_uses_estimates_only(self):
        def pk(t, ladder):
            return [{"t": t, "t_crest": t, "amplitude_over_A_ref": 0.01, "t_levels": ladder}]
        conv_t = lambda t: lad("CONVERGED", 1e-6, [t + 4e-6, t + 2e-7, t])
        e = sig("QH", [], pulses=pk(250.0, lad("NON_ASYMPTOTIC", 0.07, [250.07, 249.93, 250.0])))
        c = sig("QH", [], pulses=pk(250.5, conv_t(250.5)))
        q = controls.compare(e, c)["qh_first_packet"]
        self.assertIsNone(q["shift_sigma_num"])                                # the 0.07 spread is not a sigma
        self.assertEqual(q["shift_refinement_mode"], evidence.LEVELS)
        self.assertEqual(q["t_levels_state"], ["NON_ASYMPTOTIC", "CONVERGED"])
        for a, b in zip(q["shift_levels"], [250.5 + 4e-6 - 250.07, 250.5 + 2e-7 - 249.93, 0.5]):
            self.assertAlmostEqual(a, b, delta=1e-12)
        q = controls.compare(sig("QH", [], pulses=pk(250.0, conv_t(250.0))), c)["qh_first_packet"]
        self.assertEqual((q["shift_sigma_num"], q["shift_refinement_mode"], q["shift_levels"]),
                         (2e-6, evidence.ESTIMATE, None))
        q = controls.compare(sig("QH", [], pulses=pk(250.0, lad("UNQUANTIFIED", None, [250.0] * 3))), c)
        self.assertEqual((q["qh_first_packet"]["shift_sigma_num"], q["qh_first_packet"]["shift_levels"]), (None, None))


if __name__ == "__main__":
    unittest.main()
