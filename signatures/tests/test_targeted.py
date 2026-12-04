"""Targeted additions (not version 1): re-derive each stored decision from the numbers stored beside it, with the
documented rule (no stored outcome is asserted); the stored-result checks are skipped when the results were not
produced, or were produced by other analysis code (their computed_from.code_sha256 differs: regenerate them first).

The refinement rule (evidence.decide) is re-derived here independently: an axis whose ladders are all CONVERGED is
decided on its fine value with the combined uncertainty (ESTIMATE); an axis with a NON_ASYMPTOTIC ladder is decided on
each of its three refinement levels with the other terms alone (LEVELS: the descriptive level spread is never an
uncertainty), the state the levels share, else LEVEL_DEPENDENT (not decisive); an unknown term decides nothing.  The
re-derivation helpers are exercised on synthetic rows and against the producers on synthetic components (always run)."""
import json
import unittest

from eco_signatures import controls, paths, rootcheck, rules

K = rules.K_SIG
PARTS = ("re", "im")
WITHIN, BEYOND, LEVEL_DEPENDENT = "WITHIN", "BEYOND", "LEVEL_DEPENDENT"


# ------------------------------------------------------------------------------------------------ re-derivation
def axis_state(diff, u, mode, levels=None):
    """One axis of "the two values agree", rule |q| <= K_SIG u: ESTIMATE on the fine difference ``diff`` with u (every
    term, CONVERGED refinement estimates included); LEVELS on each of the three level differences with u (the other
    terms only), the state they share, else LEVEL_DEPENDENT; None (no decision) when u is unknown, the mode is
    unknown, or a LEVELS axis lacks its three level differences."""
    if u is None or mode not in ("ESTIMATE", "LEVELS"):
        return None
    if mode == "ESTIMATE":
        return None if diff is None else (WITHIN if abs(diff) <= K * u else BEYOND)
    if not isinstance(levels, (list, tuple)) or len(levels) != 3 or None in levels:
        return None
    sts = {WITHIN if abs(x) <= K * u else BEYOND for x in levels}
    return sts.pop() if len(sts) == 1 else LEVEL_DEPENDENT


def verdict(states):
    """Axis states combined: BEYOND on an axis decides; else LEVEL_DEPENDENT on an axis; else WITHIN; None when an
    axis is undecided."""
    if None in states:
        return None
    return BEYOND if BEYOND in states else LEVEL_DEPENDENT if LEVEL_DEPENDENT in states else WITHIN


def _modes(x):
    return list(x) if isinstance(x, (list, tuple)) and len(x) == 2 else [None, None]


def decision_axes(rec, diff, sigma_key="combined_sigma"):
    """Per-axis states of a stored decision record (``rec`` holds sigma_key, refinement_mode and level_differences)."""
    sig = rec.get(sigma_key) or [None, None]
    modes, lds = _modes(rec.get("refinement_mode")), rec.get("level_differences") or {}
    return [axis_state(diff[k], sig[k], modes[k], lds.get(part)) for k, part in enumerate(PARTS)]


def controls_row_state(p):
    """controls._compare_pair's state of a matched row, from the row's own numbers: with combined_sigma (every term
    known) each axis by its refinement_mode (difference or level_differences against K_SIG x combined_sigma), combined
    by ``verdict``: UNCHANGED / CHANGED / LEVEL_DEPENDENT; without combined_sigma UNQUANTIFIED; None when the stored
    numbers decide nothing although combined_sigma is known (an inconsistent row)."""
    if p.get("combined_sigma") is None:
        return "UNQUANTIFIED"
    v = verdict(decision_axes(p, p["difference"]))
    return {WITHIN: "UNCHANGED", BEYOND: "CHANGED", LEVEL_DEPENDENT: LEVEL_DEPENDENT}.get(v)


def known_terms_state(p):
    """The known-terms comparison of an UNQUANTIFIED controls row re-derived from its own block (WITHIN / OUTSIDE /
    LEVEL_DEPENDENT; None when it decides nothing)."""
    v = verdict(decision_axes(p["known_terms"], p["difference"]))
    return {WITHIN: "WITHIN", BEYOND: "OUTSIDE"}.get(v, v)


def modes_follow_ladders(p) -> bool:
    """A controls row's refinement_mode per axis agrees with the ladder states it records: ESTIMATE only with both
    sides CONVERGED, LEVELS only with no side UNQUANTIFIED and a side NON_ASYMPTOTIC; None (no decision) otherwise."""
    rec = p if p.get("combined_sigma") is not None else (p.get("known_terms") or {})
    for k, part in enumerate(PARTS):
        st = [((p.get("ladders") or {}).get(side) or {}).get(part, {}).get("state") for side in ("e0", "control")]
        mode = _modes(rec.get("refinement_mode"))[k]
        if mode == "ESTIMATE" and any(s != "CONVERGED" for s in st):
            return False
        if mode == "LEVELS" and not (all(s in ("CONVERGED", "NON_ASYMPTOTIC") for s in st)
                                     and "NON_ASYMPTOTIC" in st):
            return False
    return True


def root_apart(trial, row):
    """rootcheck._decisively_apart from a stored row: the root VERIFIED_BY_VARIATION with a sigma_num, the component's
    controls ASSESSED with every term known (component_sigma), and an axis BEYOND (ESTIMATE on the fine value, LEVELS
    on every stored component level with the other terms only).  None when it cannot be re-derived (a LEVELS axis
    whose component levels are not stored)."""
    s = trial.get("sigma_num") if trial.get("evidence") == "VERIFIED_BY_VARIATION" else None
    sig = row.get("component_sigma") or [None, None]
    modes = _modes(row.get("refinement_mode"))
    if s is None or row.get("component_controls_state") != "ASSESSED" or None in sig or None in modes:
        return False
    root, seed, cl = trial["root"], row["component"], row.get("component_levels") or {}
    states = []
    for k, part in enumerate(PARTS):
        lv = None
        if modes[k] == "LEVELS":
            if not (isinstance(cl.get(part), list) and len(cl[part]) == 3):
                return None
            lv = [root[k] - x for x in cl[part]]
        states.append(axis_state(root[k] - seed[k], sig[k] + s, modes[k], lv))
    return BEYOND in states


ROOT_STATE = {"COMPLETE": {WITHIN: "CONFIRMED_POLE", BEYOND: "ROOT_NEARBY_TENSION",
                           LEVEL_DEPENDENT: "ROOT_FOUND_LEVEL_DEPENDENT"},
              "REFINEMENT_ONLY": {WITHIN: "CONFIRMED_POLE", BEYOND: "ROOT_FOUND_COMPARISON_UNQUANTIFIED",
                                  LEVEL_DEPENDENT: "ROOT_FOUND_LEVEL_DEPENDENT"}}
KNOWN_TERMS_STATE = {WITHIN: "CONSISTENT", BEYOND: "TENSION", LEVEL_DEPENDENT: LEVEL_DEPENDENT}


def root_decision(row):
    """(state, known_terms_state) of a decided root-check row, from its numbers: per axis u = the component's sigma
    (component_sigma on a COMPLETE basis, component_sigma_known_terms on a REFINEMENT_ONLY one) + the root's sigma_num;
    a LEVELS axis on its stored level differences (root - level).  None when the row decides nothing."""
    b = row.get("basis")
    key = {"COMPLETE": "component_sigma", "REFINEMENT_ONLY": "component_sigma_known_terms"}.get(b)
    sn = row.get("root_sigma_num")
    if key is None or sn is None:
        return None
    sig = [None if x is None else x + sn for x in row.get(key) or [None, None]]
    v = verdict(decision_axes({**row, "u": sig}, row["difference"], "u"))
    if v is None:
        return None
    return ROOT_STATE[b][v], (KNOWN_TERMS_STATE[v] if b == "REFINEMENT_ONLY" else None)


# ------------------------------------------------------------------------------------------------ synthetic inputs
def _lad(state, sigma, levels):
    return {"state": state, "sigma_num": sigma, "levels": levels, "p_obs": 2.0 if state == "CONVERGED" else None}


def _comp(w, re, im, method=(1e-6, 1e-6), ctl=(1e-6, 1e-6), cstate="ASSESSED"):
    return {"omega": [w.real, w.imag], "re": re, "im": im, "sigma_method_re": method[0], "sigma_method_im": method[1],
            "sigma_controls_re": ctl[0], "sigma_controls_im": ctl[1], "controls_state": cstate,
            "amplitude_at_start_over_A_ref": 0.1, "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0]}


def _conv(v, s=1e-7):
    return _lad("CONVERGED", s, [v - 4 * s, v - s, v])


def _na(v, levels, spread=1.0):
    """A NON_ASYMPTOTIC ladder whose fine level is v; ``spread`` is its descriptive sigma_num (never an uncertainty)."""
    return _lad("NON_ASYMPTOTIC", spread, list(levels[:2]) + [v])


class ReDerivationHelpers(unittest.TestCase):
    def test_axis_state_and_verdict(self):
        self.assertEqual(axis_state(1.0, 1.0, "ESTIMATE"), WITHIN)
        self.assertEqual(axis_state(3.5, 1.0, "ESTIMATE"), BEYOND)
        self.assertEqual(axis_state(0.0, 1.0, "LEVELS", [1.0, 2.0, 3.0]), WITHIN)
        self.assertEqual(axis_state(0.0, 1.0, "LEVELS", [4.0, -5.0, 6.0]), BEYOND)
        self.assertEqual(axis_state(0.0, 1.0, "LEVELS", [1.0, 5.0, 1.0]), LEVEL_DEPENDENT)
        for args in ((1.0, None, "ESTIMATE"), (1.0, 1.0, None), (1.0, 1.0, "LEVELS", None),
                     (1.0, 1.0, "LEVELS", [1.0, None, 1.0]), (1.0, 1.0, "LEVELS", [1.0, 1.0])):
            self.assertIsNone(axis_state(*args), args)
        self.assertEqual(verdict([WITHIN, BEYOND]), BEYOND)
        self.assertEqual(verdict([LEVEL_DEPENDENT, WITHIN]), LEVEL_DEPENDENT)
        self.assertEqual(verdict([LEVEL_DEPENDENT, BEYOND]), BEYOND)
        self.assertIsNone(verdict([WITHIN, None]))

    def test_controls_row_state_on_synthetic_rows(self):
        row = {"difference": [1e-6, 1e-6], "combined_sigma": [1e-6, 1e-6], "refinement_mode": ["ESTIMATE", "LEVELS"],
               "level_differences": {"re": None, "im": [1e-6, 2e-6, 1e-6]}}
        self.assertEqual(controls_row_state(row), "UNCHANGED")
        row["level_differences"]["im"] = [1e-6, 5e-6, 1e-6]                 # one level beyond: changes with resolution
        self.assertEqual(controls_row_state(row), LEVEL_DEPENDENT)
        row["level_differences"]["im"] = [5e-6, 5e-6, 4e-6]
        self.assertEqual(controls_row_state(row), "CHANGED")
        row["level_differences"]["im"] = None                              # LEVELS without its levels: inconsistent
        self.assertIsNone(controls_row_state(row))
        self.assertEqual(controls_row_state({"difference": [1.0, 1.0], "combined_sigma": None}), "UNQUANTIFIED")
        kt = {"difference": [1e-6, 1e-6], "combined_sigma": None,
              "known_terms": {"combined_sigma": [1e-6, 1e-6], "refinement_mode": ["LEVELS", "ESTIMATE"],
                              "level_differences": {"re": [1e-6, 9e-6, 1e-6], "im": None}}}
        self.assertEqual(known_terms_state(kt), LEVEL_DEPENDENT)
        kt["known_terms"]["level_differences"]["re"] = [9e-6, 9e-6, 9e-6]
        self.assertEqual(known_terms_state(kt), "OUTSIDE")

    def test_controls_compare_pair_follows_the_re_derived_rule(self):
        """The producer on synthetic components: an inflated descriptive spread never makes UNCHANGED (the levels
        decide), a negligible spread gives the same state through the levels, a level-dependent outcome is
        LEVEL_DEPENDENT, an UNQUANTIFIED ladder is UNQUANTIFIED, all-CONVERGED is decided on the estimate."""
        w = 0.5 - 0.1j
        e0 = _comp(w, _conv(w.real), _conv(w.imag))
        cases = {   # control Re ladder -> expected state
            "inflated spread, every level beyond": (_na(w.real + 1e-4, [w.real + 1e-4] * 2, spread=1.0), "CHANGED"),
            "negligible spread, every level within": (_na(w.real + 1e-6, [w.real + 1e-6] * 2, spread=1e-12),
                                                     "UNCHANGED"),
            "levels disagree": (_na(w.real + 1e-6, [w.real + 1e-4, w.real + 1e-6]), LEVEL_DEPENDENT),
            "unquantified": (_lad("UNQUANTIFIED", None, None), "UNQUANTIFIED"),
            "all converged, beyond": (_conv(w.real + 1e-4), "CHANGED"),
            "all converged, within": (_conv(w.real + 1e-6), "UNCHANGED")}
        for name, (re, want) in cases.items():
            b = _comp(complex(re["levels"][2] if re["levels"] else w.real + 1e-6, w.imag), re, _conv(w.imag))
            row = controls._compare_pair(e0, b)
            self.assertEqual(row["state"], want, name)
            self.assertEqual(controls_row_state(row), row["state"], name)
            self.assertTrue(modes_follow_ladders(row), name)

    def test_rootcheck_decide_part_follows_the_re_derived_rule(self):
        """rootcheck.decide_part on synthetic components against axis_state with u = the component's decision sigma +
        the root's sigma_num (ESTIMATE) or the other terms (LEVELS, on root - level)."""
        w, sn = 0.5 - 0.1j, 1e-7
        comps = {"converged": _conv(w.real), "inflated spread": _na(w.real, [w.real + 1e-3, w.real + 1e-3], 1.0),
                 "negligible spread": _na(w.real, [w.real + 1e-7, w.real], 1e-12),
                 "levels disagree": _na(w.real, [w.real + 1e-3, w.real]),
                 "unquantified": _lad("UNQUANTIFIED", None, None)}
        for name, re in comps.items():
            comp = _comp(w, re, _conv(w.imag))
            for root in (w.real, w.real + 2e-6, w.real + 1e-3):
                dec = rootcheck.decide_part(comp, "re", root, sn)
                u = rootcheck.decision_sigma_of(comp, "re")
                mode = dec["refinement_mode"]
                lv = re["levels"] if mode == "LEVELS" else None
                want = axis_state(root - w.real, None if u is None else u + sn, mode,
                                  None if lv is None else [root - x for x in lv])
                self.assertEqual(dec["state"], want, (name, root))
            self.assertIsNone(rootcheck.decide_part(_comp(w, _lad("UNQUANTIFIED", None, None), _conv(w.imag)),
                                                    "re", w.real, sn)["state"])

    def test_root_decision_on_synthetic_rows(self):
        row = {"basis": "COMPLETE", "root_sigma_num": 1e-7, "component_sigma": [1e-6, 1e-6],
               "refinement_mode": ["LEVELS", "ESTIMATE"], "difference": [1e-6, 1e-6],
               "level_differences": {"re": [1e-6, 1e-6, 1e-6], "im": None}}
        self.assertEqual(root_decision(row), ("CONFIRMED_POLE", None))
        row["level_differences"]["re"] = [1e-6, 1e-5, 1e-6]
        self.assertEqual(root_decision(row), ("ROOT_FOUND_LEVEL_DEPENDENT", None))
        row.update(basis="REFINEMENT_ONLY", component_sigma_known_terms=[1e-6, 1e-6])
        self.assertEqual(root_decision(row), ("ROOT_FOUND_LEVEL_DEPENDENT", LEVEL_DEPENDENT))
        row["level_differences"]["re"] = [1e-5] * 3
        self.assertEqual(root_decision(row), ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", "TENSION"))
        row["level_differences"]["re"] = None
        self.assertIsNone(root_decision(row))
        self.assertIsNone(root_decision({"basis": None}))
        # a converged trial apart from the component: on every stored level beyond, or on the estimate
        r2 = {"component": [0.5, -0.1], "component_sigma": [1e-6, 1e-6], "component_controls_state": "ASSESSED",
              "refinement_mode": ["LEVELS", "ESTIMATE"], "component_levels": {"re": [0.49, 0.5, 0.5]}}
        t = {"root": [0.5 + 1e-4, -0.1], "evidence": "VERIFIED_BY_VARIATION", "sigma_num": 1e-7}
        self.assertTrue(root_apart(t, r2))
        r2["component_levels"]["re"] = [0.5 + 1e-4, 0.5, 0.5]            # within on the coarse level: not apart
        self.assertFalse(root_apart(t, r2))
        r2.pop("component_levels")
        self.assertIsNone(root_apart(t, r2))
        self.assertFalse(root_apart({**t, "evidence": "NOT_CONVERGED"}, r2))


# ------------------------------------------------------------------------------------------------ stored results
R = paths.RESULTS


def _load(name):
    p = R / name
    return json.loads(p.read_text(encoding="utf8")) if p.exists() else None


def _current(name):
    d = _load(name)
    return d if d is not None and (d.get("computed_from") or {}).get("code_sha256") == paths.code_sha256() else None


@unittest.skipIf(_current("unlisted_poles.json") is None, "unlisted_poles.json not found or not from the current code")
class UnlistedPoles(unittest.TestCase):
    def test_each_row_follows_the_root_check_rule(self):
        """No converged family: NOT_CONFIRMED; several families whose roots cannot be separated from the component:
        AMBIGUOUS_FAMILY; otherwise the assigned family is the one that cannot be separated (or the nearest, when every
        root lies beyond the complete uncertainty), every other converged family is listed in other_family_roots, and a
        decided row (basis COMPLETE or REFINEMENT_ONLY) follows root_decision: CONFIRMED_POLE / ROOT_NEARBY_TENSION /
        ROOT_FOUND_LEVEL_DEPENDENT, each axis on its estimate or on its refinement levels (refinement_mode)."""
        rows = _current("unlisted_poles.json")["rows"]
        self.assertTrue(rows)
        for r in rows:
            who = (r["entry_id"], r["component"])
            conv = [t for t in r["trials"] if t["converged"]]
            if not conv:
                self.assertEqual(r["state"], "NOT_CONFIRMED", who)
                continue
            apart = [root_apart(t, r) for t in conv]
            if None not in apart:          # the family assignment can be re-derived from the row
                near = [t for t, a in zip(conv, apart) if not a]
                if len(near) > 1:
                    self.assertEqual(r["state"], "AMBIGUOUS_FAMILY", who)
                    continue
                chosen = near[0] if near else min(conv, key=lambda t: t["distance_to_component"])
                self.assertEqual((r["family"], r["root"]), (chosen["family"], chosen["root"]), who)
                self.assertEqual(sorted(o["family"] for o in r.get("other_family_roots") or []),
                                 sorted(t["family"] for t in conv if t is not chosen), who)
            elif r["state"] == "AMBIGUOUS_FAMILY":
                continue
            if r.get("basis") in ("COMPLETE", "REFINEMENT_ONLY"):
                d = root_decision(r)
                self.assertIsNotNone(d, who)
                self.assertEqual(r["state"], d[0], who)
                if r["basis"] == "REFINEMENT_ONLY":
                    self.assertEqual(r.get("known_terms_state"), d[1], who)
            else:   # an incomplete comparison never decides
                self.assertEqual(r["state"], "ROOT_FOUND_COMPARISON_UNQUANTIFIED", who)


@unittest.skipIf(_current("controls.json") is None, "controls.json not found or not from the current code")
class WidthObserverControls(unittest.TestCase):
    def test_matched_pole_rows_follow_the_comparison_rule(self):
        """Every matched row's state follows from its own terms (controls._compare_pair): with combined_sigma (every
        term of both sides known, controls ASSESSED) each axis is decided by its refinement_mode, ESTIMATE on the fine
        difference, LEVELS on each level difference against the other terms (never a descriptive spread), combined to
        UNCHANGED / CHANGED / LEVEL_DEPENDENT; an unknown term gives UNQUANTIFIED, whose known-terms block is re-derived
        the same way; the refinement modes agree with the recorded ladder states; a MOVED row's comparison_state
        follows the same rule."""
        ctl = _current("controls.json")
        self.assertEqual(len(ctl["rows"]), 12)
        n = 0
        for key, row in ctl["rows"].items():
            for p in row["poles"]:
                if p.get("control") is None:
                    continue
                n += 1
                who = (key, p["e0"])
                st = p["comparison_state"] if p["state"] == "MOVED" else p["state"]
                self.assertEqual(st, controls_row_state(p), who)
                self.assertTrue(modes_follow_ladders(p), who)
                kt = p.get("known_terms")
                if st == "UNQUANTIFIED" and isinstance(kt, dict) and kt.get("combined_sigma") is not None:
                    self.assertEqual(kt.get("state"), known_terms_state(p), who)
        self.assertGreater(n, 0)

    def test_amplitudes_depend_on_the_source(self):
        # a guard on the inputs, not evidence for a claim: a control run that really changed the source width moves the
        # late residual (the library measured 28-48% per M of width), so a ratio within 5% of 1 flags a mislabelled run
        for key, row in _current("controls.json")["rows"].items():
            if key.endswith(("@S3", "@S5")):
                self.assertGreater(abs(row["A_res_L_ratio"] - 1.0), 0.05, key)


if __name__ == "__main__":
    unittest.main()
