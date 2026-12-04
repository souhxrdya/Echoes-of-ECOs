"""Regressions on the real version-1 library.

Library: recomputed from the library's raw records on every run (window floors against the library's own refinement
budget, the QH reflectivity and hierarchy, the QH loop recurrence).

StoredResults: the stored outputs (results/signatures.json, signature-atlas/atlas.json) read back and checked against
the rules that produced them: a class label against its own tables, a claim status against its own clauses, a
mode-comparison row against its extraction, a BH-ringing comparison against its numbers, a pulse-search state against
its maxima; and two entries recomputed from the raw records against the stored values (determinism and staleness).
No test pins a class label or a claim status: those are outcomes, checked only against their own evidence.  None of
these is an independent physics benchmark.
"""
import json
import math
import unittest

import numpy as np

from eco_signatures import adapter, atlas, classify, delays, evidence, paths, qh, signatures
from eco_signatures.evidence import COMPLETE, REFINEMENT_ONLY

SIG = paths.RESULTS / "signatures.json"
ATLAS = paths.ATLAS / "atlas.json"


class Library(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lib = adapter.load_library(run_library_audit=False)

    def test_floors_match_library_budgets(self):
        # the window's composed refinement term (L2 form, late and full windows) against the library's refinement
        # budget.  Every one of these windows is quantified by the library, so an unknown term here is a failure,
        # never a zero; the composition is never below either of its known parts.
        for e in self.lib.entries.values():
            for name, lib_name in (("L", "late"), ("F", "full")):
                w = evidence.window_evidence(e, name)
                lo, hi, _ = evidence.rules.WINDOWS[name]
                ref = e.library_windows["observable_resolution"][lib_name]["refinement_budget_L2"]
                self.assertIsNotNone(w.e_refinement, f"{e.entry_id} {name}: refinement {w.refinement_state} ({w.reason})")
                mine = w.e_refinement * math.sqrt(hi - lo)
                self.assertLess(abs(mine / ref - 1), 0.25, f"{e.entry_id} {name}: {mine} vs {ref}")
                for part in (w.e_residual_own, w.e_members):
                    if part is not None:
                        self.assertGreaterEqual(w.e_refinement, part * (1 - 1e-12), f"{e.entry_id} {name}")

    def test_qh_owa_and_hierarchy(self):
        w = np.linspace(0.01, 1.5, 200)
        for E in (1e8, 1e10, 1e12):
            np.testing.assert_allclose(qh.owa_reflectivity(w, E), qh.library_reflectivity(w, E), rtol=0, atol=1e-14)
            np.testing.assert_allclose(np.abs(qh.owa_reflectivity(w, E)), np.exp(-4 * np.pi * w), rtol=1e-12)
        q = {e.params["EplM"]: e for e in self.lib.by_model("QH")}
        for a, b, t2 in ((1e8, 1e10, 361.54), (1e10, 1e12, 398.38)):
            s = delays.qh_hierarchy_shift(q[a], q[b], t2)
            self.assertLess(abs(s["delay_measured_xcorr"] - 8 * math.log(100)), 1e-3)
            self.assertLess(s["relative_mismatch_fine"], 1e-5)

    def test_qh_second_packet_is_the_loop_recurrence(self):
        e = next(x for x in self.lib.by_model("QH") if x.params["EplM"] == 1e8)
        lc = delays.qh_loop_consistency(e, 324.70, 160.19)
        self.assertLess(lc["second_packet_suppression"], 0.05)
        self.assertLess(abs(lc["ratio_measured"] / lc["ratio_predicted"] - 1), 0.02)


class StoredResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sig = json.loads(SIG.read_text(encoding="utf8"))
        cls.atlas = json.loads(ATLAS.read_text(encoding="utf8"))
        cls.entries = list(cls.sig["entries"].values())

    def test_class_labels_follow_their_tables(self):
        """A class label is the single passing class with every stronger class failed; INCONCLUSIVE says why
        (LIBRARY_GATE, CONFLICTING, UNDETERMINED with the criteria not run, NO_CLASS when every class fails)."""
        for s in self.entries:
            cls, eid = s["class"], s["entry_id"]
            if not s["usable_for_claims"]:
                self.assertEqual(cls["label"], "INCONCLUSIVE", eid)
                self.assertTrue(cls["reason"].startswith("LIBRARY_GATE"), eid)
                continue
            status = {k: classify.class_status(tab) for k, tab in cls["tables"].items()}
            self.assertEqual(status, cls["class_status"], eid)          # stored statuses are those of the tables
            names = list(cls["class_status"])
            passing = [k for k in names if status[k] == classify.PASS]
            undetermined = [k for k in names if status[k] == classify.UNDETERMINED]
            label, reason = cls["label"], cls["reason"]
            if label != "INCONCLUSIVE":
                self.assertEqual(passing, [label], eid)
                self.assertTrue(all(status[k] == classify.FAIL for k in names[:names.index(label)]), eid)
            elif reason.startswith("NO_CLASS"):
                self.assertTrue(all(st == classify.FAIL for st in status.values()), eid)
            elif reason.startswith("UNDETERMINED"):
                self.assertTrue(undetermined, eid)
                listed = set(cls.get("criteria_not_run") or [])
                for k in undetermined:
                    for c in cls["tables"][k]:
                        if c["status"] == classify.NOT_RUN and c.get("role") != classify.SUPPORTING:
                            self.assertIn(f"{k}: {c['criterion']}", listed, eid)
            else:
                self.assertTrue(reason.startswith("CONFLICTING"), (eid, reason))
            if label == "CLEAN_ECHO_TRAIN":
                self.assertEqual(status["CLEAN_ECHO_TRAIN"], classify.PASS, eid)

    def test_claim_status_follows_its_clauses(self):
        """Every claim's status, evidence basis and not-passed list are those of its own clauses."""
        for c in self.atlas["claims"]:
            if c.get("kind") in ("LIMITATION", "UNTESTED"):
                continue
            self.assertEqual(c["status"], atlas.verdict(c["clauses"], c["kind"]), c["id"])
            self.assertEqual(c["evidence_basis"], atlas.basis_of(c["clauses"]) if c["clauses"] else "-", c["id"])
            self.assertEqual(c["failed_or_untested"], atlas.not_passed(c["clauses"]), c["id"])

    def test_claim_inputs_are_accepted_entries(self):
        acc = {k for k, s in self.sig["entries"].items() if s["usable_for_claims"]}
        for c in self.atlas["claims"]:
            if c["status"] in ("LIMITATION",):
                continue
            for i in c["inputs"]:
                if "entry_id" in i:
                    self.assertIn(i["entry_id"], acc, c["id"])
        self.assertEqual(self.atlas["inputs"]["catalogue_sha256"], self.sig["library"]["catalogue_sha256"])

    def test_mode_rows_follow_their_extraction(self):
        """NOT_SEEN (a completed search that found nothing, with its injection calibration) only after an extraction
        OK against a quantified floor, NOT_ANALYSED otherwise; a matched row names its own stored component, one-to-one."""
        for s in self.entries:
            r = s.get("ringing") or {}
            if s["model"] == "QH":
                self.assertEqual(r.get("status"), "NOT_APPLIED", s["entry_id"])
                continue
            searched = r.get("status") == "OK" and r.get("floor_state") in (COMPLETE, REFINEMENT_ONLY)
            rows = r.get("mode_comparison") or []
            for m in rows:
                if m["state"] == "NOT_SEEN":
                    self.assertTrue(searched, (s["entry_id"], m["branch_id"]))
                    self.assertIn("recoverability", m, s["entry_id"])
                elif m["state"] == "NOT_ANALYSED":
                    self.assertFalse(searched, (s["entry_id"], m["branch_id"]))
                    self.assertNotIn("recoverability", m, s["entry_id"])
            idx = [m["component_index"] for m in rows if m.get("component_index") is not None]
            self.assertEqual(len(idx), len(set(idx)), s["entry_id"])
            comps = r.get("stable_components") or []
            for m in rows:
                if m.get("component_index") is not None:
                    self.assertEqual(comps[m["component_index"]]["omega"], m["component"], s["entry_id"])

    def test_matched_mode_rows_follow_the_levels_rule(self):
        """Each matched row (CONSISTENT / TENSION / SEEN_LEVEL_DEPENDENT / SEEN_UNQUANTIFIED) re-derived by hand from its
        stored component: per axis, the other terms u_o = method + controls (when ASSESSED) + interpolation (when
        ASSESSED; re-audit I2-F4) + the library pole's sigma_num; a CONVERGED ladder decides |fine - pole| <= K_SIG (u_o + estimate); a NON_ASYMPTOTIC ladder decides
        |level - pole| <= K_SIG u_o on each of its three levels (the descriptive spread never enters), the shared
        state, else level-dependent; anything else, an unknown term or a component lost in a control decides nothing.
        Row: an undecided axis -> SEEN_UNQUANTIFIED; else an axis beyond -> TENSION; else a level-dependent axis ->
        SEEN_LEVEL_DEPENDENT; else CONSISTENT.  combined_sigma is the u each axis was decided with."""
        k_sig = evidence.rules.K_SIG
        decided = {"CONSISTENT", "TENSION", "SEEN_LEVEL_DEPENDENT", "SEEN_UNQUANTIFIED"}
        n_rows = 0
        for s in self.entries:
            r, eid = s.get("ringing") or {}, s["entry_id"]
            comps = r.get("stable_components") or []
            for m in r.get("mode_comparison") or []:
                if m.get("component_index") is None or m["state"] not in decided:
                    continue
                n_rows += 1
                c = comps[m["component_index"]]
                cs, its = c.get("controls_state"), c.get("interp_state")
                axes, us = [], []
                for k, part in enumerate(("re", "im")):
                    lad, meth = c[part], c.get(f"sigma_method_{part}")
                    ctl = c.get(f"sigma_controls_{part}") if cs == "ASSESSED" else 0.0
                    itp = c.get(f"sigma_interp_{part}") if its == "ASSESSED" else 0.0
                    known = (cs != "LOST_IN_CONTROL" and its != "LOST_IN_INTERPOLATION"
                             and None not in (meth, ctl, itp, m.get("mode_sigma_num")))
                    u_o = meth + ctl + itp + m["mode_sigma_num"] if known else None
                    lv = lad.get("levels") or []
                    finite_lv = len(lv) == 3 and all(isinstance(x, (int, float)) and math.isfinite(x) for x in lv)
                    if u_o is not None and lad.get("state") == "CONVERGED" and lad.get("sigma_num") is not None:
                        u = u_o + lad["sigma_num"]
                        axes.append("WITHIN" if abs(c["omega"][k] - m["mode"][k]) <= k_sig * u else "BEYOND")
                    elif u_o is not None and lad.get("state") == "NON_ASYMPTOTIC" and finite_lv:
                        u = u_o
                        sts = {"WITHIN" if abs(x - m["mode"][k]) <= k_sig * u else "BEYOND" for x in lv}
                        axes.append(sts.pop() if len(sts) == 1 else "LEVEL_DEPENDENT")
                    else:
                        u = None
                        axes.append(None)
                    us.append(u)
                if None in axes:
                    want = "SEEN_UNQUANTIFIED"
                elif "BEYOND" in axes:
                    want = "TENSION"
                elif "LEVEL_DEPENDENT" in axes:
                    want = "SEEN_LEVEL_DEPENDENT"
                else:
                    want = "CONSISTENT"
                self.assertEqual(m["state"], want, (eid, m["branch_id"], axes))
                if want != "SEEN_UNQUANTIFIED":
                    for got, u in zip(m["combined_sigma"], us):
                        self.assertAlmostEqual(got, u, delta=1e-12 * u, msg=(eid, m["branch_id"]))
                    self.assertEqual(m["basis"], COMPLETE if (cs == "ASSESSED" and its == "ASSESSED")
                                     else REFINEMENT_ONLY, eid)
        self.assertGreater(n_rows, 0)

    def test_bh_ringing_comparison_follows_its_rule(self):
        """The residual-vs-BH-reference state follows the levels rule from its own numbers.  ESTIMATE (all four a(190)
        ladders CONVERGED): minus_bh_state on the fine values, u = method (+ controls) + the four Richardson-type
        estimates.  LEVELS (a ladder NON_ASYMPTOTIC): minus_bh_state on each refinement level, recomputed here from
        the ladders' own levels, with u = method (+ controls) only, so no descriptive spread is ever an uncertainty;
        the shared state, else LEVEL_DEPENDENT.  No refinement mode: UNQUANTIFIED.  The controls term joins u wherever
        it was computed and the interpolation term where it is ASSESSED (re-audit I2-F4; LOST_IN_INTERPOLATION:
        unknown); a COMPLETE basis has both, and no state but UNQUANTIFIED is reached without an uncertainty."""
        parts = ("residual_re", "residual_im", "bh_re", "bh_im")
        for s in self.entries:
            cmp = (((s.get("ringing") or {}).get("bh_ringing") or {}).get("residual_vs_bh_reference"))
            if not cmp:
                continue
            eid = s["entry_id"]
            abs_bh = abs(complex(*cmp["bh_a190"]))
            self.assertAlmostEqual(cmp["abs_sum"], abs(complex(*cmp["sum"])), delta=1e-12 * max(1.0, abs_bh))
            lads = [cmp["refinement_ladders"][k] for k in parts]
            mode = evidence.refinement_mode(*lads)
            self.assertEqual(cmp["refinement_mode"], mode, eid)
            ctl = (cmp.get("controls") or {}).get("sum_abs")
            itp = cmp.get("interpolation") or {}
            i_st, u_itp = itp.get("state"), itp.get("sum_abs")
            if cmp["basis"] == COMPLETE:
                self.assertIsNotNone(ctl, eid)
                self.assertEqual(i_st, "ASSESSED", eid)
                self.assertIsNotNone(u_itp, eid)
            u_other = cmp["uncertainty_method"] if ctl is None else evidence.combine(cmp["uncertainty_method"], ctl)
            if i_st == "LOST_IN_INTERPOLATION":
                u_other = None
            elif i_st == "ASSESSED":
                u_other = None if u_itp is None else evidence.combine(u_other, u_itp)
            if cmp["uncertainty"] is None:
                self.assertEqual(cmp["state"], "UNQUANTIFIED", eid)
            if mode is None or u_other is None:
                self.assertEqual(cmp["state"], "UNQUANTIFIED", eid)
                continue
            if mode == evidence.ESTIMATE:
                u = evidence.combine(u_other, *(x["sigma_num"] for x in lads))
                self.assertAlmostEqual(cmp["uncertainty"], u, delta=1e-12 * u, msg=eid)
                self.assertEqual(cmp["state"], signatures.minus_bh_state(cmp["abs_sum"], abs_bh, cmp["uncertainty"]),
                                 eid)
                continue
            # LEVELS: the other terms alone, every level recomputed from the four ladders
            self.assertAlmostEqual(cmp["uncertainty"], u_other, delta=1e-12 * u_other, msg=eid)
            lv = [x["levels"] for x in lads]
            sts = []
            for k in range(3):
                a_bh = complex(lv[2][k], lv[3][k])
                s_k = complex(lv[0][k], lv[1][k]) + a_bh
                self.assertAlmostEqual(cmp["abs_sum_levels"][k], abs(s_k), delta=1e-12 * max(1.0, abs_bh), msg=eid)
                sts.append(signatures.minus_bh_state(abs(s_k), abs(a_bh), cmp["uncertainty"]))
            self.assertEqual(cmp["level_states"], sts, eid)
            self.assertEqual(cmp["state"], sts[0] if len(set(sts)) == 1 else evidence.LEVEL_DEPENDENT, eid)

    def test_pulse_search_states_follow_their_maxima(self):
        """FLOOR_UNKNOWN exactly when a crest maximum met an unknown floor (where the signal is not at roundoff) or the
        window's refinement is unquantified; LEAKAGE_LIMITED exactly when the support test rejected a maximum."""
        for s in self.entries:
            pu, eid = s.get("pulses") or {}, s["entry_id"]
            lost = any(pu.get("n_maxima_floor_unknown") or [])
            unq = (pu.get("floor_terms") or {}).get("window_refinement") not in evidence.QUANTIFIED
            self.assertEqual(pu.get("search_state") == "FLOOR_UNKNOWN", lost or unq, eid)
            self.assertEqual([len(x) for x in pu.get("floor_unknown_maxima") or []], pu.get("n_maxima_floor_unknown"), eid)
            rej = pu.get("n_rejected_hilbert_leakage") or []
            self.assertEqual(pu.get("sensitivity_state") == "LEAKAGE_LIMITED", any(rej), eid)
            self.assertEqual([len(x) for x in pu.get("rejected_maxima") or []], rej, eid)

    def test_recomputation_is_deterministic(self):
        lib = adapter.load_library(run_library_audit=False, only=["gs-compactness-0.47-E0", "qh-EplM-1e+10-E0"])
        for eid, e in lib.entries.items():
            fresh = json.loads(json.dumps(signatures.analyse_entry(e), default=signatures._f))
            old = self.sig["entries"][eid]
            for path in (("class", "label"), ("class", "reason"), ("amplitudes", "A_res_L", "value"),
                         ("pulses", "n_separated"), ("pulses", "search_state"), ("windows", "L", "e_rms")):
                a, b = fresh, old
                for k in path:
                    a, b = a[k], b[k]
                self.assertEqual(a, b, f"{eid} {path}")


if __name__ == "__main__":
    unittest.main()
