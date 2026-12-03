"""Regressions on the real version-1 library: outcomes the atlas rests on, recomputed or read back.

These are internal-consistency and reproducibility checks of this analysis on the library's own records;
none is an independent physics benchmark.
"""
import json
import math
import unittest

import numpy as np

from eco_signatures import adapter, delays, evidence, paths, qh, signatures

SIG = paths.RESULTS / "signatures.json"
ATLAS = paths.ATLAS / "atlas.json"


class Library(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lib = adapter.load_library(run_library_audit=False)

    def test_floors_match_library_budgets(self):
        # my residual floor (L2 form, late and full windows) against the library's refinement budget
        for e in self.lib.entries.values():
            for name, lib_name in (("L", "late"), ("F", "full")):
                w = evidence.window_evidence(e, name)
                lo, hi, _ = evidence.rules.WINDOWS[name]
                mine = max(w.e_residual_own or 0, w.e_members or 0) * math.sqrt(hi - lo)
                ref = e.library_windows["observable_resolution"][lib_name]["refinement_budget_L2"]
                self.assertLess(abs(mine / ref - 1), 0.25, f"{e.entry_id} {name}: {mine} vs {ref}")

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

    def test_classes(self):
        want = {"GS": "TRAPPED_RESONANCE", "WH": "TRAPPED_RESONANCE", "BS": "STELLAR_RESPONSE",
                "QH": "WEAK_DELAYED_CORRECTION"}
        for s in self.sig["entries"].values():
            if s["usable_for_claims"]:
                self.assertEqual(s["class"]["label"], want[s["model"]], s["entry_id"])
            else:
                self.assertTrue(s["class"]["reason"].startswith("LIBRARY_GATE"), s["entry_id"])
            self.assertNotEqual(s["class"]["label"], "CLEAN_ECHO_TRAIN")

    def test_modes_recovered_and_bh_ringing(self):
        for s in self.sig["entries"].values():
            if s["model"] in ("GS", "WH"):
                seen = [m for m in s["ringing"]["mode_comparison"] if m["state"] != "NOT_SEEN"]
                self.assertTrue(seen)
                self.assertTrue(all(m["state"] == "CONSISTENT" for m in seen), s["entry_id"])
            if s["model"] in ("GS", "WH", "BS"):
                bhc = [c for c in s["ringing"]["stable_components"] if c["bh_qnm_like"]]
                ref = s["ringing"]["eco_total_bh_qnm"]["bh_reference_qnm_amplitude"]
                self.assertEqual(len(bhc), 1)
                self.assertLess(abs(bhc[0]["amplitude_at_start_over_A_ref"] / ref - 1), 1e-3)
                self.assertIsNone(s["ringing"]["eco_total_bh_qnm"]["bh_qnm_component"])

    def test_claim_inputs_are_accepted_entries(self):
        acc = {k for k, s in self.sig["entries"].items() if s["usable_for_claims"]}
        for c in self.atlas["claims"]:
            if c["status"] in ("LIMITATION",):
                continue
            for i in c["inputs"]:
                self.assertIn(i["entry_id"], acc, c["id"])
        self.assertEqual(self.atlas["inputs"]["catalogue_sha256"], self.sig["library"]["catalogue_sha256"])

    def test_recomputation_is_deterministic(self):
        lib = adapter.load_library(run_library_audit=False, only=["gs-compactness-0.47-E0", "qh-EplM-1e+10-E0"])
        for eid, e in lib.entries.items():
            fresh = json.loads(json.dumps(signatures.analyse_entry(e), default=signatures._f))
            old = self.sig["entries"][eid]
            for path in (("class", "label"), ("amplitudes", "A_res_L", "value"), ("pulses", "n_separated"),
                         ("windows", "L", "e_rms")):
                a, b = fresh, old
                for k in path:
                    a, b = a[k], b[k]
                self.assertEqual(a, b, f"{eid} {path}")


if __name__ == "__main__":
    unittest.main()
