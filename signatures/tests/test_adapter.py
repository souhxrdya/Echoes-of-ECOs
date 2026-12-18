"""Adapter: the real library loads with every check; tampered metadata or arrays are refused, never repaired."""
import copy
import shutil
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from eco_signatures import adapter, paths

ACCEPTED = 14
INCONCLUSIVE = {"bs-sigma_c-0.270963-E0", "qh-EplM-1e+06-E0"}


class RealLibrary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lib = adapter.load_library()

    def test_states_and_checks(self):
        e = self.lib.entries
        self.assertEqual(len(e), 16)
        self.assertEqual(sum(x.usable_for_claims for x in e.values()), ACCEPTED)
        self.assertEqual({k for k, x in e.items() if not x.usable_for_claims}, INCONCLUSIVE)
        for x in e.values():
            self.assertEqual(len(x.checks), 13 if x.model == "QH" else 12, x.entry_id)   # QH: the assessment
            self.assertEqual(x.res.shape, (3, x.t.size))
            # the frozen baseline's A_ref (0.6220252679, its own resolution) agrees to the level difference
            self.assertLess(abs(x.A_ref - 0.6220252679), 1e-6)

    def test_qh_validation_assessment(self):
        """The library's assessment of the two independent-PDE tests: only E_Pl M = 1e6 fails its original test,
        by design (different kernels), and passes the like-for-like one; no other model carries an assessment."""
        got = {k: (x.validation_assessment or {}).get("classification") for k, x in self.lib.entries.items()}
        self.assertEqual({k: v for k, v in got.items() if v is not None},
                         {"qh-EplM-1e+06-E0": "ORIGINAL_TEST_FAILED_BY_DESIGN", "qh-EplM-1e+08-E0": "BOTH_TESTS_PASS",
                          "qh-EplM-1e+10-E0": "BOTH_TESTS_PASS", "qh-EplM-1e+12-E0": "BOTH_TESTS_PASS"})
        a = self.lib.entries["qh-EplM-1e+06-E0"].validation_assessment
        self.assertEqual((a["original_test"], a["like_for_like_test"]), ("FAIL", "PASS"))

    def test_shared_bh_and_residual_sources(self):
        self.assertEqual(self.lib.cross_checks["shared_bh_max_abs_difference"], 0.0)
        for x in self.lib.entries.values():
            self.assertEqual(x.residual_source, "STORED_CORRECTION" if x.model == "QH" else "ECO_MINUS_MATCHED_BH")
            if x.model != "QH":
                np.testing.assert_array_equal(x.res, x.eco - x.bh)

    def test_modes_and_reflectivity_scope(self):
        for x in self.lib.entries.values():
            if x.model in ("GS", "WH"):
                self.assertTrue(x.modes and x.reflectivity is not None)
                self.assertTrue(all(m.bh_counterpart is None and not m.exhaustive for m in x.modes))
            else:
                self.assertEqual(x.modes, [])
                self.assertIsNone(x.reflectivity)


    def test_unquantified_pole_has_no_spread(self):
        # the library's one UNQUANTIFIED pole (variants agree to roundoff) loads with sigma_num None, never zero
        unq = [(k, m) for k, x in self.lib.entries.items() for m in x.modes if m.evidence == "UNQUANTIFIED"]
        self.assertEqual([(k, m.branch_id.split("@")[0], m.sigma_num) for k, m in unq],
                         [("wh-r0_over_M-2.0005-E0", "WH-even-0", None)])
        for x in self.lib.entries.values():
            for m in x.modes:
                if m.evidence != "UNQUANTIFIED":
                    self.assertEqual(m.evidence, "VERIFIED_BY_VARIATION")
                    self.assertTrue(m.sigma_num > 0)


class Tampering(unittest.TestCase):
    """Each mutation of a real export's metadata must raise AdapterError in the check that owns it."""

    @classmethod
    def setUpClass(cls):
        cls.files = {k: adapter.read_export(paths.ENTRIES_DIR / f"{k}.h5") for k in
                     ("gs-compactness-0.47-E0", "wh-r0_over_M-2.005-E0", "wh-r0_over_M-2.0005-E0", "qh-EplM-1e+08-E0",
                      "bs-sigma_c-0.22-E0")}

    def h(self, k):
        return copy.deepcopy(self.files[k][0]), copy.deepcopy(self.files[k][1])

    def test_experiment(self):
        h, _ = self.h("gs-compactness-0.47-E0")
        h["experiment"]["sigma"] = 5.0
        with self.assertRaises(adapter.AdapterError):
            adapter._check_experiment("x", h, {"experiment_fingerprint": adapter.E0_LIBRARY_FINGERPRINT}, [])
        h, _ = self.h("gs-compactness-0.47-E0")
        h["coordinates"]["observer_areal_radius_over_M"] += 1e-6
        with self.assertRaises(adapter.AdapterError):
            adapter._check_experiment("x", h, {"experiment_fingerprint": adapter.E0_LIBRARY_FINGERPRINT}, [])

    def test_interface(self):
        h, _ = self.h("wh-r0_over_M-2.005-E0")
        h["x_interface_global"] = h["coordinates"]["x_interface_global"] = -9.0
        with self.assertRaises(adapter.AdapterError):
            adapter._check_interface("x", "WH", {"r0_over_M": 2.005}, h, [])

    def test_levels(self):
        h, a = self.h("bs-sigma_c-0.22-E0")
        a["native"]["eco_medium"]["psi"] = a["native"]["eco_coarse"]["psi"].copy()
        with self.assertRaises(adapter.AdapterError):          # checksum in the header no longer matches
            adapter._check_levels("x", "BS", h, a, True, [])
        h, a = self.h("bs-sigma_c-0.22-E0")
        h["levels"]["records"][1]["checks"]["finite"] = False   # usable flag now contradicts its checks
        with self.assertRaises(adapter.AdapterError):
            adapter._check_levels("x", "BS", h, a, True, [])
        h, a = self.h("bs-sigma_c-0.22-E0")
        h["levels"]["declared_order"]["eco"] = 2
        with self.assertRaises(adapter.AdapterError):
            adapter._check_levels("x", "BS", h, a, True, [])

    def test_qh_correction(self):
        h, a = self.h("qh-EplM-1e+08-E0")
        c = a["common"]
        bad = c["correction"].copy()
        bad[2, 4000] += 1e-9
        with self.assertRaises(adapter.AdapterError):
            adapter._check_reference("x", "QH", h, a, c["eco"], c["bh"], bad, [])
        h, a = self.h("qh-EplM-1e+08-E0")
        h["residual"]["source"] = "ECO_MINUS_MATCHED_BH"
        with self.assertRaises(adapter.AdapterError):
            adapter._check_reference("x", "QH", h, a, a["common"]["eco"], a["common"]["bh"], a["common"]["correction"], [])

    def test_qh_assessment(self):
        import json
        cat = {e["entry_id"]: e for e in json.loads(paths.CATALOGUE.read_text(encoding="utf8"))["entries"]}
        eid = "qh-EplM-1e+08-E0"
        h, _ = self.h(eid)
        self.assertEqual(adapter._check_assessment(eid, "QH", h, cat[eid], [])["classification"], "BOTH_TESTS_PASS")
        for mutate in (lambda h: h.pop("validation_assessment"),
                       lambda h: h["validation_assessment"].update(classification="ORIGINAL_TEST_FAILED_BY_DESIGN"),
                       lambda h: h["validation_assessment"].update(original_test="FAIL")):
            h, _ = self.h(eid)
            mutate(h)
            with self.assertRaises(adapter.AdapterError):
                adapter._check_assessment(eid, "QH", h, cat[eid], [])
        h, _ = self.h("gs-compactness-0.47-E0")              # no other model carries one
        self.assertIsNone(adapter._check_assessment("x", "GS", h, cat["gs-compactness-0.47-E0"], []))
        h["validation_assessment"] = cat[eid]["validation_assessment"]
        with self.assertRaises(adapter.AdapterError):
            adapter._check_assessment("x", "GS", h, cat["gs-compactness-0.47-E0"], [])

    def test_modes(self):
        import json
        cat = {e["entry_id"]: e for e in json.loads(paths.CATALOGUE.read_text(encoding="utf8"))["entries"]}
        for field, value in (("bh_counterpart", "BH-n0"), ("sigma_num", None), ("exhaustive", True),
                             ("evidence", "UNQUANTIFIED")):
            h, _ = self.h("wh-r0_over_M-2.005-E0")
            h["modes"]["rows"][0]["analysis_mode_arguments"][field] = value
            with self.assertRaises(adapter.AdapterError, msg=field):
                adapter._check_modes("x", "WH", h, cat["wh-r0_over_M-2.005-E0"], [])
        h, _ = self.h("bs-sigma_c-0.22-E0")
        h["modes"] = {"rows": []}
        with self.assertRaises(adapter.AdapterError):
            adapter._check_modes("x", "BS", h, cat["bs-sigma_c-0.22-E0"], [])
        # an UNQUANTIFIED pole: accepted as stored; refused with a spread beyond roundoff, with a sigma_num, or when a
        # variation did not converge; a NOT_CONVERGED row is refused
        k = "wh-r0_over_M-2.0005-E0"
        h, _ = self.h(k)
        self.assertEqual(h["modes"]["rows"][0]["analysis_mode_arguments"]["evidence"], "UNQUANTIFIED")
        self.assertIsNone(adapter._check_modes("x", "WH", h, cat[k], [])[0].sigma_num)

        def spread(row):
            v = row["library_row"]["variation"][0]
            v["omega"] = [v["omega"][0] + 1e-12, v["omega"][1]]

        def sigma(row):
            row["analysis_mode_arguments"]["sigma_num"] = 1e-15

        def unconverged(row):
            row["library_row"]["variation"][1]["converged"] = False

        def not_converged(row):
            row["analysis_mode_arguments"]["evidence"] = "NOT_CONVERGED"

        for mutate in (spread, sigma, unconverged, not_converged):
            h, _ = self.h(k)
            mutate(h["modes"]["rows"][0])
            with self.assertRaises(adapter.AdapterError, msg=mutate.__name__):
                adapter._check_modes("x", "WH", h, cat[k], [])

    def test_reflectivity(self):
        import json
        cat = {e["entry_id"]: e for e in json.loads(paths.CATALOGUE.read_text(encoding="utf8"))["entries"]}["gs-compactness-0.47-E0"]
        x = adapter.tortoise(1 / 0.47)
        h, a = self.h("gs-compactness-0.47-E0")
        for v in a["reflectivity"]["R_barrier"]["variants"]:
            a["reflectivity"]["R_barrier"]["variants"][v] = a["reflectivity"]["R_barrier"]["R"].copy()
        with self.assertRaises(adapter.AdapterError):            # identical variants verify nothing
            adapter._check_reflectivity("x", "GS", h, a, cat, x, [])
        h, a = self.h("gs-compactness-0.47-E0")
        codes = a["reflectivity"]["R_barrier"]["tau_state_code"]
        codes[int(np.flatnonzero(codes == 1)[0])] = 0             # an UNRESOLVED delay relabelled RESOLVED
        with self.assertRaises(adapter.AdapterError):
            adapter._check_reflectivity("x", "GS", h, a, cat, x, [])

    def test_array_checksum_in_file(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "copy.h5"
            shutil.copy(paths.ENTRIES_DIR / "bs-sigma_c-0.22-E0.h5", p)
            with h5py.File(p, "r+") as fh:
                ds = fh["arrays/common/eco"]
                v = ds[()]
                v[1, 100] += 1e-12
                ds[...] = v
            with self.assertRaises(adapter.AdapterError):
                adapter.read_export(p)

    def test_index_must_match_catalogue(self):
        with tempfile.TemporaryDirectory() as d:
            cat = Path(d) / "catalogue.json"
            cat.write_bytes(paths.CATALOGUE.read_bytes().replace(b'"ACCEPTED_V1"', b'"ACCEPTED_V1" ', 1))
            with self.assertRaises(adapter.AdapterError):
                adapter.load_library(catalogue=cat, run_library_audit=False, only=["bs-sigma_c-0.22-E0"])


class WriteGuard(unittest.TestCase):
    def test_protected(self):
        """Stage 3 writes only its results and its targeted runs: never the library, the baseline or the atlas
        (stage 4), whose own guard is tested in signature-atlas/tests/test_atlas_cli.py."""
        atlas = paths.REPO_ROOT / "signature-atlas"
        for p in (paths.LIBRARY_ROOT / "results" / "x.json", paths.BASELINE / "x.txt", Path(tempfile.gettempdir()) / "x",
                  atlas / "atlas.json", atlas / "figures" / "fig1_residuals.png", atlas / "eco_atlas" / "x.py",
                  paths.STAGE_ROOT / "eco_signatures" / "x.py"):
            with self.assertRaises(paths.ForbiddenWrite):
                paths.assert_writable(p)
        for p in (paths.RESULTS / "x.json", paths.EXTRA_RUNS / "S3-B0" / "plan.json"):
            self.assertEqual(paths.assert_writable(p), p.resolve())
        self.assertEqual(paths.ATLAS_STAGE, atlas)
        with self.assertRaises(paths.ForbiddenWrite):          # an allowed extra root inside the atlas stays refused
            paths.assert_writable(atlas / "tmp" / "x.json", extra_roots=[atlas / "tmp"])


if __name__ == "__main__":
    unittest.main()
