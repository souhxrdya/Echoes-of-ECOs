"""Targeted additions (not version 1): read back the stored results; skipped when they were not produced."""
import json
import unittest

from eco_signatures import paths

R = paths.RESULTS


def _load(name):
    p = R / name
    return json.loads(p.read_text(encoding="utf8")) if p.exists() else None


@unittest.skipIf(_load("unlisted_poles.json") is None, "unlisted_poles.json not produced")
class UnlistedPoles(unittest.TestCase):
    def test_confirmed_with_one_family(self):
        rows = _load("unlisted_poles.json")["rows"]
        self.assertTrue(rows)
        for r in rows:
            self.assertEqual(r["state"], "CONFIRMED_POLE", r["entry_id"])
            self.assertEqual(sum(t["converged"] for t in r["trials"]), 1, r["entry_id"])   # parity is unique
            self.assertGreater(r["root_sigma_num"], 0.0)


@unittest.skipIf(_load("controls.json") is None, "controls.json not produced")
class WidthObserverControls(unittest.TestCase):
    def test_poles_independent_and_classes_unchanged(self):
        ctl = _load("controls.json")
        self.assertEqual(len(ctl["rows"]), 12)
        for key, row in ctl["rows"].items():
            self.assertEqual(row["class_e0"], row["class_control"], key)
            seen = [p for p in row["poles"] if p["state"] != "NOT_SEEN"]
            self.assertTrue(all(p["state"] == "CONSISTENT" for p in seen), key)

    def test_amplitudes_depend_on_the_source(self):
        # the library measured 28-48% per M of width; a 1 M change must move the late residual by > 5%
        for key, row in _load("controls.json")["rows"].items():
            if key.endswith(("@S3", "@S5")):
                self.assertGreater(abs(row["A_res_L_ratio"] - 1.0), 0.05, key)


@unittest.skipIf(_load("qh_long.json") is None, "qh_long.json not produced")
class LongQH(unittest.TestCase):
    def test_train_is_the_loop_recurrence(self):
        lng = _load("qh_long.json")
        self.assertGreaterEqual(lng["n_separated"], 3)
        self.assertEqual(len(set(lng["count_per_level"])), 1)
        for p in lng["packet_loop_tests"]:
            self.assertLess(p["suppression_after_removing_Lc"], 0.05, p)

    def test_scattering_start_plane_artefact_moves(self):
        sp = _load("qh_long.json")["scattering_plane_test"]
        near = lambda rows, t0: [r for r in rows if abs(r[0] - t0) < 15.0]
        # x_R = 200: a feature about 2 x_R + tau_b after the first packet; gone when x_R = 600
        self.assertTrue(near(sp["x_R=200"], 322.2 + 400 + 10))
        self.assertFalse(near(sp["x_R=600"], 322.2 + 400 + 10))
        self.assertLess(sp["max_abs_difference_x_R_200_vs_600_before_520"], 1e-6)


if __name__ == "__main__":
    unittest.main()
