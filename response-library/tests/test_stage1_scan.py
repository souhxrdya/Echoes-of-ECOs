"""Stage 1's wormhole r0 scan: the notebook's stored tables against the earlier run of the same scan.

`scripts/studies/wh_stage1_scan.py` ran the scan with the historical notebook's code and the corrected coefficient
before the notebook itself was corrected.  Both runs must give the same numbers, and the notebook's labels must be the
record's classification without the clause on the sign of the coefficient (docs/JUNCTION.md, section 5).
"""
import csv
import json
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT/"response-library"/"results"/"checks"/"wh-stage1-scan.json"
TABLE = ROOT/"baseline"/"eco_outputs_final"/"waveform_parameter_map.csv"
NOTEBOOK = ROOT/"baseline"/"eco-waveform-final.ipynb"
RULE_COLUMNS = {"cavity", "pass_cavity", "Echo classification", "failed_criteria", "untested_criteria",
                "failed_or_unavailable", "classification_with_two_barrier_cavity"}


class Stage1ScanTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with open(TABLE, encoding="utf8", newline="") as f:
            cls.table = {float(r["parameter"]): r for r in csv.DictReader(f) if r["model"] == "wormhole"}
        run = json.loads(RECORD.read_text(encoding="utf8"))["runs"]["perfect-fluid-shell"]
        cls.record = {r["parameter"]: r for r in run["waveform_parameter_map"]}

    def test_same_radii(self):
        self.assertEqual(sorted(self.table), [2.0005, 2.005, 2.02, 2.1])
        self.assertEqual(sorted(self.table), sorted(self.record))

    def test_same_numbers_and_flags(self):
        compared = 0
        for r0, want in self.record.items():
            for key in sorted(set(want) - RULE_COLUMNS):
                got, value = self.table[r0][key], want[key]
                with self.subTest(r0=r0, column=key):
                    if value is None:                      # missing stays missing, never a number
                        self.assertEqual(got, "")
                    elif isinstance(value, (bool, str)):
                        self.assertEqual(got, str(value))
                    else:
                        self.assertTrue(math.isclose(float(got), value, rel_tol=1e-12, abs_tol=0.), (got, value))
                        compared += 1
        self.assertGreater(compared, 60)

    def test_labels_are_the_classification_without_the_sign_clause(self):
        for r0, want in self.record.items():
            row, variant = self.table[r0], want["classification_with_two_barrier_cavity"]
            with self.subTest(r0=r0):
                self.assertEqual((row["cavity"], row["pass_cavity"]), ("True", "True"))
                self.assertIs(variant["cavity"], True)
                self.assertEqual(row["Echo classification"], variant["classification"])
                self.assertEqual(row["failed_criteria"], variant["failed_criteria"])
                self.assertEqual(row["untested_criteria"], variant["untested_criteria"])
                self.assertEqual(row["T_echo"], "")        # no radius is a clean echo

    def test_the_notebook_does_not_test_the_sign(self):
        cells = json.loads(NOTEBOOK.read_text(encoding="utf8"))["cells"]
        source = "".join(cells[33]["source"])
        self.assertEqual(source.count('cavity=bool(sphere and m["x_peak"]>0)\n'), 1)
        self.assertNotIn('m["throat_Lambda"]>0', source)


if __name__ == "__main__":
    unittest.main()
