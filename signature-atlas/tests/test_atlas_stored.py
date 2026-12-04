"""The stored atlas (signature-atlas/atlas.json) read back and checked against the rules that produced it: a claim's
status, evidence basis and not-passed list against its own clauses, and a claim's entries against the stage-3 result
it was built from (results/signatures.json).  No test pins a claim status: those are outcomes, checked only against
their own evidence.  The stored stage-3 result itself is checked in signatures/tests/test_library_regression.py."""
import json
import unittest

from eco_atlas import atlas
from eco_atlas import paths as atlas_paths
from eco_signatures import paths

SIG = paths.RESULTS / "signatures.json"
ATLAS = atlas_paths.ATLAS / "atlas.json"


class StoredAtlas(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sig = json.loads(SIG.read_text(encoding="utf8"))
        cls.atlas = json.loads(ATLAS.read_text(encoding="utf8"))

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


if __name__ == "__main__":
    unittest.main()
