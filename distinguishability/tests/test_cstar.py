"""The located C* (RESULTS.md section 14): provenance, the stored root, branch identity and the winding count.
The full recomputation is part of ``python -m eco_distinguish check``."""
import cmath
import json

import pytest

from eco_distinguish import cstar


@pytest.fixture(scope="module")
def stored():
    assert cstar.OUT_FILE.exists(), "results/cstar.json is missing: run python -m eco_distinguish cstar"
    return json.loads(cstar.OUT_FILE.read_text(encoding="utf8"))


def test_inputs_and_target_are_those_of_the_stored_result(stored):
    assert stored["inputs"] == cstar.inputs(), "stale: rerun python -m eco_distinguish cstar"
    assert stored["target"] == {**cstar.target(), "library_pole": stored["target"]["library_pole"]}
    assert stored["target"]["basis"] == "COMPLETE" and stored["target"]["u_Q"] > 0


def test_the_stored_root_has_the_target_quality_factor(stored):
    c = stored["c_star"]
    w, res = cstar.pole(c["value"], complex(*c["omega"]))
    assert abs(w - complex(*c["omega"])) < 1e-10 and res <= 2e-8
    assert abs(cstar.quality(w) - stored["target"]["Q"]) < 1e-8
    lo, hi = c["interval"]
    assert lo < c["value"] < hi and lo < c["from_library_wh_pole"] < hi
    assert c["half_width"] == pytest.approx(stored["target"]["u_Q"] / c["dQ_dC"], rel=1e-3)
    assert c["evidence"] == "VERIFIED_BY_VARIATION" and c["sigma_num"] < 1e-9


def test_one_mass_ratio_matches_frequency_and_damping(stored):
    c, t = stored["c_star"], stored["target"]
    assert c["mass_ratio_M_WH_over_M_GS"] == pytest.approx(t["omega"][0] / c["omega"][0], rel=1e-12)
    assert t["omega"][1] / c["omega"][1] == pytest.approx(c["mass_ratio_M_WH_over_M_GS"], rel=1e-9)


def test_branch_identity(stored):
    """The finer track starts at the catalogue's root, meets the library's own first step, and no other root comes
    within the winding radius, which is far larger than any step of the track."""
    assert stored["seed_check"]["difference"] < 1e-10
    assert stored["library_path_check"]["difference"] < 1e-10
    assert [w["count"] for w in stored["branch_identity"]["winding"]] == [1, 1, 1]
    assert stored["branch_identity"]["max_step_displacement"] < min(cstar.WINDING_RADII) / 3
    qs = [s["Q"] for s in stored["track"]]
    assert all(a > b for a, b in zip(qs, qs[1:]))          # Q falls monotonically along the track


def test_winding_counts_the_zeros_inside():
    def f(z):
        return (z - 0.1) * (z - 0.5j) * cmath.exp(z)
    assert cstar.winding(f, 0, 0.2)["count"] == 1
    assert cstar.winding(f, 0, 0.7)["count"] == 2
    assert cstar.winding(f, 2, 0.5)["count"] == 0
    near = cstar.winding(f, 0.1, 1e-3, n0=8)                # few initial points: the circle is refined
    assert near["count"] == 1 and near["points"] >= 8
    assert cstar.winding(lambda z: z ** 40, 0, 1.0, n0=8, max_points=16)["count"] is None   # unresolved, not a number
