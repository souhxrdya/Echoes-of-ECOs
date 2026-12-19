"""Stage-3 observables compared one at a time: missing is missing, the stage-3 rule decides, Q propagates linearly."""
import math

import pytest

from eco_distinguish import features
from eco_signatures import evidence as ev3


def _rec(v, sig, other, levels=None, state=ev3.CONVERGED, basis="COMPLETE"):
    return {"v": v, "lad": {"state": state, "sigma_num": sig, "levels": levels}, "u_other": other, "basis": basis,
            "u": sig + other}


def test_missing_observables_are_missing_not_zero(signatures):
    qh = features.entry_features(signatures["entries"]["qh-EplM-1e+10-E0"])
    gs = features.entry_features(signatures["entries"]["gs-compactness-0.47-E0"])
    assert qh["dominant_re"] is None and qh["dominant_Q"] is None      # no non-BH late component in QH
    rows = {r["observable"]: r for r in features.compare(qh, gs)}
    for k in ("dominant_re", "dominant_im", "dominant_Q"):
        assert rows[k]["state"] == "MISSING" and rows[k]["a"] is None and "difference" not in rows[k]
    assert rows["x_interface"]["state"] in ("MODEL_INTERNAL", "MISSING")
    assert rows["class"]["state"] in ("SAME", "DIFFERENT")


def test_no_combined_feature_vector_and_every_row_states_what_it_needs(signatures):
    f = features.entry_features(signatures["entries"]["wh-r0_over_M-2.05-E0"])
    g = features.entry_features(signatures["entries"]["gs-compactness-0.47-E0"])
    rows = features.compare(f, g)
    assert [r["observable"] for r in rows] == [o[0] for o in features.OBSERVABLES]
    for r in rows:
        assert r["needs"] and all(n in features.NEEDS for n in r["needs"])


def test_dominant_component_is_the_largest_non_bh_like_one(signatures):
    e = signatures["entries"]["wh-r0_over_M-2.05-E0"]
    dom = features.dominant_component(e)
    comps = [c for c in e["ringing"]["stable_components"] if not c.get("bh_qnm_like")]
    assert len(comps) >= 2
    assert abs(dom["amplitude_at_start_over_A_ref"]) == max(abs(c["amplitude_at_start_over_A_ref"]) for c in comps)


def test_quality_factor_propagates_linearly():
    re, im = _rec(0.4, 1e-4, 2e-4, [0.39, 0.399, 0.4]), _rec(-0.02, 1e-5, 3e-5, [-0.021, -0.0201, -0.02])
    q = features._q_scalar(re, im)
    assert q["v"] == pytest.approx(10.0)
    assert q["lad"]["sigma_num"] == pytest.approx(10.0 * (1e-4 / 0.4 + 1e-5 / 0.02))
    assert q["u_other"] == pytest.approx(10.0 * (2e-4 / 0.4 + 3e-5 / 0.02))
    assert q["lad"]["levels"] == pytest.approx([0.39 / 0.042, 0.399 / 0.0402, 10.0])


def test_decision_follows_the_stage3_rule_and_needs_complete_records():
    a, b = _rec(1.0, 1e-3, 1e-3), _rec(1.1, 1e-3, 1e-3)
    assert features._decide(a, b)["state"] == "SEPARATES"                 # |0.1| > 3 x 4e-3
    assert features._decide(a, _rec(1.005, 1e-3, 1e-3))["state"] == "WITHIN"
    c = _rec(1.1, 1e-3, 1e-3, basis="REFINEMENT_ONLY")
    assert features._decide(a, c)["state"] == "NOT_DECISIVE"                # beyond, but a term is not assessed


def test_packet_times_are_refinement_only(signatures):
    t = []
    for eid in ("qh-EplM-1e+08-E0", "qh-EplM-1e+10-E0", "qh-EplM-1e+12-E0"):
        f = features.entry_features(signatures["entries"][eid])
        assert f["first_packet_t"]["basis"] == "REFINEMENT_ONLY"
        t.append(f["first_packet_t"]["v"])
    # each factor 100 in the hierarchy delays the first QH packet by the same 36.84 M (stage 3, qh_hierarchy_shifts)
    assert t[1] - t[0] == pytest.approx(36.84, abs=0.05) and t[2] - t[1] == pytest.approx(36.84, abs=0.05)
