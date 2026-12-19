"""Uncertainty propagation and decisions on synthetic ladders (stage-3 rules)."""
import numpy as np
import pytest

from eco_distinguish import inputs
from eco_distinguish import uncertainty as unc


def real(nominal, paired, members, interp=None, controls=None, runs=None):
    runs = runs or {rid: {"order": 4.0, "controls_state": "ASSESSED", "controls_reason": "", "interp": True,
                          "n_controls": 1} for rid in members}
    return {"nominal": {"k": nominal}, "paired": {0: {"k": paired[0]}, 1: {"k": paired[1]}},
            "member": {rid: {0: {"k": v[0]}, 1: {"k": v[1]}} for rid, v in members.items()},
            "interp": {rid: (None if v is None else {"k": v}) for rid, v in (interp or {}).items()},
            "controls": {key: (None if v is None else ({} if v == "nan" else {"k": v}))
                         for key, v in (controls or {}).items()},
            "runs": runs}


def conv(x, e):
    """coarse, medium values of an exactly 4th-order ladder whose fine-level estimate is e (1.25 d_mf / 15 = e)."""
    d_mf = 15 * e / 1.25
    return x + 17 * d_mf, x + d_mf


def test_converged_composition_takes_max_of_paired_and_member_sum():
    x = 1.0
    r = real(x, conv(x, 1e-8), {"A": conv(x, 3e-8), "B": conv(x, 4e-8)}, {"A": x, "B": x},
             {("A", "c"): x + 1e-9})
    s = unc.summarize("k", r)
    assert s["ref_state"] == "CONVERGED" and s["mode"] == "ESTIMATE"
    assert s["sigma_ref"] == pytest.approx(7e-8, rel=1e-3)          # member sum beats the paired estimate
    assert s["u_controls"] == pytest.approx(1e-9, rel=1e-6)
    assert s["u"] == pytest.approx(7e-8 + 1e-9, rel=1e-3)
    assert s["basis"] == "COMPLETE"
    assert unc.decide_positive(s) == "RESOLVED"


def test_a_run_that_cancels_has_no_effect():
    x = 0.5
    r = real(x, conv(x, 1e-9), {"BH": (x, x), "CORR": conv(x, 1e-9)}, {"BH": x, "CORR": x})
    s = unc.summarize("k", r)
    assert s["members"]["BH"] == unc.NO_EFFECT and s["members"]["CORR"] == "CONVERGED"


def test_descriptive_spread_and_level_decision():
    # non-monotone member ladder: NON_ASYMPTOTIC; the value is below 3x the member spread -> UNRESOLVED
    x = 3e-8
    r = real(x, (x * 1.01, x * 1.005), {"ECO": (x + 4e-7, x - 1e-7), "BH": conv(x, 1e-12)},
             {"ECO": x, "BH": x}, {("ECO", "c"): x + 1e-11})
    s = unc.summarize("k", r)
    assert s["mode"] == "LEVELS" and s["refinement_term"] == "DESCRIPTIVE_SPREAD"
    assert unc.decide_positive(s) == "UNRESOLVED"


def test_member_bound_only_when_paired_levels_agree_to_roundoff():
    x = 2.0
    r = real(x, (x, x), {"ECO": conv(x, 1e-9), "BH": conv(x, 1e-9)}, {"ECO": x, "BH": x})
    s = unc.summarize("k", r)
    assert s["ref_state"] == "MEMBER_BOUND_ONLY" and s["mode"] == "LEVELS"
    assert s["sigma_ref"] > 0


def test_roundoff_when_nothing_moves():
    x = -5.0
    r = real(x, (x, x), {"A": (x, x), "B": (x, x)}, {"A": x, "B": x})
    s = unc.summarize("k", r)
    assert s["ref_state"] == "ROUNDOFF" and s["sigma_ref"] == 0.0


def test_missing_controls_give_refinement_only_and_no_positive_finding():
    x = 1.0
    runs = {"A": {"order": 4.0, "controls_state": "NOT_ASSESSED", "controls_reason": "raw runs absent",
                  "interp": True, "n_controls": 0}}
    r = real(x, conv(x, 1e-8), {"A": conv(x, 1e-8)}, {"A": x}, {}, runs)
    s = unc.summarize("k", r)
    assert s["basis"] == "REFINEMENT_ONLY"
    assert unc.decide_positive(s) == "NOT_DECISIVE"          # RESOLVED would need the missing term
    r = real(1e-9, conv(1e-9, 1e-8), {"A": conv(1e-9, 1e-8)}, {"A": 1e-9}, {}, runs)
    assert unc.decide_positive(unc.summarize("k", r)) == "UNRESOLVED"    # a negative result stands


def test_control_with_no_finite_sample_is_not_assessed():
    x = 1.0
    r = real(x, conv(x, 1e-8), {"A": conv(x, 1e-8)}, {"A": x}, {("A", "c"): "nan"})
    assert unc.summarize("k", r)["controls_state"] == "NOT_ASSESSED"


def test_ordering_decisions():
    a = {"v": 1.0, "basis": "COMPLETE", "mode": "ESTIMATE", "sigma_ref": 1e-3, "u_other": 0.0, "levels": [1, 1, 1]}
    b = dict(a, v=1.1)
    assert unc.decide_order(a, b) == "DECIDED"
    assert unc.decide_order(a, dict(a, v=1.004)) == "UNDECIDED"
    assert unc.decide_order(a, dict(b, basis="REFINEMENT_ONLY")) == "NOT_DECISIVE"
    lv = {"v": 1.0, "basis": "COMPLETE", "mode": "LEVELS", "sigma_ref": 1e-3, "u_other": 0.0,
          "levels": [1.2, 1.05, 1.0]}
    flip = dict(a, v=1.1, levels=[1.1, 1.1, 1.1])        # [1.2, 1.05, 1.0] - 1.1 changes sign between levels
    assert unc.decide_order(lv, flip) == "LEVEL_DEPENDENT"
    assert unc.decide_order(dict(lv, levels=[1.0, 1.0, 1.0]), flip) == "DECIDED"


def test_shared_runs_vary_together():
    """A run present in both members is varied in both at once: QH - BH stays the correction on every level."""
    t = np.arange(50.0)
    bh = inputs.Run("BH", (np.sin(t) + 1e-3, np.sin(t) + 1e-4, np.sin(t)), 4.0, np.zeros(50), [("c", np.ones(50))],
                    "ASSESSED")
    corr = inputs.Run("CORR", (0.1 * t, 0.1 * t, 0.1 * t), 4.0, None, [], "ASSESSED")
    T = inputs.Signal("T", "q", "T", ((bh, 1.0), (corr, 1.0)))
    B = inputs.Signal("B", "q", "B", ((bh, 1.0),))
    seen = []
    unc.realizations(T, B, lambda a, b, d: seen.append((np.max(np.abs((a - b) - d)), np.array_equal(d, 0.1 * t)))
                     or {"k": 0.0})
    assert all(exact for _, exact in seen)                  # the difference is the correction itself, exactly
    assert max(x for x, _ in seen) < 1e-15
