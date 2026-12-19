"""Accepted-entry filtering, BH pairing and the run decomposition of the signals."""
from types import SimpleNamespace

import numpy as np
import pytest

from eco_distinguish import conventions as C
from eco_distinguish import inputs


def test_fourteen_accepted_entries_and_the_two_exclusions(e0):
    assert len(e0.entries) == 14
    assert sorted(e0.excluded) == sorted(C.EXPECTED_EXCLUDED)
    for ex in C.EXPECTED_EXCLUDED:
        assert ex not in e0.entries
        assert not any(ex in rid for rid in e0.runs)
    counts = {m: sum(1 for e in e0.entries.values() if e.model == m) for m in C.MODEL_ORDER}
    assert counts == {"GS": 4, "WH": 4, "BS": 3, "QH": 3}


def test_bh_pairing(e0):
    shared = e0.runs["BH"]
    for e in e0.entries.values():
        (bh, c), = e.B.terms
        assert c == 1.0
        if e.model == "GS":
            assert bh.rid == f"BHGS:{e.entry_id}"
        else:
            assert bh is shared
    gs = [e0.runs[r] for r in e0.runs if r.startswith("BHGS:")]
    assert len(gs) == 4


def test_qh_total_is_stage_plus_stored_correction(e0):
    for e in e0.entries.values():
        d = inputs.difference(e.T, e.B)
        if e.model == "QH":
            assert [r.rid for r, _ in d.terms] == [f"CORR:{e.entry_id}"]     # the BH stage cancels exactly
            for lv in range(3):
                levels = {r.rid: lv for r in e.T.runs}
                assert np.array_equal(d.value(levels), e.R.value(levels))
        else:
            assert sorted(r.rid for r, _ in d.terms) == sorted(r.rid for r in e.R.runs)


def test_inconclusive_record_is_refused():
    rec = SimpleNamespace(entry_id="x", usable_for_claims=False, t=np.arange(C.N_SAMPLES) * C.DT)
    with pytest.raises(inputs.InputError):
        inputs.build([rec], "E0", {})


def test_signal_levels_and_perturbation():
    t = np.arange(10.0)
    r1 = inputs.Run("A", (t * 0 + 1, t * 0 + 2, t * 0 + 3), 4.0, None)
    r2 = inputs.Run("B", (t * 0 + 10, t * 0 + 20, t * 0 + 30), 4.0, None)
    s = inputs.Signal("s", "e", "T", ((r1, 1.0), (r2, -1.0)))
    assert np.all(s.value() == 3 - 30)
    assert np.all(s.value({"A": 0}) == 1 - 30)
    assert np.all(s.value(perturb={"B": t * 0 + 1}) == 3 - 31)


def test_controls_and_interpolation_are_present_for_every_run(e0):
    for r in e0.runs.values():
        assert r.interp is not None                  # from the library exports: present in a clone
    missing = [r.rid for r in e0.runs.values() if r.controls_state != "ASSESSED"]
    if missing:
        pytest.skip("the systematic control waveforms need the stage-3 raw runs (signatures/runs): "
                    + e0.runs[missing[0]].controls_reason)
    for r in e0.runs.values():
        assert r.controls and all(np.all(np.isfinite(d)) for _, d in r.controls)
