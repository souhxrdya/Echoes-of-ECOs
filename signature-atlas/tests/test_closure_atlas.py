"""Closure-pass adversarial tests of atlas.py (synthetic analyses and targeted results in temporary folders; no
library data, no pipeline run).

Each test feeds a case that used to slip through and checks the honest clause, claim status, evidence basis and
generated text: a missing basis read as COMPLETE, a tension or a resolved opposite trend without the controls term
read as a failure, a producer's 'not shown within the tolerance' (or an excess on the coarse level, or without a
method term) read as a decisive FAIL, a component found only in a control record read as a changed or new pole, a
warning's raw follow-up value compared without its uncertainty, an unobserved pole or component read as a pass or
as "absent", a failed search read as 'not found', a class forced, a sentence not backed by a clause, a table row
split by '|', and a stale, missing or unhashed raw input accepted by the staleness guard."""
import copy
import hashlib
import json
import math
import re

import pytest

from eco_atlas import atlas
from eco_atlas import paths as atlas_paths
from eco_atlas.atlas import COMPLETE, FAIL, PASS, REFINEMENT_ONLY, UNQUANTIFIED, UNT, C
from eco_signatures import RULES_VERSION, __version__, paths, qhlong, rootcheck, rules
from eco_signatures.classify import LOOP_ROW, SUPPORTING
from eco_signatures.controls import B0, EXPERIMENTS

GS_IDS = {"gs-compactness-0.44-E0": 0.44, "gs-compactness-0.47-E0": 0.47}
WH_IDS = {"wh-r0_over_M-2.005-E0": 2.005, "wh-r0_over_M-2.02-E0": 2.02}
BS_ID = "bs-sigma_c-0.22-E0"
QH_IDS = {"qh-EplM-1e+08-E0": 1e8, "qh-EplM-1e+10-E0": 1e10}
BH = [0.3736716844180418, -0.08896231568893546]
UNL = (0.47, -0.04)
GS_POLES = {0.44: ((0.44, -0.0636), 0.20, 30.0), 0.47: ((0.40, -0.030), 0.40, 40.0)}
WH_POLES = {2.005: {"slow": (0.25, -0.000138), "dom": (0.425, -0.0269)}, 2.02: {"slow": (0.30, -0.001), "dom": (0.45, -0.03)}}
TEST_POLES = ((0.25, -0.01), (0.35, -0.03), (0.5, -0.08))


def sha(p) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------------ synthetic analyses
def comp(w, amp=0.1, cs="ASSESSED", s=1e-7, **kw):
    """A stable component as signatures._ringing stores it (refinement, method and control terms of s)."""
    c = {"omega": list(w), "amplitude_at_start_over_A_ref": amp, "decay_time": 1.0 / abs(w[1]),
         "re": {"state": "CONVERGED", "sigma_num": s, "p_obs": 4.0}, "im": {"state": "CONVERGED", "sigma_num": s, "p_obs": 4.0},
         "sigma_method_re": s, "sigma_method_im": s, "sigma_controls_re": s, "sigma_controls_im": s,
         "controls_state": cs, "non_oscillatory": False, "bh_qnm_like": False, "unlisted": False, "interp_state": "ASSESSED", "sigma_interp_re": 0.0, "sigma_interp_im": 0.0, "sigma_interp_a190": [0.0, 0.0]}
    c.update(kw)
    return c


def mode(bid, w):
    return {"branch_id": bid, "family": "f", "omega": list(w), "sigma_num": 1e-12, "evidence": "VERIFIED_BY_VARIATION",
            "exhaustive": False, "bh_counterpart": None}


def mrow(bid, w, state="CONSISTENT", basis=COMPLETE, **kw):
    seen = state != "NOT_SEEN"
    r = {"branch_id": bid, "mode": list(w), "component": list(w) if seen else None,
         "difference": [1e-8, 1e-8] if seen else None,
         "combined_sigma": [1e-6, 1e-6] if state in ("CONSISTENT", "TENSION") else None,
         "state": state, "basis": basis if state in ("CONSISTENT", "TENSION") else None}
    r.update(kw)
    return r


def cavrow(bid, w, im_ratio=1.0 + 1e-4, phase=1e-5, spread=1e-8, approx=1e-5, exact="LOOP_ROOT"):
    fo = {"im_ratio": im_ratio, "phase_residual": phase, "absL": 0.99, "tau_loop": 56.0, "dlnL_domega": 0.2,
          "derivative_spread": {"im_ratio": spread, "phase_residual": spread},
          "approximation_error_estimate": {"im_ratio": approx, "phase": approx},
          "interpolation_shift": {"im_ratio": 1e-3, "phase": 1e-4}, "first_order_error": [0.0, 0.0],
          "second_order_error": [0.0, 0.0]}
    return {"branch_id": bid, "omega": list(w), "first_order": fo, "grid": {"im_ratio": im_ratio + 1e-3, "phase_residual": phase},
            "exact_state": exact, "exact": {"state": "COMPUTED", "offset": [1e-13, 1e-13], "spread": [1e-13, 1e-13],
                                            "abs_1_minus_L_at_omega": 1e-11, "x_out": {"base": 99.0}}}


def bh_ringing(state="MINUS_BH", basis=COMPLETE, found=None, rec_state="CALIBRATED", unc=1e-9, found_state=None,
               undecided=()):
    return {"residual_vs_bh_reference": {"bh_a190": [0.03, 0.0], "residual_a190": [-0.03, 0.0], "ratio": [-1.0, 0.0],
                                         "abs_sum": 1e-9, "uncertainty": unc, "tolerance": 3e-5, "basis": basis,
                                         "state": state},
            "not_compared_reason": None,
            "eco_total": {"status": "OK", "window": [190.0, 500.0], "floor_state": COMPLETE, "found": found,
                          "found_state": found_state or ("NOT_FOUND" if found is None else "FOUND"),
                          "undecided": list(undecided),
                          "recoverability": {"state": rec_state,
                                             "A_thr_over_A_ref": 3e-4 if rec_state == "CALIBRATED" else None,
                                             "threshold_bracketed": True, "floor_state": COMPLETE}},
            "bh_reference_amplitude": 0.05}


def windows(state=COMPLETE):
    return {w: {"state": state, "resolved": True, "snr_num": 100.0} for w in ("P", "R", "L", "PR")}


def pulses(n=1, amp=0.0011, search="COMPLETED", floor=COMPLETE, **kw):
    ps = [{"t": 320.0 + 160.0 * i, "t_crest": 320.0 + 160.0 * i, "amplitude_over_A_ref": amp * 0.01 ** i,
           "amplitude_analytic_over_A_ref": amp * 0.01 ** i + 1e-9,
           "a_levels": {"state": "CONVERGED", "sigma_num": 1e-12}, "sigma_method_amplitude_over_A_ref": 1e-9}
          for i in range(n)]
    pu = {"search_state": search, "floor_state": floor, "count_per_level": [n] * 3, "n_separated": n, "n_candidates": n,
          "pulses": ps, "pulse_like": None, "spacing_scatter": None, "search_window": [150.0, 505.0],
          "sensitivity_state": "FLOOR_LIMITED", "effective_threshold_over_stated_max": [1.0] * 3,
          "leakage_limited_spans": [[], [], []],
          "controls": {"state": "ASSESSED", "sum_rel_da": [1e-9] * n, "sum_abs_dt": [1e-9] * n},
          "interpolation": {"state": "ASSESSED", "rel_da": [0.0] * n, "abs_dt": [0.0] * n}}
    pu.update(kw)
    return pu


def table(*rows):
    return [{"criterion": c, "status": st, **({"role": SUPPORTING} if sup else {})} for c, st, sup in rows]


def clean_table(n_status=FAIL, loop="NOT_APPLICABLE", rest=PASS):
    return table(("cavity structure", rest, False), ("pulse search completed against a complete floor", rest, False),
                 (">= 3 separated packets", n_status, False), ("pulse-like (FWHM <= 0.5 spacing)", rest, False),
                 (LOOP_ROW, loop, False))


def base(eid, model, value, label, **kw):
    e = {"entry_id": eid, "model": model, "value": value, "label": label, "state": "OK", "reasons": [],
         "usable_for_claims": True, "params": {}, "provenance": {"file": f"entries/{eid}.json", "file_sha256": "0" * 64},
         "windows": windows(), "pulses": pulses(), "amplitudes": {}, "warnings": {}, "delays": {}, "onset": {},
         "loop_delay_test": None, "controls_provenance": {"state": "ASSESSED"}, "modes": [], "cavity": None,
         "class": {"label": "INCONCLUSIVE", "reason": "", "tables": {"CLEAN_ECHO_TRAIN": clean_table()}}}
    e.update(kw)
    return e


def trapped(dom, slow):
    return {"label": "TRAPPED_RESONANCE", "reason": "", "tables": {"CLEAN_ECHO_TRAIN": clean_table()},
            "trapping": {"dominant_pole": list(dom), "slowest_pole": list(slow), "qualifier": "trapped (Q 3.5)"}}


def gs_entry(eid, value):
    w, absl, tau = GS_POLES[value]
    bid = f"GS-axial-0@{value:g}"
    return base(eid, "GS", value, f"GS M/a={value:g}",
                ringing={"status": "OK", "floor_state": COMPLETE, "window": [190.0, 500.0],
                         "stable_components": [comp(w)], "mode_comparison": [mrow(bid, w)], "bh_ringing": bh_ringing()},
                modes=[mode(bid, w)],
                cavity={"modes": [cavrow(bid, w)],
                        "at_dominant_pole": {"absL": absl, "tau_loop": tau, "resolved": True,
                                             "interpolation": {"absL": 1e-6, "tau_loop": 1e-4}}},
                **{"class": trapped(w, w)})


def wh_entry(eid, value):
    p = WH_POLES[value]
    ids = {k: f"WH-{k}@{value:g}" for k in p}
    comps = [comp(p["slow"], amp=0.05), comp(p["dom"], amp=0.1)]
    if value == 2.02:
        comps.append(comp(UNL, amp=0.01, unlisted=True))
    return base(eid, "WH", value, f"WH r0/M={value:g}",
                ringing={"status": "OK", "floor_state": COMPLETE, "window": [190.0, 500.0], "stable_components": comps,
                         "mode_comparison": [mrow(ids[k], p[k]) for k in ("slow", "dom")], "bh_ringing": bh_ringing()},
                modes=[mode(ids[k], p[k]) for k in ("slow", "dom")],
                cavity={"modes": [cavrow(ids[k], p[k]) for k in ("slow", "dom")],
                        "at_dominant_pole": {"absL": 0.3, "tau_loop": 40.0, "resolved": True,
                                             "interpolation": {"absL": 1e-6, "tau_loop": 1e-4}}},
                **{"class": trapped(p["dom"], p["slow"])})


def bs_entry():
    rec = [{"omega": list(w), "state": "CALIBRATED", "A_thr_over_A_ref": 1e-5, "floor_state": COMPLETE,
            "threshold_bracketed": True, "component_before_injection": None} for w in TEST_POLES]
    stellar = table(("no photon-sphere cavity, no sharp interface", PASS, False), ("residual resolved in P or R", PASS, False),
                    ("late residual is BH-ringdown removal (BH_DEFICIT confirmed in L)", PASS, False),
                    ("(b) a supporting row", FAIL, True))
    return base(BS_ID, "BS", 0.22, "BS sigma_c=0.22",
                ringing={"status": "OK", "floor_state": COMPLETE, "window": [190.0, 450.0],
                         "stable_components": [comp(BH, bh_qnm_like=True)], "mode_comparison": [],
                         "bh_ringing": bh_ringing(), "bs_recoverability": rec},
                amplitudes={"A_res_PR": {"value": 0.5}, "A_res_L": {"value": 0.05}, "kappa_L": {"value": 0.8}},
                warnings={"BH_DEFICIT_L": {"state": "CONFIRMED", "f_0": 0.9}},
                **{"class": {"label": "STELLAR_RESPONSE", "reason": "",
                             "tables": {"STELLAR_RESPONSE": stellar, "CLEAN_ECHO_TRAIN": clean_table(rest=FAIL)}}})


def weak_table(st=PASS):
    return table(("cavity structure", PASS, False), ("residual resolved in L", PASS, False),
                 ("at most two separated packets", st, False))


def qh_entry(eid, value):
    return base(eid, "QH", value, f"QH E_Pl M=1e{round(math.log10(value))}", params={"EplM": value},
                qh_loop={"omega": [0.05, rules.ATLAS_QH_OMEGA, 1.0], "absL": [0.5, 0.0065, 1e-5],
                         "tau_loop": [160.0, 164.0, 170.0], "forward_prediction": None, "identity_check": None},
                **{"class": {"label": "WEAK_DELAYED_CORRECTION", "reason": "",
                             "tables": {"WEAK_DELAYED_CORRECTION": weak_table(), "CLEAN_ECHO_TRAIN": clean_table()}}})


def not_assessed_terms(interpolation, method) -> dict:
    """A delay_terms / mismatch_terms record as delays._hierarchy_terms writes it when the records' controls were not
    assessed: the known interpolation and method terms, no sum (the REFINEMENT_ONLY convention)."""
    return {"controls": None, "controls_state": "NOT_ASSESSED", "interpolation": interpolation, "interp_state": "ASSESSED",
            "method": method, "sum_non_refinement": None, "missing": ["controls"]}


def make_sig(cat_sha=None) -> dict:
    ents = {**{e: gs_entry(e, v) for e, v in GS_IDS.items()}, **{e: wh_entry(e, v) for e, v in WH_IDS.items()},
            BS_ID: bs_entry(), **{e: qh_entry(e, v) for e, v in QH_IDS.items()}}
    a, b = list(QH_IDS)
    shift = {"pair": [a, b], "supports_claims": True, "delay_predicted": 8 * math.log(100.0),
             "delay_measured_xcorr": 8 * math.log(100.0) + 1e-6, "delay_xcorr_state": "OK",
             "delay_measured_xcorr_levels": {"state": "CONVERGED", "sigma_num": 1e-7}, "levels": [1e-7, 1e-7, 1e-7],
             "delay_terms": not_assessed_terms(2e-8, 3e-8), "mismatch_terms": not_assessed_terms(1e-9, 2e-9)}
    return {"rules_version": RULES_VERSION, "version": __version__, "code_sha256": "CODE",
            "library": {"catalogue_sha256": cat_sha}, "entries": ents, "qh_hierarchy_shifts": [shift]}


# ------------------------------------------------------------------------------------------------ targeted results
def pole_row(w, state="UNQUANTIFIED", **kw):
    lad = {"re": {"state": "CONVERGED"}, "im": {"state": "CONVERGED"}}
    r = {"e0": list(w), "control": list(w), "category": "object_pole", "control_category": "object_pole",
         "state": state, "known_terms": {"state": "WITHIN"}, "ladders": {"e0": lad, "control": lad},
         "controls_basis": ["ASSESSED", "NOT_ASSESSED"], "difference": [1e-8, 1e-8]}
    r.update(kw)
    return r


def controls_file(sig: dict) -> dict:
    rows = {}
    for m, eid in B0.items():
        s0 = sig["entries"][eid]
        for tag in EXPERIMENTS:
            r = {"experiment": {"sigma": 3.0}, "retarded_shift_M": 0.0, "control_floor_L": {"state": REFINEMENT_ONLY},
                 "class_e0": s0["class"]["label"], "class_control": s0["class"]["label"],
                 "flips_on_incomplete_floor": [], "not_comparable": [], "poles": [], "new_in_control": [],
                 "amplitude_ratios": {"A_res_L": {"value": 1.2}}}
            if m in ("GS", "WH"):
                r["poles"] = [pole_row(c["omega"]) for c in s0["ringing"]["stable_components"] if not c.get("unlisted")]
            if m == "BS":
                r["poles"] = [{"e0": BH, "control": BH, "category": "subtracted_bh_mode",
                               "control_category": "subtracted_bh_mode", "state": "UNQUANTIFIED"}]
                r["bs"] = {"f_0": [0.9, 0.88], "deficit_state": ["CONFIRMED", "CONFIRMED"]}
            if m == "QH":
                r["qh_first_packet"] = {"shift": 0.72 if tag == "S3" else -0.1}
            rows[f"{m}@{tag}"] = r
    return {"computed_from": {}, "runs": {}, "rows": rows}


def unlisted_file(**kw) -> dict:
    row = {"entry_id": "wh-r0_over_M-2.02-E0", "component": list(UNL), "supports_claims": True,
           "state": "CONFIRMED_POLE", "basis": COMPLETE}
    row.update(kw)
    return {"computed_from": {"modes_sha256": "m" * 64}, "rows": [row]}


def qh_long_file(repo, n=3, supported=None, fwd=None, x_r=300.0) -> dict:
    f = repo / "signatures" / "runs" / "qh-long" / "fine.npz"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_bytes(b"fine record")
    supported = supported or [True] * n
    fwd = fwd or ["PASS"] * n
    pk = []
    for i in range(n):
        p = {"index": i + 1, "window": [300.0 + 150 * i, 450.0 + 150 * i], "supported": supported[i],
             "reason": "" if supported[i] else "peak / local uncertainty 3 < 10",
             "peak_over_local_uncertainty": 50.0 if supported[i] else 3.0,
             # the numbers that make the stored flag (qhlong.analyse; atlas._qh_support reads them, re-audit ITEM1-F5)
             "local_support_state": "SUPPORTED" if supported[i] else "NOT_SUPPORTED",
             "present_in_all_constructions": True,
             "local_uncertainty_at_peak_over_A_ref": {k: 1e-6 for k in ("refinement", "construction", "start",
                                                                        "independent", "interpolation",
                                                                        "noncausal_floor")},
             "observables": {"t_peak": {"value": 325.0 + 150 * i, "total": 0.1}}, "amplitude_over_A_ref": 1e-3 * 0.1 ** i}
        if i:
            p["spacing_t_peak"] = {"value": 150.0, "uncertainty": 0.2, "truncated_window": False}
            p["amplitude_ratio_to_previous"] = {"value": 0.1, "relative_uncertainty": 0.01, "truncated_window": False}
            lv = {"PASS": [0.03] * 3, "FAIL": [0.08] * 3}.get(fwd[i], [0.03, None, 0.03])   # as qhlong grades them
            p["forward_prediction"] = None if fwd[i] is None else {"status": fwd[i], "max_mismatch_levels": lv,
                                                                   "max_mismatch_method": 0.001,
                                                                   "basis": REFINEMENT_ONLY}
            p["identity_check"] = {"status": "FAIL", "max_mismatch_levels": [0.9] * 3}   # construction identity only
        pk.append(p)
    return {"computed_from": {"rules_version": RULES_VERSION, "version": __version__, "code_sha256": "CODE"},
            "code_sha256": "CODE",
            "record": {"params": {"EplM": 1e8, "gamma": 1.0}, "settings": {"t_end": 1000.0, "scattering_x_right": x_r},
                       "endpoints": {"record_coverage_M": [0.0, 1000.0], "envelope_samples_M": [0.0, 999.95],
                                     "packet_search_M": [198.0, 985.0], "record_edge_M": 15.0,
                                     "edge_sensitivity_cut_M": 985.0}},
            "packets": pk, "inputs": {"signatures/runs/qh-long/fine.npz": sha(f)},
            "aliasing_demonstration": {"state": "REPORTED", "max_deviation_over_A_ref": 0.5, "summary": "descriptive"}}


# ------------------------------------------------------------------------------------------------ fixtures
@pytest.fixture
def cat(tmp_path, monkeypatch):
    p = tmp_path / "catalogue.json"
    ids = [(e, "GS") for e in GS_IDS] + [(e, "WH") for e in WH_IDS] + [(BS_ID, "BS")] + [(e, "QH") for e in QH_IDS]
    p.write_text(json.dumps({"entries": [{"entry_id": e, "model": m} for e, m in ids]}), encoding="utf8")
    monkeypatch.setattr(paths, "CATALOGUE", p)
    return p


@pytest.fixture
def repo(tmp_path, monkeypatch):
    r = tmp_path / "repo"
    r.mkdir()
    monkeypatch.setattr(paths, "REPO_ROOT", r)
    return r


def run(sig, targeted=None) -> dict:
    return {c["id"]: c for c in atlas.claims(sig, targeted or {})}


def clauses(claim, *parts):
    return [c for c in claim["clauses"] if all(p in c["clause"] for p in parts)]


def one(claim, *parts):
    found = clauses(claim, *parts)
    assert len(found) == 1, (parts, [c["clause"] for c in claim["clauses"]])
    return found[0]


# ------------------------------------------------------------------------------------------------ verdict helpers
def test_missing_basis_is_never_complete():
    cl = [C("a", PASS, None, COMPLETE), C("b", PASS, None, None)]
    assert atlas.basis_of(cl) == UNQUANTIFIED
    assert atlas.worst("BOGUS") == UNQUANTIFIED and atlas.worst() == UNQUANTIFIED
    assert atlas.verdict(cl, "ESTABLISHED") == "UNDETERMINED"
    assert any("evidence basis None" in x for x in atlas.not_passed(cl))


@pytest.mark.parametrize("kind", ["ESTABLISHED", "INTERNAL_CONSISTENCY", "NEGATIVE"])
def test_refinement_only_downgrade_applies_to_every_kind(kind):
    cl = [C("a", PASS, None, COMPLETE), C("b", PASS, None, REFINEMENT_ONLY)]
    assert atlas.verdict(cl, kind) == f"{kind}_REFINEMENT_ONLY"
    assert atlas.verdict(cl[:1], kind) == kind


def test_table_status_skips_supporting_rows_and_never_passes_not_run():
    assert atlas.table_status(table(("a", PASS, False), ("b", FAIL, True))) == PASS
    assert atlas.table_status(table(("a", PASS, False), ("b", "NOT_RUN", False))) == UNT
    assert atlas.table_status(table(("a", "NOT_APPLICABLE", False))) == UNT
    assert atlas.table_status(table(("a", PASS, False), ("b", FAIL, False))) == FAIL
    assert atlas.table_status([]) == UNT


def test_tolerance_and_trend_fail_only_on_a_complete_basis():
    assert atlas._tri("t", 0.5, 0.1, 0.2, REFINEMENT_ONLY)["status"] == UNT
    assert atlas._tri("t", 0.5, 0.1, 0.2, COMPLETE)["status"] == FAIL
    ok = atlas._tri("t", 0.05, 0.1, 0.2, REFINEMENT_ONLY)
    assert ok["status"] == PASS and ok["basis"] == REFINEMENT_ONLY
    assert atlas._tri("t", 0.15, 0.1, 0.2, COMPLETE)["status"] == UNT
    assert atlas._tri("t", 0.0, None, 0.2, COMPLETE)["status"] == UNT
    assert atlas.trend_clause("t", 1.0, 0.0, 0.01, 0.01, +1, REFINEMENT_ONLY)["status"] == UNT
    assert atlas.trend_clause("t", 1.0, 0.0, 0.01, 0.01, +1, COMPLETE)["status"] == FAIL
    assert atlas.trend_clause("t", 0.0, 1.0, None, 0.01, +1, COMPLETE)["status"] == UNT


def test_levels_tolerance_fails_only_when_every_level_exceeds_on_a_complete_basis():
    """A mismatch tested on the three levels: an excess without the uncertainty term, an excess on the coarser levels
    only, or a tolerance inside the uncertainty is not decisive (it used to fail on max(levels) alone)."""
    t = lambda lv, u, b: atlas._levels_tol("m", lv, u, 0.05, b)
    assert (t([0.06] * 3, None, COMPLETE)["status"], t([0.06] * 3, None, COMPLETE)["basis"]) == (UNT, REFINEMENT_ONLY)
    assert t([0.06] * 3, None, REFINEMENT_ONLY)["status"] == UNT and "not decisive" in t([0.06] * 3, None, COMPLETE)["clause"]
    assert t([0.06, 0.01, 0.01], 0.002, COMPLETE)["status"] == UNT          # coarse level only: a refinement effect
    assert t([0.049] * 3, 0.002, COMPLETE)["status"] == UNT                 # 0.047 < 0.05 < 0.051
    assert "is within the tolerance, but not with its other terms (+ 0.002)" in t([0.049] * 3, 0.002, COMPLETE)["clause"]
    assert "is not beyond the tolerance on every level" in t([0.06, 0.01, 0.01], 0.002, COMPLETE)["clause"]
    assert t([0.06] * 3, 0.002, COMPLETE)["status"] == FAIL
    assert t([0.06] * 3, 0.002, REFINEMENT_ONLY)["status"] == UNT
    ok = t([0.03] * 3, None, COMPLETE)                                      # within the known terms only
    assert (ok["status"], ok["basis"]) == (PASS, REFINEMENT_ONLY)
    assert t([0.03] * 3, 0.002, COMPLETE)["basis"] == COMPLETE and t([0.049] * 3, 0.0, COMPLETE)["status"] == PASS
    for bad in ([0.03, None, 0.03], [0.03] * 2, None, "0.03"):
        assert (t(bad, 0.002, COMPLETE)["status"], t(bad, 0.002, COMPLETE)["basis"]) == (UNT, UNQUANTIFIED)
    assert t([0.03] * 3, math.nan, COMPLETE)["status"] == UNT
    # a stored status that disagrees with its own numbers is an inconsistent input
    assert atlas._checked(t([0.06] * 3, 0.002, COMPLETE), PASS)["status"] == UNT
    assert atlas._checked(t([0.03] * 3, 0.002, COMPLETE), FAIL)["basis"] == UNQUANTIFIED
    assert atlas._checked(t([0.03] * 3, 0.002, COMPLETE), None)["status"] == PASS


def test_match_clause_tension_needs_the_controls_term():
    w = (0.4, -0.05)
    assert atlas._match_clause("x", mrow("b", w, "TENSION", REFINEMENT_ONLY))["status"] == UNT
    assert atlas._match_clause("x", mrow("b", w, "TENSION", COMPLETE))["status"] == FAIL
    assert atlas._match_clause("x", mrow("b", w, "TENSION", COMPLETE), REFINEMENT_ONLY)["status"] == UNT
    ok = atlas._match_clause("x", mrow("b", w, "CONSISTENT", REFINEMENT_ONLY))
    assert (ok["status"], ok["basis"]) == (PASS, REFINEMENT_ONLY)
    nob = atlas._match_clause("x", mrow("b", w, "CONSISTENT", None))
    assert (nob["status"], nob["basis"]) == (PASS, UNQUANTIFIED)
    assert atlas._match_clause("x", mrow("b", w, "SEEN_UNQUANTIFIED"))["status"] == UNT


# ------------------------------------------------------------------------------------------------ E0 claims
def test_happy_path_statuses(cat):
    c = run(make_sig())
    want = {"GS-1": "INTERNAL_CONSISTENCY", "GS-2": "ESTABLISHED", "WH-1": "INTERNAL_CONSISTENCY",
            "WH-2": "ESTABLISHED", "CAV-1": "INTERNAL_CONSISTENCY", "CAV-2": "INTERNAL_CONSISTENCY",
            "CAV-3": "INTERNAL_CONSISTENCY", "BHQ-1": "ESTABLISHED", "BS-1": "ESTABLISHED",
            "QH-1": "INTERNAL_CONSISTENCY_REFINEMENT_ONLY", "QH-2": "INTERNAL_CONSISTENCY", "NEG-1": "NEGATIVE",
            "LIM-1": "LIMITATION", "CTL-1": "UNTESTED", "UNL-1": "UNTESTED", "QH-3": "UNTESTED", "UNT-2": "UNTESTED"}
    assert {k: c[k]["status"] for k in want} == want
    json.dumps(list(c.values()), allow_nan=False)
    json.dumps([atlas.entry_summary(s) for s in make_sig()["entries"].values()], allow_nan=False)


def test_population_clause_on_a_missing_or_rejected_entry(cat):
    sig = make_sig()
    del sig["entries"]["gs-compactness-0.47-E0"]
    c = run(sig)
    assert one(c["GS-1"], "population")["status"] == UNT and c["GS-1"]["status"] == "UNDETERMINED"
    assert c["CAV-1"]["status"] == "UNDETERMINED" and c["CAV-3"]["status"] == "UNDETERMINED"
    assert one(c["GS-2"], "at least two accepted points")["status"] == UNT
    sig = make_sig()
    sig["entries"]["wh-r0_over_M-2.02-E0"]["usable_for_claims"] = False
    c = run(sig)
    assert one(c["WH-2"], "at least two accepted points")["status"] == UNT and c["WH-2"]["status"] == "UNDETERMINED"
    assert "500 M" in c["WH-2"]["caveats"]


def test_lim1_states_the_library_assessment_of_a_qh_test_failed_by_design(cat):
    """An inconclusive QH entry whose original independent-PDE test fails by design: LIM-1 quotes the library's
    assessment (a failed validation test, not a failed model); an entry whose tests both pass adds nothing."""
    sig = make_sig()
    q = sig["entries"]["qh-EplM-1e+08-E0"]
    q.update(usable_for_claims=False, reasons=["model gate failed: original test"],
             validation_assessment={"classification": "ORIGINAL_TEST_FAILED_BY_DESIGN",
                                    "explanation": "failed validation test, not a failed physical model: X"})
    sig["entries"]["qh-EplM-1e+10-E0"]["validation_assessment"] = {"classification": "BOTH_TESTS_PASS",
                                                                   "explanation": "both tests pass"}
    lim = run(sig)["LIM-1"]
    assert lim["status"] == "LIMITATION"
    assert ("QH E_Pl M=1e8 (model gate failed: original test; library assessment ORIGINAL_TEST_FAILED_BY_DESIGN: "
            "failed validation test, not a failed physical model: X)") in lim["statement"]
    assert "both tests pass" not in lim["statement"]


def test_gs1_tension_without_controls_term_is_untested_not_failed(cat):
    sig = make_sig()
    s = sig["entries"]["gs-compactness-0.44-E0"]
    s["ringing"]["mode_comparison"][0].update(state="TENSION", basis=REFINEMENT_ONLY)
    assert run(sig)["GS-1"]["status"] == "UNDETERMINED"
    s["ringing"]["mode_comparison"][0]["basis"] = COMPLETE
    assert run(sig)["GS-1"]["status"] == "NOT_ESTABLISHED"
    s["ringing"]["mode_comparison"][0].update(state="SEEN_UNQUANTIFIED", basis=None, combined_sigma=None)
    c = run(sig)["GS-1"]
    assert c["status"] == "UNDETERMINED"
    assert one(c, "GS M/a=0.44: the dominant late object component")["status"] == UNT


def test_gs1_unmatched_dominant_component_needs_a_complete_floor(cat):
    sig = make_sig()
    s = sig["entries"]["gs-compactness-0.47-E0"]
    s["ringing"]["stable_components"].append(comp((0.6, -0.05), amp=0.5))     # dominant, matched to no verified pole
    dom = "GS M/a=0.47: the dominant late object component"
    assert one(run(sig)["GS-1"], dom)["status"] == FAIL
    s["ringing"]["floor_state"] = REFINEMENT_ONLY          # a positive finding without the controls term
    assert one(run(sig)["GS-1"], dom)["status"] == UNT
    s["ringing"]["stable_components"] = [comp(BH, bh_qnm_like=True)]     # no object component at all
    s["ringing"]["mode_comparison"] = [mrow("GS-axial-0@0.47", GS_POLES[0.47][0], "NOT_SEEN")]
    c = run(sig)["GS-1"]
    assert one(c, dom)["status"] == FAIL and c["status"] == "NOT_ESTABLISHED"     # a negative finding stands


def test_wh1_unseen_pole_is_reported_with_its_calibration_not_decided(cat):
    """A verified pole that is not recovered is an unobserved component: it neither supports nor contradicts the
    agreement of the matched poles, so it is never a clause of WH-1 (it made WH-1 UNDETERMINED in the closure
    regeneration: WH 2.05 odd-3, Q 1.2, Im -0.23, which the method recovers at no injected amplitude up to 0.01 A_ref).
    The statement reports it with what its injection calibration supports: 'not recovered above A_thr' only with a
    calibration on a quantified floor (too low on REFINEMENT_ONLY), the method's blindness, or no calibration."""
    sig = make_sig()
    s = sig["entries"]["wh-r0_over_M-2.005-E0"]
    w = WH_POLES[2.005]["slow"]
    s["ringing"]["mode_comparison"][0] = mrow("WH-slow@2.005", w, "NOT_SEEN", not_seen_reason="NO_STABLE_COMPONENT_IN_GATE",
                                              recoverability={"state": "FLOOR_UNKNOWN", "A_thr_over_A_ref": None})
    c = run(sig)["WH-1"]
    assert not clauses(c, "WH-slow@2.005") and c["status"] == "INTERNAL_CONSISTENCY"
    assert "1 without a usable injection calibration (WH r0/M=2.005 WH-slow@2.005: FLOOR_UNKNOWN)" in c["statement"]
    assert "not recovered above" not in c["statement"] and "absent'" in c["statement"]
    rec = s["ringing"]["mode_comparison"][0]["recoverability"]
    rec.clear()
    rec.update({"state": "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", "A_thr_over_A_ref": None,
                "A_first_failed_over_A_ref": 0.01, "floor_state": COMPLETE})
    c = run(sig)["WH-1"]
    assert c["status"] == "INTERNAL_CONSISTENCY" and "the method is blind there" in c["statement"]
    assert "up to 0.01 A_ref" in c["statement"] and "not recovered above" not in c["statement"]
    rec.clear()
    rec.update({"state": "CALIBRATED", "A_thr_over_A_ref": 1e-4, "threshold_bracketed": False, "floor_state": COMPLETE})
    c = run(sig)["WH-1"]
    assert c["status"] == "INTERNAL_CONSISTENCY" and not clauses(c, "WH-slow@2.005")
    assert "not recovered above that amplitude" in c["statement"] and "bracketed for 0" in c["statement"]
    assert "too low" not in c["statement"]
    rec["floor_state"] = REFINEMENT_ONLY
    assert "on a REFINEMENT_ONLY floor for 1, where A_thr can only be too low" in run(sig)["WH-1"]["statement"]
    rec["floor_state"] = UNQUANTIFIED                   # no limit on an unquantified floor: not a calibrated threshold
    st = run(sig)["WH-1"]["statement"]
    assert "not recovered above" not in st and "1 without a usable injection calibration" in st
    nums = run(sig)["WH-1"]["numbers"]["wh-r0_over_M-2.005-E0"]["not_seen (descriptive)"]
    assert nums[0]["threshold_basis"] == UNQUANTIFIED and nums[0]["calibrated"] is False


def test_cav12_population_missing_blocks_and_tri_state(cat):
    sig = make_sig()
    sig["entries"]["wh-r0_over_M-2.005-E0"]["cavity"] = None
    c = run(sig)
    assert one(c["CAV-1"], "WH r0/M=2.005: cavity block computed")["status"] == UNT
    assert c["CAV-1"]["status"] == c["CAV-2"]["status"] == c["CAV-3"]["status"] == "UNDETERMINED"
    sig = make_sig()
    sig["entries"]["wh-r0_over_M-2.02-E0"]["cavity"]["modes"] = sig["entries"]["wh-r0_over_M-2.02-E0"]["cavity"]["modes"][1:]
    c = run(sig)
    assert "no cavity row" == one(c["CAV-1"], "WH-slow@2.02")["value"] and c["CAV-1"]["status"] == "UNDETERMINED"
    assert one(c["CAV-3"], "WH-slow@2.02")["status"] == UNT
    for im, st, status in ((1.05, PASS, "INTERNAL_CONSISTENCY"), (1.2, FAIL, "NOT_ESTABLISHED"),
                           (1.095, UNT, "UNDETERMINED")):
        sig = make_sig()
        sig["entries"]["wh-r0_over_M-2.005-E0"]["cavity"]["modes"][0] = cavrow("WH-slow@2.005", WH_POLES[2.005]["slow"],
                                                                               im_ratio=im, spread=0.01)
        c = run(sig)
        assert one(c["CAV-1"], "WH-slow@2.005")["status"] == st and c["CAV-1"]["status"] == status
    # Q < 10 only: below the Q gate, named with their exact loop condition from the data (re-audit CAV6-7)
    st = c["CAV-1"]["statement"]
    assert "below the Q gate CAVITY_Q_MIN: not tested by CAV-1/2" in st
    assert "GS M/a=0.44 LOOP_ROOT; GS M/a=0.47 LOOP_ROOT" in st and "covered by CAV-3" not in st
    assert "CAV-3" in c["CAV-1"]["caveats"]
    sig = make_sig()
    sig["entries"]["gs-compactness-0.47-E0"]["cavity"]["modes"][0]["exact_state"] = "NOT_CONVERGED"
    assert "GS M/a=0.47 NOT_CONVERGED" in run(sig)["CAV-1"]["statement"]

    # the uncertainty is K_SIG x (derivative spread + library reflection tolerance + pole sigma_num), terms listed
    # (re-audit CAV6-5): a pole whose |x| clears the tolerance by less than the library term is not decided
    cl = one(c["CAV-1"], "WH-slow@2.005")
    terms = cl["value"]["terms"]
    assert set(terms) == {"derivative_spread", "library_reflection", "pole_sigma_num", "k_sig"}
    assert cl["value"]["uncertainty"] == pytest.approx(rules.K_SIG * (terms["derivative_spread"]
                                                                      + terms["library_reflection"]
                                                                      + terms["pole_sigma_num"]))
    sig = make_sig()
    for m in sig["entries"]["wh-r0_over_M-2.005-E0"]["modes"]:
        m["sigma_num"] = None
    c = run(sig)
    for cid in ("CAV-1", "CAV-2"):
        cl = [x for x in c[cid]["clauses"] if x["clause"].startswith("WH r0/M=2.005 ")]
        assert cl and all(x["status"] == UNT for x in cl), cid          # an unknown term is never zero


def test_cav3_exact_loop_states(cat):
    sig = make_sig()
    c = run(sig)["CAV-3"]
    assert c["kind"] == "INTERNAL_CONSISTENCY" and "6 poles, any Q" in c["statement"]
    sig["entries"]["gs-compactness-0.44-E0"]["cavity"]["modes"][0]["exact_state"] = "NOT_A_LOOP_ROOT"
    assert run(sig)["CAV-3"]["status"] == "NOT_ESTABLISHED"
    sig["entries"]["gs-compactness-0.44-E0"]["cavity"]["modes"][0]["exact_state"] = "UNQUANTIFIED"
    assert run(sig)["CAV-3"]["status"] == "UNDETERMINED"


@pytest.mark.parametrize("state,basis,unc,expect", [
    ("MINUS_BH", REFINEMENT_ONLY, 1e-9, UNT), ("DIFFERENT", REFINEMENT_ONLY, 1e-9, UNT),
    ("DIFFERENT", COMPLETE, 1e-9, FAIL), ("MINUS_BH", COMPLETE, 1e-3, UNT), ("UNINFORMATIVE", COMPLETE, 1e-3, UNT)])
def test_bhq1_residual_comparison_decides_only_on_complete(cat, state, basis, unc, expect):
    sig = make_sig()
    sig["entries"][BS_ID]["ringing"]["bh_ringing"] = bh_ringing(state, basis, unc=unc)
    assert one(run(sig)["BHQ-1"], "BS sigma_c=0.22: residual n = 0")["status"] == expect


def test_bhq1_total_signal_threshold(cat):
    sig = make_sig()
    c = run(sig)["BHQ-1"]
    assert "0.01 of |a(190)|" in c["statement"] and "recovered above" in c["statement"]
    sig["entries"][BS_ID]["ringing"]["bh_ringing"] = bh_ringing(rec_state="NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE")
    c = run(sig)["BHQ-1"]
    assert one(c, "BS sigma_c=0.22: no stable n = 0")["status"] == UNT and c["status"] == "UNDETERMINED"


QH_LABELS = [f"QH E_Pl M=1e{round(math.log10(v))}" for v in QH_IDS.values()]
RMS_OK = "the correction's RMS is below its assessed RMS numerical floor"
WITHIN = "the QH total stays within 1e-6 A_ref of the BH waveform"


def qh_measured(sig, eid, pre=None, cross=None):
    """The QH entry's two graded measurements as signatures.json stores them (warnings_.pre_onset, measures.onset);
    None leaves a record out."""
    s = sig["entries"][eid]
    s.setdefault("warnings", {})
    if pre is not None:
        s["warnings"]["PRE_ONSET"] = pre
    if cross is not None:
        s["onset"] = {"t_c": {"8": 198.0}, "measured": {"1e-06": cross}}
    return s


def pre_rec(state="NOT_RAISED", snr=0.41, floor_state=COMPLETE, window=(100.0, 198.0)) -> dict:
    r = {"name": "PRE_ONSET", "state": state, "snr_num": snr, "floor_state": floor_state,
         "rms_levels": [None if snr is None else snr * 1e-10] * 3, "floor_rms": 1e-10, "t_c8": 198.0}
    if window is not None:
        r["window"] = list(window)
    return r


def cross_rec(value=282.465, floor_test="ABOVE_FLOOR", floor_state=COMPLETE, levels="same") -> dict:
    if levels == "same":
        levels = [None] * 3 if value is None else [value - 1e-5, value - 5e-6, value]
    lv = levels
    return {"value": value, "value_measured": value, "levels": lv, "floor_test": floor_test,
            "floor_state": floor_state}


def bhq1_caveat(sig) -> str:
    c = run(sig)["BHQ-1"]
    return c["caveats"]


def test_bhq1_qh_note_affirms_the_two_measured_statements(cat):
    """QH is not part of BHQ-1.  With both graded measurements present and supporting at every accepted QH point,
    the note states the window RMS of the pre-onset test as an RMS (never as a bound on each sample) and, separately,
    the agreement within 1e-6 A_ref until the measured threshold crossings; neither changes the claim."""
    sig = make_sig()
    before = run(sig)["BHQ-1"]["status"]
    for eid, t6, snr in zip(QH_IDS, (282.465, 319.306), (0.41, 0.53)):
        qh_measured(sig, eid, pre_rec(snr=snr), cross_rec(t6))
    claim = run(sig)["BHQ-1"]
    c = claim["caveats"]
    assert claim["status"] == before
    assert "QH is not part of this claim" in c and "no mode extraction is made on the QH total" in c
    assert ("over 100-198 M (up to the correction's causal onset t_c(8)), " + RMS_OK + " at every accepted QH point "
            "(pre-onset test NOT_RAISED, RMS / floor 0.41-0.53, COMPLETE floor; an RMS over the window, not a bound "
            "on each sample)") in c
    assert ("after 20 M " + WITHIN + " until the correction first reaches 1e-6 A_ref (282.5-319.3 M, a crossing "
            "measured on every refinement level with its threshold above the floor)") in c
    assert "is no evidence about the content of its total after it" in c
    for gone in ("no such", "nothing is said about the correction", "no agreement", "not recorded", "None",
                 "the QH total is the BH waveform within"):
        assert gone not in c, gone


def test_bhq1_qh_note_without_measurements_affirms_nothing(cat):
    """No pre-onset record and no crossing: both are named as not recorded and nothing is affirmed (the old note
    printed 'not recorded' inside a sentence that still affirmed agreement)."""
    c = bhq1_caveat(make_sig())
    assert RMS_OK not in c and WITHIN not in c
    a, b = QH_LABELS
    assert (f"nothing is said about the correction before its causal onset ({a} (pre-onset test not recorded), "
            f"{b} (pre-onset test not recorded))") in c
    assert (f"no agreement within 1e-6 A_ref is stated ({a} (1e-6 A_ref crossing not recorded), {b} (1e-6 A_ref "
            "crossing not recorded))") in c
    assert "None" not in c


@pytest.mark.parametrize("rec,why", [
    (pre_rec("NOT_RUN"), "pre-onset test NOT_RUN"),
    (pre_rec("NOT_APPLICABLE"), "pre-onset test NOT_APPLICABLE"),
    (pre_rec("RAISED", snr=4.0), "pre-onset test RAISED"),
    (pre_rec("CONFIRMED", snr=40.0), "pre-onset test CONFIRMED"),
    (pre_rec("CLEARED", snr=1.5), "pre-onset test CLEARED"),
    ({"name": "PRE_ONSET"}, "pre-onset test not recorded"),
    (pre_rec(snr=1.2), "pre-onset test NOT_RAISED without a recorded RMS / floor below 1"),
    (pre_rec(snr=None), "pre-onset test NOT_RAISED without a recorded RMS / floor below 1"),
    (pre_rec(window=None), "pre-onset test NOT_RAISED without a recorded window"),
    (pre_rec(floor_state=UNQUANTIFIED), "pre-onset test NOT_RAISED without a recorded quantified floor")])
def test_bhq1_qh_note_untested_or_raised_pre_onset_affirms_nothing(cat, rec, why):
    """A pre-onset test that did not run, was raised, confirmed or cleared, or a NOT_RAISED record whose own numbers
    do not show RMS / floor below 1 against a quantified floor, supports no RMS statement; the crossing statement,
    measured separately, is kept."""
    sig = make_sig()
    for eid, t6 in zip(QH_IDS, (282.465, 319.306)):
        qh_measured(sig, eid, copy.deepcopy(rec), cross_rec(t6))
    c = bhq1_caveat(sig)
    assert RMS_OK not in c and "nothing is said about the correction before its causal onset" in c
    assert all(f"{lab} ({why})" in c for lab in QH_LABELS), c
    assert "after 20 M " + WITHIN + " until the correction first reaches 1e-6 A_ref (282.5-319.3 M" in c


@pytest.mark.parametrize("rec,why", [
    (cross_rec(None, "BELOW_FLOOR"), "1e-6 A_ref crossing not measured: BELOW_FLOOR"),
    (cross_rec(None, "FLOOR_UNKNOWN"), "1e-6 A_ref crossing not measured: FLOOR_UNKNOWN"),
    (cross_rec(None, "NOT_FOUND", levels=[None, None, None]), "1e-6 A_ref crossing not measured: NOT_FOUND"),
    (cross_rec(282.465, "BELOW_FLOOR"), "1e-6 A_ref crossing not measured: BELOW_FLOOR"),
    (cross_rec(282.465, None), "1e-6 A_ref crossing not measured: floor test not recorded"),
    (cross_rec(None, levels=[282.465] * 3), "1e-6 A_ref crossing not measured: no crossing time recorded"),
    (cross_rec(282.465, levels=[282.465, None, 282.465]), "1e-6 A_ref crossing not measured on every refinement level"),
    (cross_rec(282.465, floor_state=REFINEMENT_ONLY), "1e-6 A_ref crossing tested against a REFINEMENT_ONLY floor only"),
    (cross_rec(282.465, floor_state=None), "1e-6 A_ref crossing tested against a not recorded floor only")])
def test_bhq1_qh_note_unmeasured_crossing_affirms_no_agreement(cat, rec, why):
    """A crossing that is missing, not found, below or without its floor, not on every level, or tested against an
    incomplete floor supports no agreement within 1e-6 A_ref; the RMS statement, measured separately, is kept."""
    sig = make_sig()
    for eid in QH_IDS:
        qh_measured(sig, eid, pre_rec(), copy.deepcopy(rec))
    c = bhq1_caveat(sig)
    assert WITHIN not in c and "no agreement within 1e-6 A_ref is stated" in c
    assert all(f"{lab} ({why})" in c for lab in QH_LABELS), c
    assert "over 100-198 M (up to the correction's causal onset t_c(8)), " + RMS_OK + " at every accepted QH point" in c


def test_bhq1_qh_note_partially_available_entries(cat):
    """Each statement is made only at the points that support it; the others are named with their reason, never
    covered by 'every accepted QH point'."""
    sig = make_sig()
    (e8, e10), (l8, l10) = list(QH_IDS), QH_LABELS
    qh_measured(sig, e8, pre_rec(), cross_rec(282.465))
    qh_measured(sig, e10, pre_rec("RAISED", snr=3.0), cross_rec(None, "BELOW_FLOOR"))
    c = bhq1_caveat(sig)
    assert "every accepted QH point" not in c
    assert (RMS_OK + f" at {l8} (pre-onset test NOT_RAISED, RMS / floor 0.41, COMPLETE floor; an RMS over the "
            f"window, not a bound on each sample); no such statement is made at {l10} (pre-onset test RAISED)") in c
    assert (WITHIN + f" until the correction first reaches 1e-6 A_ref at {l8} (282.5 M, a crossing measured on every "
            "refinement level with its threshold above the floor); no such agreement is stated at "
            f"{l10} (1e-6 A_ref crossing not measured: BELOW_FLOOR)") in c
    # the two statements are independent: the RMS statement where only the crossing is missing, and the reverse
    sig = make_sig()
    qh_measured(sig, e8, pre_rec(), None)
    qh_measured(sig, e10, None, cross_rec(319.306))
    c = bhq1_caveat(sig)
    assert (RMS_OK + f" at {l8} (pre-onset test NOT_RAISED, RMS / floor 0.41, COMPLETE floor; an RMS over the window, "
            f"not a bound on each sample); no such statement is made at {l10} (pre-onset test not recorded)") in c
    assert (WITHIN + f" until the correction first reaches 1e-6 A_ref at {l10} (319.3 M, a crossing measured on every "
            f"refinement level with its threshold above the floor); no such agreement is stated at {l8} (1e-6 A_ref "
            "crossing not recorded)") in c
    # different pre-onset windows are given point by point
    sig = make_sig()
    qh_measured(sig, e8, pre_rec(window=(100.0, 198.0)), cross_rec(282.465))
    qh_measured(sig, e10, pre_rec(window=(100.0, 206.0)), cross_rec(319.306))
    c = bhq1_caveat(sig)
    assert (f"over 100-198 M at {l8}, 100-206 M at {l10} (up to the correction's causal onset t_c(8)), " + RMS_OK
            + " at every accepted QH point") in c


def test_bhq1_qh_note_malformed_records_read_as_not_recorded(cat):
    """A record of the wrong type (a bare state string, an onset list, a non-dict crossing) is not a measurement."""
    sig = make_sig()
    (e8, e10), (l8, l10) = list(QH_IDS), QH_LABELS
    sig["entries"][e8]["warnings"] = {"PRE_ONSET": "NOT_RAISED"}
    sig["entries"][e8]["onset"] = [282.465]
    sig["entries"][e10]["warnings"] = ["NOT_RAISED"]
    sig["entries"][e10]["onset"] = {"measured": {"1e-06": 282.465}}
    c = bhq1_caveat(sig)
    assert RMS_OK not in c and WITHIN not in c
    assert f"{l8} (pre-onset test not recorded)" in c and f"{l10} (pre-onset test not recorded)" in c
    assert f"{l8} (1e-6 A_ref crossing not recorded)" in c and f"{l10} (1e-6 A_ref crossing not recorded)" in c


def test_bhq1_qh_note_without_accepted_qh_entries():
    assert atlas._qh_total_window([]) == "there is no accepted QH entry, so nothing is said about the QH total"


def test_bhq1_component_found_in_the_total_signal(cat):
    sig = make_sig()
    b = bh_ringing(found=[0.3737, -0.0890])
    b["eco_total"]["floor_state"] = REFINEMENT_ONLY          # a positive finding without the controls term
    sig["entries"][BS_ID]["ringing"]["bh_ringing"] = b
    assert one(run(sig)["BHQ-1"], "BS sigma_c=0.22: no stable n = 0")["status"] == UNT
    b["eco_total"]["floor_state"] = COMPLETE
    c = run(sig)["BHQ-1"]
    assert one(c, "BS sigma_c=0.22: no stable n = 0")["status"] == FAIL and c["status"] == "NOT_ESTABLISHED"


UND_TOTAL = {"omega": [0.3741, -0.0890], "state": "UNQUANTIFIED", "accepted": [None],
             "amplitude_at_start_over_A_ref": 2e-6, "a190_over_A_ref": [1e-6, 1e-6]}


@pytest.mark.parametrize("found_state,undecided,why", [
    ("UNDECIDED", [UND_TOTAL], "whose BH-likeness is not decided: 0.3741-0.089i UNQUANTIFIED; not decisive"),
    ("UNDECIDED", [{**UND_TOTAL, "state": "LEVEL_DEPENDENT"}], "0.3741-0.089i LEVEL_DEPENDENT; not decisive"),
    (None, [], "the reading of the total at the n = 0 frequency is not recorded: unknown, not 'none found'"),
    ("NOT_RUN", [], "the reading of the total at the n = 0 frequency is NOT_RUN: unknown, not 'none found'")])
def test_bhq1_an_undecided_or_unrecorded_reading_of_the_total_is_untested(cat, found_state, undecided, why):
    """re-audit F4/I4-F2: a stable component of the total at the n = 0 frequency whose BH-likeness is not decided
    (LEVEL_DEPENDENT, or UNQUANTIFIED: an unknown term) is a detected feature that is not decided, and a record without
    the reading is unknown: neither is 'no component recovered above A_thr' (it used to PASS on found = None)."""
    sig = make_sig()
    b = bh_ringing(undecided=undecided)
    b["eco_total"]["found_state"] = found_state
    if found_state is None:
        del b["eco_total"]["found_state"]
    sig["entries"][BS_ID]["ringing"]["bh_ringing"] = b
    c = run(sig)["BHQ-1"]
    cl = one(c, "BS sigma_c=0.22: no stable n = 0")
    assert (cl["status"], cl["basis"], c["status"]) == (UNT, UNQUANTIFIED, "UNDETERMINED")
    assert why in cl["clause"], cl["clause"]
    assert cl["value"]["found_state"] == found_state and cl["value"]["undecided"] == undecided
    assert c["numbers"][BS_ID]["eco_total"]["found_state"] == found_state
    b["eco_total"]["found_state"] = "NOT_FOUND"                        # the completed search that found nothing
    assert one(run(sig)["BHQ-1"], "BS sigma_c=0.22: no stable n = 0")["status"] == PASS


def test_bs1_one_clause_per_test_pole(cat):
    sig = make_sig()
    rec = sig["entries"][BS_ID]["ringing"]["bs_recoverability"]
    assert len(clauses(run(sig)["BS-1"], "test pole")) == 3
    rec[1].update(state="NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", A_thr_over_A_ref=None)
    c = run(sig)["BS-1"]
    assert one(c, "test pole 0.35-0.03i")["status"] == UNT and c["status"] == "UNDETERMINED"
    assert "0.35-0.03i: not calibrated on every entry" in c["statement"]
    rec[1].update(state="CALIBRATED", A_thr_over_A_ref=1e-5, component_before_injection=[0.35, -0.03])
    assert run(sig)["BS-1"]["status"] == "NOT_ESTABLISHED"
    sig = make_sig()
    sig["entries"][BS_ID]["windows"]["P"]["state"] = UNQUANTIFIED
    assert one(run(sig)["BS-1"], "STELLAR_RESPONSE")["status"] == UNT


def test_qh1_bases_and_unknown_terms(cat):
    sig = make_sig()
    c = run(sig)["QH-1"]
    assert c["evidence_basis"] == REFINEMENT_ONLY
    assert "gamma = 1 fixed" in c["caveats"] and "not parameter estimation" in c["caveats"]
    assert "no validated complex-frequency continuation" in c["caveats"]
    sig["qh_hierarchy_shifts"][0]["delay_measured_xcorr_levels"]["state"] = "NON_ASYMPTOTIC"
    c = run(sig)["QH-1"]
    assert one(c, "measured delay")["status"] == UNT and c["status"] == "UNDETERMINED"
    sig = make_sig()
    del sig["qh_hierarchy_shifts"][0]["delay_xcorr_state"]
    assert one(run(sig)["QH-1"], "measured delay")["status"] == UNT
    sig = make_sig()
    sig["entries"]["qh-EplM-1e+10-E0"]["pulses"]["pulses"][0]["a_levels"]["state"] = "NON_ASYMPTOTIC"
    assert one(run(sig)["QH-1"], "first-packet amplitudes")["status"] == UNT
    sig = make_sig()
    sig["qh_hierarchy_shifts"] = []
    assert one(run(sig)["QH-1"], "every consecutive pair")["status"] == UNT


def test_qh1_delay_and_mismatch_decide_on_their_full_terms(cat):
    """With controls, interpolation and method terms the delay and the mismatch decide on the floors' basis; a large
    method term makes the delay not decisive; controls that were not assessed leave the known interpolation and method
    terms (REFINEMENT_ONLY); an unknown method term, or a quantity lost in a control, decides nothing (it used to pass
    on the refinement evidence alone, as if zero)."""
    terms = lambda u, **kw: {"controls": u / 3, "interpolation": 0.0, "method": 2 * u / 3, "sum_non_refinement": u,
                             "missing": [], **kw}
    sig = make_sig()
    sh = sig["qh_hierarchy_shifts"][0]
    sh["delay_terms"], sh["mismatch_terms"] = terms(1e-5), terms(1e-7)
    c = run(sig)["QH-1"]
    dl, mm = one(c, "measured delay"), one(c, "shifted shape mismatch")
    assert (dl["status"], dl["basis"]) == (PASS, COMPLETE) and "systematic controls" in dl["clause"]
    assert abs(dl["value"]["uncertainty"] - 3 * (1e-7 + 1e-5)) < 1e-15
    assert (mm["status"], mm["basis"]) == (PASS, COMPLETE) and mm["value"]["uncertainty"] == 1e-7
    assert "beyond 3x its uncertainty (refinement, systematic controls" in c["statement"]
    assert "no correlation between the two runs is credited" in c["caveats"]
    sh["delay_terms"] = terms(1e-3)                      # a method term comparable with the tolerance
    c = run(sig)["QH-1"]
    assert one(c, "measured delay")["status"] == UNT and c["status"] == "UNDETERMINED"
    sh["delay_terms"] = terms(1e-5, method=None, sum_non_refinement=None, missing=["method"])
    dl = one(run(sig)["QH-1"], "measured delay")
    assert (dl["status"], dl["basis"]) == (UNT, UNQUANTIFIED) and "the delay's method term unknown: not decided" in dl["clause"]
    sh["delay_terms"] = terms(1e-5, controls=None, controls_state="LOST_IN_CONTROL", sum_non_refinement=None,
                              missing=["controls"])
    dl = one(run(sig)["QH-1"], "measured delay")
    assert (dl["status"], dl["basis"]) == (UNT, UNQUANTIFIED) and "lost in a control" in dl["clause"]
    sh["delay_terms"] = not_assessed_terms(1e-6, 2e-6)
    dl = one(run(sig)["QH-1"], "measured delay")
    assert (dl["status"], dl["basis"]) == (PASS, REFINEMENT_ONLY) and "without a controls term" in dl["clause"]
    assert abs(dl["value"]["uncertainty"] - 3 * (1e-7 + 3e-6)) < 1e-15           # the known terms stay in
    sh["mismatch_terms"] = terms(1e-7, method=None, sum_non_refinement=None, missing=["method"])
    mm = one(run(sig)["QH-1"], "shifted shape mismatch")
    assert (mm["status"], mm["basis"]) == (UNT, UNQUANTIFIED) and "the mismatch's method term unknown" in mm["clause"]
    sh["mismatch_terms"] = not_assessed_terms(1e-9, 1e-9)
    mm = one(run(sig)["QH-1"], "shifted shape mismatch")
    assert (mm["status"], mm["basis"]) == (PASS, REFINEMENT_ONLY) and mm["value"]["uncertainty"] == 2e-9
    sh["mismatch_terms"] = terms(1e-7)
    sh["delay_terms"] = terms(1e-5)
    sh["levels"] = [5e-5, 5e-5, 5e-5]                    # every level beyond the tolerance by more than its terms
    c = run(sig)["QH-1"]
    m = one(c, "shifted shape mismatch")
    assert (m["status"], m["basis"]) == (FAIL, COMPLETE) and c["status"] == "NOT_ESTABLISHED"


@pytest.mark.parametrize("levels", [[1.1040168637976253e-05, 1.10401603694227e-05, 1.1040160253792903e-05],
                                    [2e-5, 1e-7, 1e-8]])
def test_qh1_shape_mismatch_excess_without_a_method_term_is_not_decisive(cat, levels):
    """The E0 mismatch of the stored analysis (1.104e-5 on every level, converged) and a coarse-only excess, against
    the 1e-5 tolerance without the controls term (not assessed): UNTESTED, never a FAIL on a REFINEMENT_ONLY basis
    (QH-1 used to be NOT_ESTABLISHED); with no terms recorded at all, not decided (UNQUANTIFIED)."""
    sig = make_sig()
    sig["qh_hierarchy_shifts"][0]["levels"] = levels
    c = run(sig)["QH-1"]
    m = one(c, "shifted shape mismatch")
    assert (m["status"], m["basis"]) == (UNT, REFINEMENT_ONLY) and "without a controls term" in m["clause"]
    assert c["status"] == "UNDETERMINED" and "not decisive (UNTESTED)" in c["caveats"]
    del sig["qh_hierarchy_shifts"][0]["mismatch_terms"]
    m = one(run(sig)["QH-1"], "shifted shape mismatch")
    assert (m["status"], m["basis"]) == (UNT, UNQUANTIFIED) and "terms not recorded: not decided" in m["clause"]
    sig["qh_hierarchy_shifts"][0]["levels"] = [1e-7, None, 1e-7]
    m = one(run(sig)["QH-1"], "shifted shape mismatch")
    assert (m["status"], m["basis"]) == (UNT, UNQUANTIFIED)


def test_qh1_amplitude_basis_follows_the_controls_and_the_search(cat):
    sig = make_sig()
    sig["entries"]["qh-EplM-1e+10-E0"]["pulses"]["controls"] = {"state": "NOT_ASSESSED"}
    c = one(run(sig)["QH-1"], "first-packet amplitudes")
    assert (c["status"], c["basis"]) == (PASS, REFINEMENT_ONLY)
    sig = make_sig()
    sig["entries"]["qh-EplM-1e+10-E0"]["pulses"]["search_state"] = "COMPLETED_REFINEMENT_ONLY"
    assert one(run(sig)["QH-1"], "first-packet amplitudes")["status"] == UNT
    sig = make_sig()
    sig["entries"]["qh-EplM-1e+10-E0"]["pulses"]["controls"]["sum_rel_da"] = [None]     # unknown, never zero
    assert one(run(sig)["QH-1"], "first-packet amplitudes")["status"] == UNT


def _first(sig, eid):
    return sig["entries"][eid]["pulses"]["pulses"][0]


def test_qh1_amplitude_ratio_takes_its_method_term_from_its_own_variants(cat):
    """The stored E0 case: crest amplitudes 1.0986008e-3 / 1.0986483e-3, local analytic 1.1145927e-3 / 1.1144541e-3,
    so each packet has a 1.45% method term (|analytic - crest|).  Summed per packet (as if independent) the ratio's
    uncertainty was 3 x 2.9% = 8.7% against a 0.1% tolerance: uninformative although the ratio is 1 + 4e-5.  The
    ratio's method term is its spread over the two definitions, each applied to both packets (1.7e-4); the
    numerical terms (refinement, controls) are still summed."""
    sig = make_sig()
    for eid, crest, ana in (("qh-EplM-1e+08-E0", 0.001098600796940312, 0.0011145926605115946),
                            ("qh-EplM-1e+10-E0", 0.0010986482688279382, 0.0011144541332346392)):
        p = _first(sig, eid)
        p.update(amplitude_over_A_ref=crest, amplitude_analytic_over_A_ref=ana,
                 sigma_method_amplitude_over_A_ref=abs(ana - crest))
    c = one(run(sig)["QH-1"], "qh-EplM-1e+08-E0 -> qh-EplM-1e+10-E0: |A2/A1 - 1|")
    m = abs(0.0010986482688279382 / 0.001098600796940312 - 0.0011144541332346392 / 0.0011145926605115946)
    assert c["status"] == PASS and c["value"]["ratio_method_term"] == pytest.approx(m, rel=1e-12)
    assert c["value"]["uncertainty"] < 1e-3 < 3 * 2 * 0.0145
    # definitions that disagree on the ratio: the method term is that disagreement, not decisive at 2e-3
    _first(sig, "qh-EplM-1e+10-E0")["amplitude_analytic_over_A_ref"] = 0.0011145926605115946 * 1.002
    c = one(run(sig)["QH-1"], "qh-EplM-1e+08-E0 -> qh-EplM-1e+10-E0: |A2/A1 - 1|")
    assert c["status"] == UNT and c["value"]["ratio_method_term"] > 1.9e-3
    # an unknown analytic amplitude: the method term is unknown, never zero
    del _first(sig, "qh-EplM-1e+10-E0")["amplitude_analytic_over_A_ref"]
    c = one(run(sig)["QH-1"], "qh-EplM-1e+08-E0 -> qh-EplM-1e+10-E0: |A2/A1 - 1|")
    assert (c["status"], c["basis"]) == (UNT, UNQUANTIFIED) and c["value"]["uncertainty"] is None


def test_qh1_hierarchy_numbers_come_from_the_controls(cat):
    sig = make_sig()
    c = run(sig, {"controls": controls_file(sig)})["QH-1"]
    assert "up to 0.72 M" in c["caveats"] and "0.09 in ln(E_Pl M)" in c["caveats"] and "9.4%" in c["caveats"]
    assert any(i.get("kind") == "derived" for i in c["inputs"])
    assert "no current control" in run(sig)["QH-1"]["caveats"]


def test_qh2_reports_the_computed_class(cat):
    sig = make_sig()
    q = sig["entries"]["qh-EplM-1e+08-E0"]
    q["class"].update(label="INCONCLUSIVE", reason="UNDETERMINED: WEAK_DELAYED_CORRECTION neither passes nor fails")
    q["class"]["tables"]["WEAK_DELAYED_CORRECTION"] = weak_table("NOT_RUN")
    c = run(sig)["QH-2"]
    assert one(c, "QH E_Pl M=1e8: computed class")["status"] == UNT and c["status"] == "UNDETERMINED"
    assert "QH E_Pl M=1e8: INCONCLUSIVE" in c["statement"] and "holds for 1 of 2" in c["statement"]
    assert "recurrence" not in c["title"]
    q["class"]["tables"]["WEAK_DELAYED_CORRECTION"] = weak_table(FAIL)
    assert run(sig)["QH-2"]["status"] == "NOT_ESTABLISHED"


def test_qh2_weak_class_on_a_leakage_limited_search(cat):
    sig = make_sig()
    q = sig["entries"]["qh-EplM-1e+08-E0"]
    # an unrecorded number of rejected maxima leaves the class's packet bound open (never zero), whatever the
    # descriptive effective threshold says
    q["pulses"].update(sensitivity_state="LEAKAGE_LIMITED", effective_threshold_over_stated_max=[2.0, 3.0, 4.0])
    c = run(sig)["QH-2"]
    cc = one(c, "QH E_Pl M=1e8: computed class")
    assert (cc["status"], cc["basis"]) == (UNT, UNQUANTIFIED) and c["status"] == "UNDETERMINED"
    assert "holds for 1 of 2" in c["statement"] and "packet bound open" in cc["clause"]
    # a recorded number: the class (whose bound counts each rejected maximum as a possible packet) is reported,
    # with the rejected maxima stated
    q["pulses"].update(n_rejected_hilbert_leakage=[0, 1, 0], rejected_maxima=[[], [400.0], []])
    cc = one(run(sig)["QH-2"], "QH E_Pl M=1e8: computed class")
    assert cc["status"] == PASS and "per level [0, 1, 0], counted as possible packets" in cc["clause"]
    assert "x the floor threshold" not in cc["clause"]


def test_qh2_second_packet_forward_prediction(cat):
    sig = make_sig()
    q = sig["entries"]["qh-EplM-1e+08-E0"]
    q["pulses"] = pulses(2)
    q["qh_loop"]["forward_prediction"] = {"status": FAIL, "basis": REFINEMENT_ONLY, "max_mismatch_levels": [0.2] * 3,
                                          "max_mismatch_method": 0.001}
    c = run(sig)["QH-2"]           # the producer's FAIL without the controls term is 'not shown', not a failure
    assert c["status"] == "UNDETERMINED" and "recurrence" in c["title"]
    q["qh_loop"]["forward_prediction"] = None
    assert one(run(sig)["QH-2"], "forward prediction")["status"] == UNT
    q["pulses"] = pulses(2, search="COMPLETED_REFINEMENT_ONLY", floor=REFINEMENT_ONLY)
    c = run(sig)["QH-2"]
    assert one(c, "second packet found against a complete floor")["status"] == UNT and "recurrence" not in c["title"]


@pytest.mark.parametrize("levels,c_mm,basis,stored,clause,status,m", [(*r, 0.001)[:7] for r in [
    ([0.2] * 3, None, REFINEMENT_ONLY, FAIL, UNT, "UNDETERMINED"),            # no controls term: not decisive
    ([0.06] * 3, None, REFINEMENT_ONLY, FAIL, UNT, "UNDETERMINED"),
    ([0.03] * 3, None, REFINEMENT_ONLY, PASS, PASS, "INTERNAL_CONSISTENCY_REFINEMENT_ONLY"),
    ([0.049] * 3, 0.002, COMPLETE, FAIL, UNT, "UNDETERMINED"),               # |x| - u < tol < |x| + u
    ([0.06] * 3, 0.002, COMPLETE, FAIL, FAIL, "NOT_ESTABLISHED"),
    ([0.06, 0.01, 0.01], 0.002, COMPLETE, FAIL, UNT, "UNDETERMINED"),        # coarse level only
    ([0.03] * 3, 0.002, COMPLETE, PASS, PASS, "INTERNAL_CONSISTENCY"),
    ([0.03] * 3, 0.002, None, PASS, PASS, "UNDETERMINED"),                   # a missing basis is never COMPLETE
    ([0.06] * 3, 0.002, COMPLETE, PASS, UNT, "UNDETERMINED"),                # stored status disagrees with its levels
    ([0.03, None, 0.03], 0.002, COMPLETE, PASS, UNT, "UNDETERMINED"),        # a level not computed
    # re-audit QH2-E0-FP-CUT: the comparison-window edge term (0.001 above; 'm=' overrides it) is part of u
    ([0.0475] * 3, 0.001, COMPLETE, "NOT_DECISIVE", UNT, "UNDETERMINED", 0.002),    # passes only without it
    ([0.001] * 3, 0.0, COMPLETE, PASS, UNT, "UNDETERMINED", None),           # edge term not recorded: decides nothing
    ([0.001] * 3, 0.0, COMPLETE, PASS, UNT, "UNDETERMINED", float("nan")),
    ([0.001] * 3, float("nan"), COMPLETE, PASS, UNT, "UNDETERMINED")]])      # a control term that failed
def test_qh2_forward_prediction_is_decided_from_its_numbers(cat, levels, c_mm, basis, stored, clause, status, m):
    """signatures._qh_forward's FAIL means 'not shown within the tolerance' (max mismatch + control term + edge term
    above it): the clause is decided from the mismatch levels with their control sensitivity and comparison-window
    edge term, never from the stored FAIL; an unknown edge term or a failed control term decides nothing."""
    sig = make_sig()
    q = sig["entries"]["qh-EplM-1e+08-E0"]
    q["pulses"] = pulses(2)
    q["qh_loop"]["forward_prediction"] = {"status": stored, "basis": basis, "max_mismatch_levels": levels,
                                          "max_mismatch_controls": c_mm, "max_mismatch_method": m}
    c = run(sig)["QH-2"]
    assert one(c, "forward prediction of the second packet")["status"] == clause and c["status"] == status


def test_neg1_mirrors_the_packet_evidence(cat):
    def neg(mut):
        sig = make_sig()
        mut(sig["entries"]["wh-r0_over_M-2.005-E0"])
        return one(run(sig)["NEG-1"], "WH r0/M=2.005: no clean echo train")

    def conflict(s):
        s["pulses"] = pulses(3, pulse_like=True, spacing_scatter=0.05)
        s["class"]["tables"]["CLEAN_ECHO_TRAIN"] = clean_table(n_status=PASS, loop=FAIL)
    c = neg(conflict)
    assert c["status"] == UNT and "CONFLICTING" in c["value"]

    def clean(s):
        s["pulses"] = pulses(3, pulse_like=True, spacing_scatter=0.05)
        s["class"]["tables"]["CLEAN_ECHO_TRAIN"] = clean_table(n_status=PASS, loop=PASS)
    assert neg(clean)["status"] == FAIL
    assert neg(lambda s: s.update(pulses=pulses(3, spacing_scatter=0.6)))["status"] == PASS
    assert neg(lambda s: s.update(pulses=pulses(3, pulse_like=False)))["status"] == PASS
    assert neg(lambda s: s.update(pulses=pulses(3, search="COMPLETED_REFINEMENT_ONLY", floor=REFINEMENT_ONLY,
                                                spacing_scatter=0.6)))["status"] == UNT
    assert neg(lambda s: s.update(pulses=pulses(1, search="FLOOR_UNKNOWN", floor=UNQUANTIFIED)))["status"] == UNT
    # leakage-limited searches (a crest maximum rejected by the support test): an unrecorded number of rejected
    # maxima leaves the count bound open; a recorded one is counted as possible packets
    lim = neg(lambda s: s.update(pulses=pulses(1, sensitivity_state="LEAKAGE_LIMITED",
                                               effective_threshold_over_stated_max=[3.0, 4.0, 5.0])))
    assert lim["status"] == UNT
    leaky = dict(sensitivity_state="LEAKAGE_LIMITED", n_rejected_hilbert_leakage=[0, 1, 0],
                 rejected_maxima=[[], [400.0], []])
    lim = neg(lambda s: s.update(pulses=pulses(1, **leaky)))
    assert lim["status"] == PASS and "per level [0, 1, 0]) counted as possible packets" in lim["value"]
    lim = neg(lambda s: s.update(pulses=pulses(1, **{**leaky, "n_rejected_hilbert_leakage": [0, 2, 0]})))
    assert lim["status"] == UNT                       # 1 accepted + 2 possible packets: no bound below 3
    lim = neg(lambda s: s.update(pulses=pulses(3, spacing_scatter=0.6, **leaky)))
    assert lim["status"] == UNT and "may be packets that change the spacing" in lim["value"]
    lim = neg(lambda s: s.update(pulses=pulses(3, pulse_like=False, **leaky)))
    assert lim["status"] == PASS and "counted as possible packets" in lim["value"]


def test_neg1_text_is_generated_from_the_entries(cat):
    sig = make_sig()
    sig["entries"]["qh-EplM-1e+10-E0"]["pulses"] = pulses(2)
    c = run(sig)["NEG-1"]
    assert "QH 1, 2 (search to 505 M)" in c["statement"] and "7 entries: at most 2 separated packets" in c["statement"]


def test_no_claim_says_absent(cat, repo):
    sig = make_sig()
    for tg in ({"controls": controls_file(sig), "unlisted": unlisted_file(), "qh_long": qh_long_file(repo)}, {}):
        for x in run(sig, tg).values():
            text = " ".join([x["statement"], x["caveats"]] + [c["clause"] for c in x["clauses"]])
            assert "absent" not in text.replace("not 'absent'", ""), x["id"]


@pytest.mark.parametrize("status,found,expect,found_state", [
    ("NO_SIGNAL", None, None, None), ("FLOOR_UNKNOWN", None, None, None), ("NOT_MODE_DOMINATED", BH, None, None),
    ("OK", None, False, None), ("OK", BH, True, None), ("OK", None, None, "UNDECIDED"), ("OK", None, None, "")])
def test_entry_summary_never_reads_a_failed_search_as_not_found(status, found, expect, found_state):
    """A total-signal extraction that did not run (NO_SIGNAL, FLOOR_UNKNOWN) used to give 'BH mode found in the ECO
    total: False' while BHQ-1 reads the same input as UNTESTED; only an OK extraction says found or not, and 'not
    found' (False) only on a reading that found none (an undecided or unrecorded reading is None)."""
    s = bs_entry()
    b = bh_ringing(found=found, found_state=found_state or None)
    if found_state == "":
        del b["eco_total"]["found_state"]
    b["eco_total"].update(status=status, floor_state=COMPLETE if status == "OK" else UNQUANTIFIED)
    s["ringing"]["bh_ringing"] = b
    row = atlas.entry_summary(s)
    assert row["bh_mode_in_eco_total_found"] is expect and row["bh_mode_in_eco_total_status"] == status
    json.dumps(row, allow_nan=False)


def test_entry_summary_component_lists_need_an_extraction_against_a_quantified_floor():
    s = wh_entry("wh-r0_over_M-2.02-E0", 2.02)
    row = atlas.entry_summary(s)
    assert row["unlisted_stable_components"] == [list(UNL)] and row["tail_approximants"] == []
    for st, fl in (("NO_SIGNAL", COMPLETE), ("FLOOR_UNKNOWN", UNQUANTIFIED), ("OK", UNQUANTIFIED)):
        s["ringing"].update(status=st, floor_state=fl, stable_components=[])
        row = atlas.entry_summary(s)
        assert row["unlisted_stable_components"] is None and row["tail_approximants"] is None, st
        assert (row["ringing_status"], row["ringing_floor_state"]) == (st, fl)
    s["ringing"].update(status="NOT_MODE_DOMINATED", floor_state=REFINEMENT_ONLY)     # completed, nothing stable
    assert atlas.entry_summary(s)["unlisted_stable_components"] == []
    q = qh_entry("qh-EplM-1e+08-E0", 1e8)
    q["ringing"] = {"status": "NOT_APPLIED", "stable_components": []}       # QH: no mode spectrum is computed
    row = atlas.entry_summary(q)
    assert row["unlisted_stable_components"] is None and row["bh_mode_in_eco_total_found"] is None


def test_entry_summary_publishes_the_gated_resolution():
    """re-audit I2-F5: the atlas row and CSV published the ungated 'resolved' (True on a REFINEMENT_ONLY floor, where a
    missing term could only raise the floor); the row now publishes resolved_gated, the ungated value beside it."""
    s = wh_entry("wh-r0_over_M-2.02-E0", 2.02)
    for w in ("L", "PR"):
        s.setdefault("windows", {})[w] = {"state": REFINEMENT_ONLY, "snr_num": 40.0, "resolved": True,
                                          "resolved_gated": None}
    row = atlas.entry_summary(s)
    assert (row["resolved_L"], row["resolved_L_before_gate"]) == (None, True)
    assert (row["resolved_PR"], row["resolved_PR_before_gate"], row["floor_state_PR"]) == (None, True,
                                                                                          REFINEMENT_ONLY)
    s["windows"]["PR"] = {"state": REFINEMENT_ONLY, "snr_num": 0.5, "resolved": False, "resolved_gated": False}
    assert atlas.entry_summary(s)["resolved_PR"] is False                    # a negative reading stands
    s["windows"]["PR"] = {"state": COMPLETE, "snr_num": 40.0, "resolved": True, "resolved_gated": True}
    assert atlas.entry_summary(s)["resolved_PR"] is True


# ------------------------------------------------------------------------------------------------ targeted claims
def test_ctl1_happy_path_is_refinement_only(cat):
    sig = make_sig()
    c = run(sig, {"controls": controls_file(sig)})["CTL-1"]
    assert c["status"] == "ESTABLISHED_REFINEMENT_ONLY" and c["targeted_addition"] is True
    assert "subtracted Schwarzschild mode" in c["statement"] and "B0 points only" in c["statement"]
    assert "residual amplitudes change" not in c["statement"]


@pytest.mark.parametrize("state,comparison,floor,assessed,expect", [
    ("MOVED", "UNQUANTIFIED", REFINEMENT_ONLY, False, UNT),      # found and compared without the controls term
    ("MOVED", "CHANGED", REFINEMENT_ONLY, True, UNT),            # found against a floor without the controls term
    ("MOVED", "CHANGED", None, True, UNT),                       # control floor not recorded
    ("MOVED", "UNQUANTIFIED", COMPLETE, False, UNT),
    ("MOVED", "UNCHANGED", COMPLETE, True, UNT),                 # moved, but agrees within its uncertainty
    ("MOVED", "LEVEL_DEPENDENT", COMPLETE, True, UNT),           # compared on the levels: changes with resolution
    ("LEVEL_DEPENDENT", None, COMPLETE, True, UNT),
    ("MOVED", "CHANGED", COMPLETE, True, FAIL),
    ("CHANGED", None, REFINEMENT_ONLY, True, UNT),
    ("CHANGED", None, COMPLETE, True, FAIL)])
def test_ctl1_changed_or_moved_pole_decides_only_on_a_complete_control_floor(cat, state, comparison, floor, assessed,
                                                                            expect):
    """A changed or moved pole rests on a component found in the control record (controls NOT_ASSESSED, floor
    REFINEMENT_ONLY): it used to fail on that floor; it fails only with every term known and a COMPLETE floor."""
    sig = make_sig()
    ctl = controls_file(sig)
    row = ctl["rows"]["GS@S3"]
    row["control_floor_L"] = {"state": floor}
    row["poles"][0] = pole_row(GS_POLES[0.44][0], state, comparison_state=comparison, relative_re_shift=0.03,
                               controls_basis=["ASSESSED", "ASSESSED" if assessed else "NOT_ASSESSED"])
    c = run(sig, {"controls": ctl})["CTL-1"]
    cc = one(c, "GS@S3: object pole")
    assert cc["status"] == expect
    assert c["status"] == ("NOT_ESTABLISHED" if expect == FAIL else "UNDETERMINED")
    assert ("not decisive" in cc["clause"]) is (expect == UNT)
    assert ("changes with resolution" in cc["clause"]) is ("LEVEL_DEPENDENT" in (state, comparison))


@pytest.mark.parametrize("state,floor,usable,control_floor,expect", [
    ("NEW_ABOVE_E0_LIMIT", COMPLETE, True, COMPLETE, FAIL),
    ("NEW_ABOVE_E0_LIMIT", COMPLETE, True, REFINEMENT_ONLY, UNT),   # found in the control without the controls term
    ("NEW_ABOVE_E0_LIMIT", COMPLETE, True, None, UNT),              # control floor not recorded
    ("NEW_ABOVE_E0_LIMIT", REFINEMENT_ONLY, False, COMPLETE, UNT),
    ("NEW_ABOVE_E0_LIMIT", REFINEMENT_ONLY, True, COMPLETE, UNT),   # a usable flag never overrides the floor
    ("NEW_ABOVE_E0_LIMIT", COMPLETE, False, COMPLETE, UNT),
    # a new control component whose whole expected E0 amplitude range lies below E0's bracketed threshold is an
    # unobserved component of E0, not a changed pole: it satisfies "no new pole that E0 would have recovered" (it
    # used to be UNTESTED although its own text said "not a changed pole"); on the weaker of the two floors
    ("NEW_BELOW_E0_LIMIT", COMPLETE, True, COMPLETE, PASS), ("NEW_BELOW_E0_LIMIT", COMPLETE, True, REFINEMENT_ONLY, PASS),
    ("NEW_BELOW_E0_LIMIT", COMPLETE, False, COMPLETE, UNT), ("NEW_BELOW_E0_LIMIT", COMPLETE, True, None, UNT),
    ("NEW_UNCALIBRATED", None, False, COMPLETE, UNT),
    # re-audit ITEM1-F1: a stored limit state is re-checked against the row's own bracket and expected range; an
    # expected range inside (A_none, A_thr) (recovered at some phases only, or untested) decides nothing
    ("NEW_BELOW_E0_LIMIT:inside", COMPLETE, True, COMPLETE, UNT), ("NEW_ABOVE_E0_LIMIT:inside", COMPLETE, True, COMPLETE, UNT),
    ("NEW_BELOW_E0_LIMIT:no_none", COMPLETE, True, COMPLETE, UNT)])
def test_ctl1_one_clause_per_new_object_pole(cat, state, floor, usable, control_floor, expect):
    sig = make_sig()
    ctl = controls_file(sig)
    state, _, case = state.partition(":")
    rng = {"NEW_ABOVE_E0_LIMIT": [2e-2, 3e-2], "NEW_BELOW_E0_LIMIT": [2e-4, 5e-4]}.get(state)
    if case == "inside":
        rng = [2e-3, 5e-3]                  # between A_none 1e-3 and A_thr 1e-2
    rec = {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-2, "A_first_failed_over_A_ref": 10 ** -2.5,
           "A_none_over_A_ref": None if case == "no_none" else 1e-3, "floor_state": floor}
    ctl["rows"]["WH@S5"]["control_floor_L"] = {"state": control_floor}
    ctl["rows"]["WH@S5"]["new_in_control"] = [
        {"control": [0.30, -0.005], "category": "object_pole", "amplitude": 0.2, "state": state,
         "e0_recovery": rec, "expected_e0_amplitude_range": rng, "limit_usable": usable},
        {"control": [0.01, -0.001], "category": "tail_approximant", "amplitude": 0.1, "state": "NEW"}]
    c = run(sig, {"controls": ctl})["CTL-1"]
    cc = one(c, "WH@S5: no new object pole")
    assert cc["status"] == expect
    if expect == PASS:
        assert cc["basis"] == (COMPLETE if control_floor == COMPLETE else REFINEMENT_ONLY)
        assert "unobserved in E0, not a changed pole" in cc["clause"]
    assert "WH@S5 0.3000-0.0050i" in c["statement"]
    if case:
        assert "not shown by the row's own bracket and expected range" in cc["clause"]
    if state == "NEW_ABOVE_E0_LIMIT" and floor == COMPLETE and usable and control_floor != COMPLETE:
        assert "found in the control against a floor without the controls term" in cc["clause"]
        assert c["status"] == "UNDETERMINED"


def test_ctl1_inconclusive_class_and_missing_b0_are_untested(cat):
    sig = make_sig()
    ctl = controls_file(sig)
    sig["entries"]["gs-compactness-0.44-E0"]["class"]["label"] = "INCONCLUSIVE"
    for tag in EXPERIMENTS:
        ctl["rows"][f"GS@{tag}"].update(class_e0="INCONCLUSIVE", class_control="INCONCLUSIVE")
    c = run(sig, {"controls": ctl})["CTL-1"]
    assert one(c, "GS@S3: class unchanged")["status"] == UNT and c["status"] == "UNDETERMINED"
    sig = make_sig()
    ctl = controls_file(sig)
    del sig["entries"][B0["WH"]]
    c = run(sig, {"controls": ctl})["CTL-1"]
    assert one(c, "WH@S3: B0 entry")["status"] == UNT and c["status"] == "UNDETERMINED"


def test_ctl1_class_change_and_a_class_of_another_e0_run(cat):
    sig = make_sig()
    ctl = controls_file(sig)
    ctl["rows"]["WH@O120"]["class_control"] = "WEAK_DELAYED_CORRECTION"
    assert one(run(sig, {"controls": ctl})["CTL-1"], "WH@O120: class unchanged")["status"] == FAIL
    ctl = controls_file(sig)
    ctl["rows"]["WH@O120"]["class_e0"] = "WEAK_DELAYED_CORRECTION"
    c = one(run(sig, {"controls": ctl})["CTL-1"], "WH@O120: class unchanged")
    assert c["status"] == UNT and "not the current one" in c["clause"]


def test_ctl1_bs_deficit_and_components(cat):
    sig = make_sig()
    ctl = controls_file(sig)
    ctl["rows"]["BS@O120"]["bs"] = {"f_0": [0.9, 0.3], "deficit_state": ["CONFIRMED", "CLEARED"]}
    assert run(sig, {"controls": ctl})["CTL-1"]["status"] == "NOT_ESTABLISHED"
    ctl = controls_file(sig)
    ctl["rows"]["BS@O120"]["bs"] = {"f_0": [0.9, None], "deficit_state": ["CONFIRMED", "NOT_RUN"]}
    assert one(run(sig, {"controls": ctl})["CTL-1"], "BS@O120: late residual")["status"] == UNT
    ctl = controls_file(sig)
    ctl["rows"]["BS@S3"]["new_in_control"] = [{"control": [0.6, -0.02], "category": "other_component", "state": "NEW"}]
    assert one(run(sig, {"controls": ctl})["CTL-1"], "BS@S3: the only oscillatory")["status"] == UNT
    ctl = controls_file(sig)
    ctl["rows"]["BS@S3"]["poles"][0]["control"] = None
    ctl["rows"]["BS@S3"]["poles"][0]["state"] = "NOT_SEEN"
    assert one(run(sig, {"controls": ctl})["CTL-1"], "BS@S3: the only oscillatory")["status"] == UNT


@pytest.mark.parametrize("f0,states,expect,status", [
    ([0.93, 0.52], ["CONFIRMED", "RAISED"], UNT, "UNDETERMINED"),        # f_0 >= 0.5, but not beyond 3 sigma: no PASS
    ([0.93, 0.48], ["CONFIRMED", "RAISED"], UNT, "UNDETERMINED"),        # f_0 < 0.5, but not beyond 3 sigma: no FAIL
    ([0.93, 0.99], ["CONFIRMED", "NOT_RUN"], UNT, "UNDETERMINED"),       # the control's REFINEMENT_ONLY floor
    ([0.93, 0.99], ["CONFIRMED", "NOT_RAISED"], FAIL, "NOT_ESTABLISHED"),  # no resolved deficit: no BH removal
    ([0.93, 0.2], ["CONFIRMED", "CLEARED"], FAIL, "NOT_ESTABLISHED"),
    ([0.3, 0.93], ["CLEARED", "CONFIRMED"], FAIL, "NOT_ESTABLISHED"),
    ([0.93, 0.91], ["CONFIRMED", "CONFIRMED"], PASS, "ESTABLISHED_REFINEMENT_ONLY"),
    ([0.93, 0.3], ["CONFIRMED", "CONFIRMED"], UNT, "UNDETERMINED"),      # stored f_0 contradicts the stored state
    ([0.93, 0.91], ["CONFIRMED"], UNT, "UNDETERMINED"), ([0.93, 0.91], None, UNT, "UNDETERMINED")])
def test_ctl1_bs_deficit_is_read_from_the_graded_state(cat, f0, states, expect, status):
    """The BS deficit clause used to compare the raw f_0 values with 0.5 (their uncertainty taken as zero), passing a
    deficit warnings_.bh_deficit refused to confirm and failing one it left RAISED: it now reads the graded state."""
    sig = make_sig()
    ctl = controls_file(sig)
    ctl["rows"]["BS@S3"]["bs"] = {"f_0": f0, "deficit_state": states}
    c = run(sig, {"controls": ctl})["CTL-1"]
    cc = one(c, "BS@S3: late residual")
    assert cc["status"] == expect and c["status"] == status
    if expect == UNT and states and len(states) == 2:
        assert f"control {states[1]}" in cc["clause"]
    assert "BH_DEFICIT_L CONFIRMED in E0 and control" in c["statement"]


@pytest.mark.parametrize("state,floor,usable,expect", [
    ("NOT_SEEN_UNCALIBRATED", COMPLETE, False, UNT), ("NOT_SEEN_ABOVE_LIMIT", REFINEMENT_ONLY, False, UNT),
    ("NOT_SEEN_ABOVE_LIMIT", COMPLETE, True, FAIL), ("NOT_SEEN_ABOVE_LIMIT", REFINEMENT_ONLY, True, UNT),
    ("NOT_SEEN_ABOVE_LIMIT", COMPLETE, False, UNT),
    # its whole expected control amplitude range below a bracketed threshold (on a REFINEMENT_ONLY floor the threshold
    # can only be too low): an unobserved component, not a changed pole, so the statement "not recovered only below
    # the control's sensitivity" passes on that floor (it used to be UNTESTED)
    ("NOT_SEEN_BELOW_LIMIT", REFINEMENT_ONLY, True, PASS), ("NOT_SEEN_BELOW_LIMIT", COMPLETE, True, PASS),
    ("NOT_SEEN_BELOW_LIMIT", REFINEMENT_ONLY, False, UNT), ("NOT_SEEN_BELOW_LIMIT", None, True, UNT),
    # re-audit ITEM1-F1: the stored state re-checked against the bracket: an expected range inside (A_none, A_thr)
    ("NOT_SEEN_BELOW_LIMIT:inside", COMPLETE, True, UNT), ("NOT_SEEN_ABOVE_LIMIT:inside", COMPLETE, True, UNT)])
def test_ctl1_unseen_object_pole_is_not_a_changed_pole(cat, state, floor, usable, expect):
    sig = make_sig()
    ctl = controls_file(sig)
    state, _, case = state.partition(":")
    rng = {"NOT_SEEN_ABOVE_LIMIT": [2e-2, 3e-2], "NOT_SEEN_BELOW_LIMIT": [2e-4, 5e-4]}.get(state)
    if case == "inside":
        rng = [2e-3, 5e-3]
    ctl["rows"]["GS@S5"]["control_floor_L"] = {"state": REFINEMENT_ONLY}
    ctl["rows"]["GS@S5"]["poles"][0] = pole_row(GS_POLES[0.44][0], state, control=None, limit_usable=usable,
                                                control_recovery={"state": "CALIBRATED", "floor_state": floor,
                                                                  "threshold_bracketed": True,
                                                                  "A_thr_over_A_ref": 1e-2, "A_none_over_A_ref": 1e-3},
                                                expected_control_amplitude_range=rng)
    c = run(sig, {"controls": ctl})["CTL-1"]
    cc = one(c, "GS@S5: E0 object pole")
    assert cc["status"] == expect
    assert "unchanged within" not in cc["clause"]                        # an unobserved pole is never "unchanged"
    if expect == PASS:
        assert cc["basis"] == REFINEMENT_ONLY and "not a changed pole" in cc["clause"]
    assert "not recovered in a control: 1" in c["statement"]


@pytest.mark.parametrize("mut", [
    lambda p: p["known_terms"].update(state="BEYOND"),
    lambda p: p["ladders"]["control"]["im"].update(state="NON_ASYMPTOTIC"),
    lambda p: p.update(controls_basis=["ASSESSED", "LOST_IN_CONTROL"]),
    lambda p: p.pop("ladders")])
def test_ctl1_unquantified_row_passes_only_within_its_known_terms(cat, mut):
    sig = make_sig()
    ctl = controls_file(sig)
    p = ctl["rows"]["GS@O120"]["poles"][0]
    ok = atlas._ctl_pole_clause("x", p, REFINEMENT_ONLY)
    assert (ok["status"], ok["basis"]) == (PASS, REFINEMENT_ONLY)
    assert atlas._ctl_pole_clause("x", p)["basis"] == UNQUANTIFIED       # a floor not given is never complete
    mut(p)
    c = one(run(sig, {"controls": ctl})["CTL-1"], "GS@O120: object pole")
    assert (c["status"], c["basis"]) == (UNT, UNQUANTIFIED)


def test_ctl1_flipped_window_on_incomplete_floor_is_untested(cat):
    sig = make_sig()
    ctl = controls_file(sig)
    ctl["rows"]["QH@S3"]["flips_on_incomplete_floor"] = ["window P resolved"]
    assert one(run(sig, {"controls": ctl})["CTL-1"], "QH@S3: no resolved flag")["status"] == UNT


@pytest.mark.parametrize("state,basis,clause,status", [
    ("CONFIRMED_POLE", COMPLETE, PASS, "INTERNAL_CONSISTENCY"),
    ("CONFIRMED_POLE", REFINEMENT_ONLY, PASS, "INTERNAL_CONSISTENCY_REFINEMENT_ONLY"),
    ("CONFIRMED_POLE", None, PASS, "UNDETERMINED"),
    ("ROOT_NEARBY_TENSION", COMPLETE, FAIL, "NOT_ESTABLISHED"),
    ("ROOT_NEARBY_TENSION", REFINEMENT_ONLY, UNT, "UNDETERMINED"),   # a tension within incomplete terms
    ("ROOT_NEARBY_TENSION", None, UNT, "UNDETERMINED"),
    ("NOT_CONFIRMED", None, UNT, "UNDETERMINED"),
    ("ROOT_FOUND_COMPARISON_UNQUANTIFIED", None, UNT, "UNDETERMINED"),
    ("AMBIGUOUS_FAMILY", None, UNT, "UNDETERMINED"), (None, None, UNT, "UNDETERMINED")])
def test_unl1_root_check_mapping(cat, state, basis, clause, status):
    sig = make_sig()
    c = run(sig, {"unlisted": unlisted_file(state=state, basis=basis)})["UNL-1"]
    assert one(c, "a root of the library's pole condition")["status"] == clause and c["status"] == status
    assert any(i.get("kind") == "library_code" for i in c["inputs"])


def test_unl1_rows_are_decided_by_the_current_analysis(cat):
    sig = make_sig()
    c = run(sig, {"unlisted": unlisted_file(supports_claims=False)})["UNL-1"]
    assert one(c, "supports_claims agrees")["status"] == UNT and c["status"] == "UNDETERMINED"
    assert one(c, "a root of the library's pole condition")["status"] == PASS     # used: the entry is accepted now
    sig["entries"]["wh-r0_over_M-2.02-E0"]["usable_for_claims"] = False
    for flag in (True, False):         # the current analysis decides, whatever the row says
        c = run(sig, {"unlisted": unlisted_file(supports_claims=flag, state="ROOT_NEARBY_TENSION")})["UNL-1"]
        assert c["status"] == "UNDETERMINED" and not clauses(c, "a root of the library's pole condition")
        assert not clauses(c, "every cited E0 entry is accepted")
        assert all(i.get("entry_id") != "wh-r0_over_M-2.02-E0" for i in c["inputs"])


def test_qh3_per_packet_clauses_and_descriptive_identity(cat, repo):
    sig = make_sig()
    c = run(sig, {"qh_long": qh_long_file(repo)})["QH-3"]
    assert c["status"] == "INTERNAL_CONSISTENCY_REFINEMENT_ONLY"       # 3 packets: five are not required
    assert len(clauses(c, "supported: peak")) == 3 and len(clauses(c, "forward prediction")) == 2
    assert "x_R = 300" in c["statement"] and "construction identity, not as a prediction" in c["statement"]
    assert "aliasing_demonstration (descriptive)" in c["numbers"]
    kinds = {i.get("kind") for i in c["inputs"]}
    assert {"raw_run", "derived", "library_entry"} <= kinds


def test_qh3_forward_prediction_states(cat, repo):
    """qhlong's FAIL is 'max mismatch above 0.05' on the levels alone (no construction-control term): it used to make
    QH-3 NOT_ESTABLISHED; on that REFINEMENT_ONLY basis it is not decisive."""
    sig = make_sig()
    c = run(sig, {"qh_long": qh_long_file(repo, fwd=["PASS", "PASS", "FAIL"])})["QH-3"]
    p3 = one(c, "packet 3: forward prediction")
    assert (p3["status"], p3["basis"]) == (UNT, REFINEMENT_ONLY) and "not decisive" in p3["clause"]
    assert c["status"] == "UNDETERMINED"
    p2 = one(c, "packet 2: forward prediction")
    assert (p2["status"], p2["basis"]) == (PASS, REFINEMENT_ONLY)
    c = run(sig, {"qh_long": qh_long_file(repo, fwd=["PASS", None, "PASS"])})["QH-3"]
    assert one(c, "packet 2: forward prediction")["status"] == UNT and c["status"] == "UNDETERMINED"
    for st in ("NOT_RUN", "PASS"):         # a level not computed; a stored PASS its own levels contradict
        lng = qh_long_file(repo)
        lng["packets"][1]["forward_prediction"].update(status=st, max_mismatch_levels=[0.03, None, 0.03] if st ==
                                                       "NOT_RUN" else [0.08] * 3)
        c = run(sig, {"qh_long": lng})["QH-3"]
        assert one(c, "packet 2: forward prediction")["status"] == UNT and c["status"] == "UNDETERMINED"


@pytest.mark.parametrize("levels, u, basis, stored, want_status, want_basis, m", [(*r, 0.001)[:7] for r in [
    ([0.03] * 3, 0.005, COMPLETE, "PASS", PASS, COMPLETE),                 # every level + sensitivity within
    ([0.049] * 3, 0.002, COMPLETE, "NOT_DECISIVE", UNT, COMPLETE),         # within the sensitivity of the tolerance
    ([0.06] * 3, 0.002, COMPLETE, "FAIL", FAIL, COMPLETE),                 # every level beyond by more than it
    ([0.06, 0.01, 0.01], 0.002, COMPLETE, "NOT_DECISIVE", UNT, COMPLETE),  # one level alone: a refinement effect
    ([0.03] * 3, None, REFINEMENT_ONLY, "PASS", PASS, REFINEMENT_ONLY),    # sensitivity not computed
    ([0.06] * 3, None, REFINEMENT_ONLY, "NOT_DECISIVE", UNT, REFINEMENT_ONLY),
    ([0.03] * 3, 0.005, None, "PASS", PASS, UNQUANTIFIED),                 # a sensitivity without a basis label
    ([0.03] * 3, 0.005, COMPLETE, "FAIL", UNT, UNQUANTIFIED),              # a stored status its numbers contradict
    # re-audit QH3-FP-WINDOW-EDGE: the comparison-window edge term (0.001 unless given) is part of u
    ([0.045] * 3, 0.002, COMPLETE, "NOT_DECISIVE", UNT, COMPLETE, 0.004),  # within the tolerance only without it
    ([0.0495] * 3, None, REFINEMENT_ONLY, "NOT_DECISIVE", UNT, REFINEMENT_ONLY),
    ([0.001] * 3, 0.0, COMPLETE, "PASS", UNT, UNQUANTIFIED, None),         # not recorded: decides nothing
    ([0.001] * 3, 0.0, COMPLETE, "PASS", UNT, UNQUANTIFIED, float("inf")),
]])
def test_qh3_forward_prediction_is_decided_with_its_control_sensitivity(cat, repo, levels, u, basis, stored,
                                                                         want_status, want_basis, m):
    """qhlong records the mismatch's sensitivity to the construction controls, start variants, independent solver
    and interpolation (max_mismatch_controls) and its comparison-window edge term (max_mismatch_method) with a basis
    label: QH-3 decides the forward prediction from the levels and both terms as QH-2 does (FAIL only on a COMPLETE
    basis with every level beyond by more than them; an unknown edge term decides nothing)."""
    lng = qh_long_file(repo)
    fp = {"status": stored, "max_mismatch_levels": levels, "max_mismatch_controls": u, "max_mismatch_method": m}
    if basis is not None:
        fp["basis"] = basis
    lng["packets"][1]["forward_prediction"] = fp
    c = run(make_sig(), {"qh_long": lng})["QH-3"]
    p2 = one(c, "packet 2: forward prediction")
    assert (p2["status"], p2["basis"]) == (want_status, want_basis), p2["clause"]
    if want_status == FAIL:
        assert c["status"] == "NOT_ESTABLISHED"
    elif want_status == UNT:
        assert c["status"] == "UNDETERMINED"


def test_fp_terms_and_sentences():
    """atlas._fp_terms reads u = control sensitivity + edge term (the edge term alone, REFINEMENT_ONLY at best, where the
    sensitivity was not computed); an unknown edge term or a failed control term gives no u and a reason; the
    statements say 'predicts' only for clauses that passed."""
    u, b, why = atlas._fp_terms({"max_mismatch_controls": 0.002, "max_mismatch_method": 0.001, "basis": COMPLETE})
    assert (round(u, 12), b, why) == (0.003, COMPLETE, None)
    assert atlas._fp_terms({"max_mismatch_method": 0.001, "basis": COMPLETE})[:2] == (0.001, REFINEMENT_ONLY)
    assert atlas._fp_terms({"max_mismatch_method": 0.001, "max_mismatch_controls": 0.0})[1] == UNQUANTIFIED  # no label
    for bad in ({}, {"max_mismatch_method": float("nan")}, {"max_mismatch_method": 0.001,
                                                            "max_mismatch_controls": float("inf")}):
        u, b, why = atlas._fp_terms(bad)
        assert u is None and b == UNQUANTIFIED and "decides nothing" in why
    cl = atlas._fp_clause("x", {"status": PASS, "max_mismatch_levels": [0.001] * 3, "max_mismatch_controls": 0.0,
                                "basis": COMPLETE}, {"k": 1})
    assert (cl["status"], cl["basis"], cl["value"]) == (UNT, UNQUANTIFIED, {"k": 1})
    s = atlas._fp_sentence({"packet 2": PASS, "packet 3": UNT, "packet 4": FAIL}, "the packet", "from the record")
    assert s.startswith("for packet 2 the loop L = R_b R_QH predicts the packet from the record")
    assert "for packet 3 the forward prediction is not decided" in s and "packet 3 the loop" not in s
    assert "for packet 4 the forward prediction exceeds that tolerance on every level" in s
    assert "predicts" not in atlas._fp_sentence({"a": UNT}, "it", "from x")


def test_qh2_and_qh3_statements_predict_only_what_passed(cat, repo):
    sig = make_sig()
    q = sig["entries"]["qh-EplM-1e+08-E0"]
    q["pulses"] = pulses(2)
    fp = {"status": "NOT_DECISIVE", "basis": COMPLETE, "max_mismatch_levels": [0.0475] * 3,
          "max_mismatch_controls": 0.001, "max_mismatch_method": 0.002}
    q["qh_loop"]["forward_prediction"] = fp
    st = run(sig)["QH-2"]["statement"]
    assert "predicts it" not in st and "the forward prediction is not decided" in st
    q["qh_loop"]["forward_prediction"] = {**fp, "status": PASS, "max_mismatch_levels": [0.03] * 3}
    assert "the loop L = R_b R_QH predicts it from the record before the valley alone" in run(sig)["QH-2"]["statement"]
    lng = qh_long_file(repo, n=4)
    lng["packets"][2]["forward_prediction"]["max_mismatch_method"] = None          # packet 3: edge term unknown
    c = run(sig, {"qh_long": lng})["QH-3"]
    assert "for packet 2, packet 4 the loop L = R_b R_QH predicts the packet" in c["statement"]
    assert "for packet 3 the forward prediction is not decided" in c["statement"]
    assert c["status"] == "UNDETERMINED"


def test_qh3_needs_two_supported_packets(cat, repo):
    sig = make_sig()
    c = run(sig, {"qh_long": qh_long_file(repo, supported=[True, False, False])})["QH-3"]
    assert one(c, "at least two supported packets")["status"] == UNT and c["status"] == "UNDETERMINED"
    assert "predicted from the earlier record" not in c["statement"] and not clauses(c, "forward prediction")
    lng = qh_long_file(repo)
    lng["packets"] = []
    assert run(sig, {"qh_long": lng})["QH-3"]["status"] == "UNTESTED"


def test_qh3_missing_raw_input_is_untested(cat, repo):
    sig = make_sig()
    lng = qh_long_file(repo)
    (repo / "signatures" / "runs" / "qh-long" / "fine.npz").unlink()
    c = run(sig, {"qh_long": lng})["QH-3"]
    assert one(c, "record identity")["status"] == UNT and c["status"] == "UNDETERMINED"


# ------------------------------------------------------------------------------------------------ staleness, build
@pytest.fixture
def world(tmp_path, monkeypatch, cat, repo):
    """A consistent set of inputs in a temporary repository: signatures.json, the three targeted results, the raw
    control runs, the long-QH input, the library pole solver and the construction code."""
    res, atl, runs = repo / "signatures" / "results", repo / "signature-atlas", repo / "signatures" / "runs"
    for d in (res, atl, runs):
        d.mkdir(parents=True, exist_ok=True)
    modes = repo / "response-library" / "eco_library" / "modes.py"
    modes.parent.mkdir(parents=True)
    modes.write_bytes(b"def solve():\n    return 1\n")
    code = {}
    for k in ("record_script_sha256", "controls_script_sha256", "quantum_horizon_sha256", "reflection_sha256"):
        f = repo / "code" / f"{k}.py"
        f.parent.mkdir(exist_ok=True)
        f.write_bytes(f"# {k}\nx = 1\n".encode())
        code[k] = f
    for mod, name, value in ((paths, "RESULTS", res), (atlas, "RESULTS", res), (atlas_paths, "ATLAS", atl),
                             (atlas, "ATLAS", atl), (atlas_paths, "ATLAS_ROOT", atl)):
        monkeypatch.setattr(mod, name, value)
    monkeypatch.setattr(paths, "EXTRA_RUNS", runs)
    monkeypatch.setattr(paths, "STAGE_ROOT", repo / "signatures")
    monkeypatch.setattr(paths, "code_sha256", lambda *a, **k: "CODE")
    monkeypatch.setattr(rootcheck, "MODES_PY", modes)
    monkeypatch.setattr(qhlong, "SCRIPTS", {k: code[k] for k in ("record_script_sha256", "controls_script_sha256")})
    monkeypatch.setattr(qhlong, "LIBRARY_FILES", {k: code[k] for k in ("quantum_horizon_sha256", "reflection_sha256")})
    sig = make_sig(sha(cat))
    # the raw inputs signatures.json records: the library's entries index, each exported entry file and (one E0
    # entry) the re-run block behind its controls term
    lib_dir = repo / "response-library" / "results"
    (lib_dir / "entries").mkdir(parents=True)
    idx = lib_dir / "entries-index.json"
    idx.write_text(json.dumps(sorted(sig["entries"])), encoding="utf8")
    monkeypatch.setattr(paths, "ENTRIES_INDEX", idx)
    sig["library"]["entries_index_sha256"] = sha(idx)
    for eid, s in sig["entries"].items():
        f = lib_dir / "entries" / f"{eid}.h5"
        f.write_bytes(eid.encode())
        s["provenance"] = {"file": f"response-library/results/entries/{eid}.h5", "file_sha256": sha(f)}
    blk = runs / "E0-B0"
    (blk / "records").mkdir(parents=True)
    (blk / "plan.json").write_text(json.dumps({"experiment": "E0"}), encoding="utf8")
    (blk / "records" / "gs-ctl.h5").write_bytes(b"GS E0 control")
    sig["entries"][next(iter(GS_IDS))]["controls_provenance"] = {
        "state": "ASSESSED", "reason": "synthetic", "root": "signatures/runs/E0-B0", "plan_sha256": sha(blk / "plan.json"),
        "archives": {"GS_HALF_TIMESTEP": sha(blk / "records" / "gs-ctl.h5")},
        "archive_files": {"GS_HALF_TIMESTEP": "records/gs-ctl.h5"}}
    (res / "signatures.json").write_text(json.dumps(sig), encoding="utf8")
    sig_sha = sha(res / "signatures.json")
    cf = {"signatures_sha256": sig_sha, "rules_version": RULES_VERSION, "version": __version__, "code_sha256": "CODE",
          "modes_sha256": sha(modes)}
    ctl = controls_file(sig)
    ctl["computed_from"] = dict(cf)
    for key in ctl["rows"]:
        model, tag = key.split("@")
        d = runs / EXPERIMENTS[tag]
        (d / "records").mkdir(parents=True, exist_ok=True)
        (d / "plan.json").write_text(json.dumps({"experiment": tag}), encoding="utf8")
        (d / "records" / f"{model}.npz").write_bytes(f"{model} {tag}".encode())
        (d / "records" / f"{model}-ctl.npz").write_bytes(f"{model} {tag} control".encode())
        h, hc = sha(d / "records" / f"{model}.npz"), sha(d / "records" / f"{model}-ctl.npz")
        ctl["runs"][key] = {"plan_sha256": sha(d / "plan.json"), "archives_sha256": {"eco_fine": h},
                            "archives": {"eco_fine": {"archive": f"records/{model}.npz", "sha256": h}},
                            "controls_provenance": {"state": "ASSESSED", "reason": "synthetic",
                                                    "root": f"signatures/runs/{EXPERIMENTS[tag]}",
                                                    "plan_sha256": sha(d / "plan.json"),
                                                    "archives": {f"{model}_HALF_TIMESTEP": hc},
                                                    "archive_files": {f"{model}_HALF_TIMESTEP": f"records/{model}-ctl.npz"}}}
    unl = unlisted_file()
    unl["computed_from"] = dict(cf)
    lng = qh_long_file(repo)
    lng["construction_code"] = {k: qhlong._src_sha(f) for k, f in code.items()}
    files = {"controls": ctl, "unlisted": unl, "qh_long": lng}

    def write():
        for k, name in atlas.TARGETED:
            (res / name).write_text(json.dumps(files[k]), encoding="utf8")
    write()

    class W:
        pass
    w = W()
    w.repo, w.res, w.atl, w.runs, w.modes, w.code, w.sig, w.sig_sha, w.files, w.write = (
        repo, res, atl, runs, modes, code, sig, sig_sha, files, write)
    w.report = lambda: atlas.staleness_report(sig, sig_sha, copy.deepcopy(files))
    return w


def test_consistent_world_is_not_stale(world):
    assert world.report() == {"signatures": [], "controls": [], "unlisted": [], "qh_long": []}
    assert atlas.staleness(world.sig, world.sig_sha, world.files) == []


def test_staleness_versions_and_identity_blocks(world):
    del world.files["controls"]["computed_from"]["rules_version"]
    world.files["unlisted"]["computed_from"]["mismatch_with_signatures_json"] = ["code_sha256"]
    world.files["qh_long"]["code_sha256"] = "OTHER"
    rep = world.report()
    assert any("records no rules_version" in x for x in rep["controls"])
    assert any("mismatch" in x for x in rep["unlisted"])
    assert any("top-level code_sha256" in x for x in rep["qh_long"])
    world.files["unlisted"]["computed_from"].pop("modes_sha256")
    assert any("modes_sha256" in x for x in world.report()["unlisted"])
    world.modes.write_bytes(b"def solve():\n    return 2\n")
    assert any("modes.py" in x for x in world.report()["controls"])


def test_modes_solver_identity_does_not_depend_on_line_endings(world):
    """git (core.autocrlf) converts line endings on checkout: the same solver source with CRLF (or a record holding
    the LF-normalized hash that rootcheck publishes) is the same code; an edited source is not."""
    world.modes.write_bytes(b"def solve():\r\n    return 1\r\n")                  # same source, CRLF checkout
    assert world.report()["controls"] == [] and world.report()["unlisted"] == []
    world.files["controls"]["computed_from"]["modes_sha256"] = paths.source_sha256(world.modes)
    assert world.report()["controls"] == []
    world.modes.write_bytes(b"def solve():\r\n    return 3\r\n")                  # edited source
    assert any("modes.py" in x for x in world.report()["controls"])


def test_staleness_names_the_signatures_json_it_was_computed_from(world):
    rep = atlas.staleness_report(world.sig, "0" * 64, copy.deepcopy(world.files))
    assert any("different signatures.json" in x for x in rep["controls"])
    assert any("different signatures.json" in x for x in rep["unlisted"])
    assert rep["qh_long"] == [] and rep["signatures"] == []


def test_staleness_rehashes_every_raw_control_run(world):
    arc = world.runs / "S3-B0" / "records" / "GS.npz"
    arc.write_bytes(b"GS S9")                                          # same size, other bytes
    assert any("records/GS.npz: changed" in x for x in world.report()["controls"])
    arc.unlink()
    assert any("records/GS.npz: recorded input missing" in x for x in world.report()["controls"])
    arc.write_bytes(b"GS S3")
    assert world.report()["controls"] == []
    runs = world.files["controls"]["runs"]
    runs["WH@S3"]["plan_sha256"] = "0" * 64
    assert any("plan.json: recorded with 2 different sha256" in x for x in world.report()["controls"])
    runs["WH@S3"]["plan_sha256"] = runs["GS@S3"]["plan_sha256"]
    runs["WH@S3"]["archives"] = {}
    runs["WH@S3"]["archives_sha256"] = {}
    assert any("no archives recorded for WH@S3" in x for x in world.report()["controls"])
    world.files["controls"]["runs"] = {}
    assert any("no input file hashes recorded" in x for x in world.report()["controls"])


def test_staleness_rehashes_the_control_only_archives_of_each_control_record(world):
    """re-audit I5-1/F2: the control-only archives behind a control record's own controls term (what makes its L floor
    COMPLETE) are raw inputs: changed, missing or unrecorded, the controls result is stale."""
    arc = world.runs / "S5-B0" / "records" / "WH-ctl.npz"
    arc.write_bytes(arc.read_bytes()[::-1])
    assert any("S5-B0/records/WH-ctl.npz: changed" in x for x in world.report()["controls"])
    with pytest.raises(atlas.StaleInputError, match="WH-ctl.npz"):
        atlas.build(write=False)
    arc.unlink()
    assert any("WH-ctl.npz: recorded input missing" in x for x in world.report()["controls"])
    arc.write_bytes(b"WH S5 control")
    assert world.report()["controls"] == []
    cp = world.files["controls"]["runs"]["WH@S5"]["controls_provenance"]
    cp["archive_files"] = {}
    assert any("archive of control job WH_HALF_TIMESTEP in WH@S5 not recorded" in x for x in world.report()["controls"])
    del world.files["controls"]["runs"]["WH@S5"]["controls_provenance"]
    assert any("controls provenance of WH@S5 not recorded" in x for x in world.report()["controls"])


def test_staleness_rehashes_the_raw_inputs_of_signatures_json(world):
    """re-audit F1: signatures.json records the library's entries index, each exported entry file and the E0 re-run
    blocks behind its controls terms; each must exist and re-hash to its recorded value, or the atlas is refused."""
    import shutil
    assert world.report()["signatures"] == []
    blk = world.runs / "E0-B0"
    keep = world.repo / "kept-E0-B0"
    shutil.move(str(blk), str(keep))                                   # the block removed
    rep = world.report()["signatures"]
    assert any("E0-B0/plan.json: recorded input missing" in x for x in rep)
    assert any("E0-B0/records/gs-ctl.h5: recorded input missing" in x for x in rep)
    with pytest.raises(atlas.StaleInputError, match="E0-B0"):
        atlas.build(write=False)
    shutil.move(str(keep), str(blk))
    assert world.report()["signatures"] == []
    cp = world.sig["entries"][next(iter(GS_IDS))]["controls_provenance"]
    cp["archives"]["GS_HALF_TIMESTEP"] = "0" * 64                       # one archive hash zeroed
    assert any("gs-ctl.h5: changed since it was recorded" in x for x in world.report()["signatures"])
    cp["archives"]["GS_HALF_TIMESTEP"] = None
    assert any("gs-ctl.h5: no sha256 recorded" in x for x in world.report()["signatures"])
    cp["archives"]["GS_HALF_TIMESTEP"] = sha(blk / "records" / "gs-ctl.h5")
    f = world.repo / "response-library" / "results" / "entries" / f"{BS_ID}.h5"
    f.write_bytes(b"other bytes")                                       # an exported entry file changed
    assert any(f"{BS_ID}.h5: changed since it was recorded" in x for x in world.report()["signatures"])
    f.write_bytes(BS_ID.encode())
    paths.ENTRIES_INDEX.write_text("[]", encoding="utf8")               # the entries index changed
    assert any("entries-index.json: changed" in x for x in world.report()["signatures"])
    with pytest.raises(atlas.StaleInputError, match="entries-index.json"):
        atlas.build(write=False)


def test_staleness_construction_code_and_long_record_inputs(world):
    f = world.code["reflection_sha256"]
    f.write_bytes(f.read_bytes().replace(b"\n", b"\r\n"))              # line endings only: same code
    assert world.report()["qh_long"] == []
    f.write_bytes(b"# changed\n")
    assert any("reflection_sha256 differs" in x for x in world.report()["qh_long"])
    world.files["qh_long"].pop("construction_code")
    assert any("no construction code" in x for x in world.report()["qh_long"])
    (world.repo / "signatures" / "runs" / "qh-long" / "fine.npz").unlink()
    assert any("fine.npz: recorded input missing" in x for x in world.report()["qh_long"])


def test_staleness_signatures_catalogue(world, cat):
    cat.write_text(cat.read_text(encoding="utf8") + " ", encoding="utf8")
    assert any("catalogue" in x for x in world.report()["signatures"])


def test_build_writes_provenance_and_ignores_the_old_long_record(world):
    (world.res / "qh_long.json").write_text("{not json", encoding="utf8")
    a = atlas.build()
    names = {name: sha(world.res / name) for _, name in atlas.TARGETED}
    assert a["inputs"]["targeted"] == names and a["consistency"].startswith("inputs consistent")
    c = {x["id"]: x for x in a["claims"]}
    assert c["CTL-1"]["status"] == "ESTABLISHED_REFINEMENT_ONLY" and c["UNL-1"]["status"] == "INTERNAL_CONSISTENCY"
    assert c["QH-3"]["status"] == "INTERNAL_CONSISTENCY_REFINEMENT_ONLY"
    raw = [i for i in c["CTL-1"]["inputs"] if i.get("kind") == "raw_run"]
    assert len(raw) == 3 + 12 + 12 and all(len(i["sha256"]) == 64 for i in raw)   # plans, production, control-only
    assert sum(i["file"].endswith("-ctl.npz") for i in raw) == 12
    der = [i for i in c["CTL-1"]["inputs"] if i.get("kind") == "derived"]
    assert der == [{"file": "signatures/results/controls.json", "sha256": names["controls.json"], "kind": "derived"}]
    for f in ("atlas.json", "atlas_entries.csv", "CLAIMS.md"):
        assert (world.atl / f).is_file()


def test_claims_table_escapes_pipes_and_marks_incomplete_searches(world):
    """Statements contain |difference|, |a(190)| and |R_b R_QH|: unescaped, each '|' split a CLAIMS.md row into extra
    columns.  Every row of both tables now has its header's number of unescaped separators, and the packet count of
    a search that was not completed carries its search state."""
    a = atlas.build()
    sig = copy.deepcopy(world.sig)
    sig["entries"]["qh-EplM-1e+10-E0"]["pulses"].update(search_state="FLOOR_UNKNOWN", floor_state=UNQUANTIFIED)
    sig["entries"]["gs-compactness-0.44-E0"]["class"]["reason"] = "a | b\nc"
    a["entries"] = [atlas.entry_summary(s) for s in sig["entries"].values()]
    atlas.write_tables(a)
    md = (world.atl / "CLAIMS.md").read_text(encoding="utf8").splitlines()
    bar, head, n = re.compile(r"(?<!\\)\|"), None, 0
    for line in md:
        if line.startswith(("| Id |", "| Entry |")):
            head = len(bar.findall(line))
        elif line.startswith("| "):
            assert len(bar.findall(line)) == head, line[:100]
            n += 1
    assert n == len(a["claims"]) + len(a["entries"])
    text = "\n".join(md)
    assert "\\|a(190)\\|" in text and "\\|difference\\|" in text and "a \\| b c" in text
    assert "| 1 (search FLOOR_UNKNOWN) |" in text
    assert any(x.startswith("| GS M/a=0.47 |") and x.endswith("| 1 |") for x in md)


def test_build_in_a_redirected_output_folder_records_the_same_atlas(world, tmp_path, monkeypatch):
    """verify regenerates into another folder (ECO_SIGNATURES_OUTPUT): the atlas must name the same files."""
    stored = atlas.build(write=False)
    out = tmp_path / "verify-out"
    (out / "results").mkdir(parents=True)
    for f in world.res.iterdir():
        (out / "results" / f.name).write_bytes(f.read_bytes())
    for mod, name, value in ((paths, "RESULTS", out / "results"), (atlas, "RESULTS", out / "results"),
                             (atlas_paths, "ATLAS", out / "signature-atlas"), (atlas, "ATLAS", out / "signature-atlas")):
        monkeypatch.setattr(mod, name, value)
    regen = atlas.build()
    assert regen["inputs"]["signatures_json"] == "signatures/results/signatures.json"
    assert (out / "signature-atlas" / "atlas.json").is_file() and not (world.atl / "atlas.json").exists()
    strip = lambda a: json.loads(json.dumps({k: v for k, v in a.items() if k != "generated_utc"}))
    assert strip(regen) == strip(stored)


def test_build_strict_refuses_a_stale_input_and_non_strict_downgrades(world):
    (world.runs / "O120-B0" / "records" / "BS.npz").write_bytes(b"BS O999")
    with pytest.raises(atlas.StaleInputError, match="BS.npz"):
        atlas.build(write=False)
    c = {x["id"]: x for x in atlas.build(write=False, strict=False)["claims"]}
    assert c["CTL-1"]["status"] == "UNTESTED" and "BS.npz" in c["CTL-1"]["statement"]
    assert c["UNL-1"]["status"] == "INTERNAL_CONSISTENCY"
    sig = dict(world.sig, code_sha256="OTHER")
    (world.res / "signatures.json").write_text(json.dumps(sig), encoding="utf8")
    with pytest.raises(atlas.StaleInputError):
        atlas.build(write=False)
    c = {x["id"]: x for x in atlas.build(write=False, strict=False)["claims"]}
    assert c["GS-1"]["status"] == "UNDETERMINED" and one(c["GS-1"], "signatures.json consistent")["status"] == UNT
    assert c["QH-3"]["status"] == "UNDETERMINED"


def test_build_refuses_other_rules_even_when_not_strict(world):
    sig = dict(world.sig, rules_version="signature-rules/2")
    (world.res / "signatures.json").write_text(json.dumps(sig), encoding="utf8")
    with pytest.raises(atlas.StaleInputError, match="rules"):
        atlas.build(write=False, strict=False)


def test_ctl1_reports_control_windows_cut_by_an_unknown_floor(cat):
    """re-audit I4-F5: why each control extraction's window ends is kept; a window cut where the floor becomes unknown
    (FLOOR_UNKNOWN_SAMPLE) is reported as such in CTL-1, apart from HARD_END and BELOW_THRESHOLD; rows without the
    record are named, never read as 'none cut'."""
    sig = make_sig()
    ctl = controls_file(sig)
    for k, r in ctl["rows"].items():
        r["extractions"] = {x: {"status": "OK", "window": [190.0, 500.0], "floor_state": REFINEMENT_ONLY,
                                "window_end": {"reason": "HARD_END"}} for x in ("res", "eco_total", "bh_reference")}
    ctl["rows"]["GS@O120"]["extractions"]["bh_reference"]["window_end"]["reason"] = "FLOOR_UNKNOWN_SAMPLE"
    c = run(sig, {"controls": ctl})["CTL-1"]
    assert "(FLOOR_UNKNOWN_SAMPLE: an unknown floor, not a signal threshold): GS@O120 bh_reference" in c["caveats"]
    assert c["numbers"]["GS@O120"]["extraction_window_ends"] == {"res": "HARD_END", "eco_total": "HARD_END",
                                                                "bh_reference": "FLOOR_UNKNOWN_SAMPLE"}
    del ctl["rows"]["WH@S3"]["extractions"]
    c = run(sig, {"controls": ctl})["CTL-1"]
    assert "(window ends not recorded for WH@S3)" in c["caveats"]
    assert c["numbers"]["WH@S3"]["extraction_window_ends"] is None


def test_ctl1_category_changed_in_a_matched_pair_decides_nothing(cat):
    """Re-audit I5-5: categories of matched pairs are kept apart.  An E0 object pole matched to a control component
    identified as the subtracted mode is not 'unchanged', and an E0 component of another category matched to a control
    object pole is not silent; both are UNTESTED and listed under category_changed, never under their E0 category."""
    sig = make_sig()
    ctl = controls_file(sig)
    row = ctl["rows"]["GS@S3"]
    w = row["poles"][0]["e0"]
    row["poles"][0] = pole_row(w, "UNCHANGED", control_category="subtracted_bh_mode",
                               controls_basis=["ASSESSED", "ASSESSED"])
    row["poles"].append(pole_row(BH, "UNCHANGED", category="subtracted_bh_mode", control_category="object_pole",
                                 controls_basis=["ASSESSED", "ASSESSED"]))
    c = run(sig, {"controls": ctl})["CTL-1"]
    a = one(c, f"GS@S3: object pole {w[0]:.5f}")
    assert a["status"] == UNT and "category changed in the control" in a["clause"]
    b = one(c, "GS@S3: E0 subtracted_bh_mode")
    assert b["status"] == UNT and "is not an object pole in the control" in b["clause"]
    n = c["numbers"]["GS@S3"]
    assert len(n["category_changed"]) == 2
    assert n["object_poles"] == [] and n["subtracted_bh_mode (reference property)"] == []
    assert c["status"] == "UNDETERMINED"


def test_ctl1_statement_counts_the_comparisons_on_the_levels(cat):
    """Re-audit I5-6: CTL-1 says for how many of its decided object-pole comparisons the 'within K sigma' holds on
    each refinement level against the other terms alone (a NON_ASYMPTOTIC ladder), like GS-1, WH-1 and UNL-1."""
    sig = make_sig()
    ctl = controls_file(sig)
    st = run(sig, {"controls": ctl})["CTL-1"]["statement"]
    assert "comparisons: on each of the three refinement levels" not in st and "comparison: on each" not in st
    p = ctl["rows"]["WH@S5"]["poles"][0]
    p.update(state="UNCHANGED", refinement_mode=["LEVELS", "ESTIMATE"], controls_basis=["ASSESSED", "ASSESSED"])
    st = run(sig, {"controls": ctl})["CTL-1"]["statement"]
    assert "(1 of 1 comparison: on each of the three refinement levels against the other terms alone" in st
