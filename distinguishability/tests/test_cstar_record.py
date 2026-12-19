"""The E0 record at C* (results/cstar-record), its validation on GS 0.47 and the pair (GS C*, WH 2.005)
(results/cstar_pair.json).  Recomputation from the raw runs is part of ``python -m eco_distinguish check --raw`` and
of ``cstar-record --rebuild``; these tests read the stored files and recompute what needs no raw run."""
import json

import pytest

from eco_distinguish import cstar_pair as cp
from eco_distinguish import cstar_record as cr
from eco_distinguish import study


@pytest.fixture(scope="module")
def build():
    assert cr.BUILD_FILE.exists(), "results/cstar-record/build.json is missing: python -m eco_distinguish cstar-record"
    return json.loads(cr.BUILD_FILE.read_text(encoding="utf8"))


@pytest.fixture(scope="module")
def rebuild():
    assert cr.REBUILD_FILE.exists(), "rebuild-gs-0.47.json is missing: python -m eco_distinguish cstar-record --rebuild"
    return json.loads(cr.REBUILD_FILE.read_text(encoding="utf8"))


@pytest.fixture(scope="module")
def pair():
    assert cp.PAIR_FILE.exists(), "results/cstar_pair.json is missing: python -m eco_distinguish cstar-pair"
    return json.loads(cp.PAIR_FILE.read_text(encoding="utf8"))


def test_record_pole_is_the_librarys_own_call_at_c_star(build):
    """The record's GS pole is modes.gs_modes(C*), the call modes.compute_point makes: one step, 0.47 -> C*.  Before
    the library's fix (RESULTS.md, sec. 14) a target within 0.0025 of 0.47 took no step and was given the 0.47 root,
    1.3e-3 away, under its own label."""
    from eco_library import modes
    c = cr.record_compactness()
    frozen = next(e for e in json.loads((cr.LIBRARY_RESULTS / "catalogue.json").read_text(encoding="utf8"))["entries"]
                  if e["entry_id"] == "gs-compactness-0.47-E0")
    w047 = complex(*frozen["modes"]["rows"][0]["omega"])
    row, stored = modes.gs_modes(c)[0], build["modes"]["rows"][0]
    assert [s["parameter"] for s in row["continuation"]] == [0.47, c] == stored["path"]
    assert row["continuation_accepted"] and row["evidence"] == stored["evidence"] == "VERIFIED_BY_VARIATION"
    assert abs(complex(*stored["omega"]) - complex(*row["omega"])) < 1e-12
    assert abs(complex(*row["omega"]) - w047) > 1e-3 and row["sigma_num"] < 1e-11


def test_record_is_the_c_star_of_cstar_json(build):
    target = json.loads(cr.CSTAR_JSON.read_text(encoding="utf8"))["for_the_e0_record"]["compactness"]
    assert build["compactness"] == target and build["entry_id"] == f"gs-compactness-{target:.6g}-E0"
    assert build["inputs"]["cstar_json_sha256"] == cr._sha256(cr.CSTAR_JSON)
    assert build["state"] == "ACCEPTED_V1" and build["export_audit"] == [] and build["status_audit"] == []
    assert build["modes"]["rows"][0]["path"][-1] == pytest.approx(target, abs=1e-15)
    assert build["jobs_run"] == list(cr.GS_JOBS) and build["jobs_in_plan"] == 53


def test_record_loads_through_the_stage3_adapter(build):
    lib = cr.load_record(run_library_audit=True, controls=False)
    (eid, rec), = lib.entries.items()
    assert eid == build["entry_id"] and rec.state == "ACCEPTED_V1" and rec.usable_for_claims
    assert float(rec.value) == build["compactness"]


def test_record_is_made_by_this_driver(build, rebuild):
    here = cr._source_sha256(cr.Path(cr.__file__))
    assert build["inputs"]["cstar_record_py_sha256_lf"] == here
    assert rebuild["inputs"]["cstar_record_py_sha256_lf"] == here


def test_validation_on_gs_047(rebuild):
    """The library's own assembly gives the driver's entry bit for bit; against the published entry only the
    declared classes differ and every state, label and key is equal."""
    assert rebuild["state"] == "PASS" and rebuild["entry_id"] == cr.REBUILT_ENTRY
    m = rebuild["mirror"]
    assert m["state"] == "PASS" and all(r["identical"] and not r["differences"] for r in m["compared"].values())
    assert "gs-compactness-0.47-E0" in m["entries_assembled_by_the_library"]
    b1 = rebuild["b1_run"]                    # the archives: stage 3's 44 B1 jobs, run afresh by the library's runner
    assert b1["jobs"] == m["archives"] == 44 and b1["jobs_in_plan"] == m["jobs_in_plan"] == 53
    assert b1["arrays_compared"] > 0
    rp = rebuild["reproduction"]
    assert rp["state"] == "PASS" and rp["unexpected"] == []
    assert all(cr.classify(r["difference"]) == r["class"] != "UNEXPECTED" for r in rp["differences"])
    assert max(rp["td_records_max_relative_difference"].values()) < 1e-12
    for arr in rp["delay_states"]["arrays"].values():
        assert not any(f["in_packet_band"] for f in arr["flipped"])
        assert arr["packet_band_counts_equal"] and arr["claimability_equal"]


@pytest.mark.parametrize("diff", [
    "entry/state: 'ACCEPTED_V1' != 'INCONCLUSIVE'",
    "entry/params/compactness: 0.47 != 0.4700001",
    "entry/refinement/GS/late/state: 'CONVERGED' != 'NON_ASYMPTOTIC'",
    "entry/transfer/gate/late/state: 'AGREES' != 'DISAGREES'",
    "entry/modes/rows[0]/omega[0]: 0.4050957 != 0.4062148",
    "arrays/native/eco_fine/psi: max difference 1.0e-06 at scale 1.0e+00",
    "entry/reflection/arrays/R_barrier/evidence: 'VERIFIED_BY_VARIATION' != 'NOT_CONVERGED'",
    "header/levels/records[0]/label: 'GS_fine' != 'GS_medium'",
])
def test_a_state_label_or_copied_number_is_never_an_expected_difference(diff):
    assert cr.classify(diff) == "UNEXPECTED"


@pytest.mark.parametrize("diff,cls", [
    ("entry/refinement/BHGS/late/p_observed: 3.9996779971295306 != 3.9996785894603497", "FROM_ARCHIVES"),
    ("entry/transfer/gate/late/bh_monitor_discrepancy_relative: 5.9e-11 != 5.94e-11", "ROUNDOFF_NUMERICS"),
    ("header/producer_provenance/python: '3.11.9' != '3.10.12'", "PRODUCER"),
    ("arrays/reflectivity/R_barrier/tau: max difference 2.771e-07 at scale 1.556e+02", "ROUNDOFF_ARRAYS"),
])
def test_declared_classes(diff, cls):
    assert cr.classify(diff) == cls


def test_pair_holds_every_pair_of_the_three_entries(pair):
    cid = pair["entries"]["cstar"]                        # the main study's order: model, then value
    ids = sorted([cid, cp.GS_047], key=lambda e: float(e.split("-")[2])) + [cp.WH]
    assert sorted(pair["pairs"]) == sorted([f"ECO_BH|{e}|BH" for e in ids] +
                                           [f"ECO_ECO|{a}|{b}" for i, a in enumerate(ids) for b in ids[i + 1:]])
    assert len(pair["residual_pairs"]) == 3 and set(pair["mass_fit"]) == set(pair["pairs"])
    assert all(r["controls_state"] == "ASSESSED" for r in pair["inputs"]["runs"].values())


def test_pair_reproduces_the_main_results_where_they_overlap(pair):
    assert pair["consistency"]["state"] == "PASS" and pair["consistency"]["differences"] == []
    assert f"pairs/ECO_ECO|{cp.GS_047}|{cp.WH}" in pair["consistency"]["compared"]
    assert f"mass_fit/ECO_ECO|{cp.GS_047}|{cp.WH}" in pair["consistency"]["compared"]


def test_pair_findings_recompute_from_the_stored_records(pair):
    sigs = cp.signatures(json.loads(cp.SIGNATURE_FILE.read_text(encoding="utf8")), pair["entries"]["cstar"])
    assert json.loads(study.dumps(cp.findings(pair, sigs))) == pair["findings"]
    assert pair["inputs"]["record_signature_sha256"] == cr._sha256(cp.SIGNATURE_FILE)


def test_mass_profile_is_the_fits_own_and_marks_the_aligned_frequencies(pair):
    """For the three ECO-ECO pairs: the profile runs on the fit's own grid and its lowest minimum is the stored fit's
    label 0; the marks are the mass ratio that aligns the dominant late frequencies (stage 3's measurements, nominal)
    and its stage-3 band, oriented M_b / M_a; every mark's record is stored with its uncertainty (METHOD.md sec. 5)."""
    import math
    from eco_distinguish import conventions as C
    cid = pair["entries"]["cstar"]
    cg = cp.pair_id(pair["pairs"], cid, cp.GS_047)           # its first member depends on where C* lies
    labels = {f"ECO_ECO|{cid}|{cp.WH}": "GS C* vs WH 2.005", f"ECO_ECO|{cp.GS_047}|{cp.WH}": "GS 0.47 vs WH 2.005",
              cg: cp.gs_pair_label(cg, cid)}
    prof = pair["mass_profile"]["pairs"]
    assert set(prof) == set(labels) == set(pair["mass_marks"])
    for pid, p in prof.items():
        assert len(p["mu"]) == len(p["M_min_over_tau"]) == C.MASS_FIT["n_mu"]
        assert math.isclose(p["mu"][0], C.MASS_FIT["mu_lo"], rel_tol=1e-12)
        assert math.isclose(p["mu"][-1], C.MASS_FIT["mu_hi"], rel_tol=1e-12)
        assert p["fit_reproduced"]["state"] == "PASS"
        fit = pair["mass_fit"][pid]
        # the grid is never below the refined minimum (stored values keep 10 significant digits)
        assert min(p["M_min_over_tau"]) >= fit["stats"]["w:Lu:M_fit"]["v"] * (1 - 1e-9)
        assert ("map" in p) == (pid == f"ECO_ECO|{cid}|{cp.WH}")
        mk = pair["mass_marks"][pid]
        dom = pair["findings"]["dominant_late_component"][labels[pid]]
        assert math.isclose(mk["mu_f"], dom["mu_freq_match"], rel_tol=1e-12)
        # M_b / M_a: three stored values, each rounded to 10 significant digits (relative error at most 5e-10), so
        # the ratio of the stored frequencies can differ from the stored mu_f by up to 1.5e-9; twice that is allowed
        assert math.isclose(mk["mu_f"], dom["re"][1] / dom["re"][0], rel_tol=3e-9)
        assert mk["marks"]["f_lo"] < mk["marks"]["f"] < mk["marks"]["f_hi"]
        assert fit["marks"] == mk["marks"]
        for name in mk["marks"]:
            for q in ("M", "tau", "phi", "dM", "d1M"):
                rec = fit["stats"][f"w:Lu:{q}_{name}"]
                assert rec["b"] in ("COMPLETE", "REFINEMENT_ONLY", "UNQUANTIFIED")
                assert ("u" in rec) == (rec["b"] != "UNQUANTIFIED")
        assert fit["mark_check"]["state"] == "PASS"


def test_mass_variants_and_rescaled_amplitudes_are_recorded(pair):
    """Every question variant of the fit for the six comparisons; the residual amplitude ratios at equal mass are
    stage 3's own values (the same definition on the same records); every alignment is labelled, and a mapped window
    that leaves the record's usable support has no value (never extrapolated)."""
    from eco_distinguish import features
    cid = pair["entries"]["cstar"]
    sigs = cp.signatures(json.loads(cp.SIGNATURE_FILE.read_text(encoding="utf8")), cid)
    names = set(study.mass_question_variants())
    assert set(pair["mass_variants"]["settings"]) == names
    assert set(pair["mass_variants"]["pairs"]) == set(pair["mass_fit"])
    for pid, rows in pair["mass_variants"]["pairs"].items():
        assert set(rows) == names
    usable = 519.89 - 15.0
    for pid, amp in pair["rescaled_amplitudes"].items():
        _, ea, eb = pid.split("|")
        fa, fb = (features.entry_features(sigs["entries"][e]) for e in (ea, eb))
        am = amp["by_window"]
        assert set(amp["alignments"]) == {"equal_mass", "dilation_f", "dilation_fit", "fitted"}
        for w, key in (("PR", "A_res_PR"), ("L", "A_res_L")):
            assert am[w]["a_levels"][2] == pytest.approx(fa[key]["v"], rel=1e-9)
            assert am[w]["b_levels"]["equal_mass"][2] == pytest.approx(fb[key]["v"], rel=1e-9)
        for w, row in am.items():
            hi = amp["windows"][w][1]
            for n, al in amp["alignments"].items():
                for v in row["b_levels"][n]:
                    assert (v is None) == ((hi - al["tau"]) / al["mu"] > usable), (pid, w, n)
