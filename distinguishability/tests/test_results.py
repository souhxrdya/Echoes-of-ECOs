"""The stored results file: provenance, completeness, exclusions, internal consistency (fresh clone)."""
import json

import pytest

from eco_distinguish import analysis, check, conventions as C, evaluate as ev, study
from eco_distinguish import massfit as mf


def test_protocol_settings_and_code_are_those_of_the_run(results):
    clean = lambda x: json.loads(study.dumps(x))
    assert results["protocol"] == clean(C.as_dict())
    assert results["production_settings"] == clean(ev.PRODUCTION.describe())
    assert not check.changed_sources(results["code_sha256"]), "results are stale: rerun python -m eco_distinguish run"
    assert not results["quick"]


def test_recorded_source_hashes_ignore_line_endings_but_not_edits(tmp_path):
    """Git may check the committed sources out with CRLF (core.autocrlf): their recorded hash still names them, while
    an edit is detected."""
    f = tmp_path / "module.py"
    f.write_bytes(b"a = 1\nb = 2\n")
    recorded = study.sha256_bytes(f.read_bytes())
    f.write_bytes(b"a = 1\r\nb = 2\r\n")
    assert recorded in check._sha256_variants(f)
    f.write_bytes(b"a = 1\r\nb = 3\r\n")
    assert recorded not in check._sha256_variants(f)


def test_inputs_are_recorded(results):
    inp = results["inputs"]
    assert inp["signatures_json_sha256"] == study.sha256_bytes(study.SIGNATURES_JSON.read_bytes())
    assert len(inp["entries"]) == 14
    assert sorted(inp["excluded"]) == sorted(C.EXPECTED_EXCLUDED)
    assert inp["n_ref"] == pytest.approx(2.357449324570265, rel=1e-9)


def test_pair_sets_are_complete_and_exclusions_never_compared(results):
    ids = [e["entry_id"] for e in results["inputs"]["entries"]]
    n_bh = sum(1 for p in results["pairs"].values() if p["set"] == "ECO_BH")
    n_eco = sum(1 for p in results["pairs"].values() if p["set"] == "ECO_ECO")
    assert (n_bh, n_eco) == (14, 91) and len(results["residual_pairs"]) == 91
    for p in list(results["pairs"].values()) + list(results["residual_pairs"].values()):
        assert p["a"] in ids and (p["b"] is None or p["b"] in ids)
    body = json.dumps({k: v for k, v in results.items() if k != "inputs"})
    for x in C.EXPECTED_EXCLUDED:
        assert x not in body


def test_uncertainty_records_have_every_term_and_undecided_ones_carry_no_decision(results):
    """Every term is assessed (no REFINEMENT_ONLY); a record whose refinement ladder the stage-3 rule leaves
    UNQUANTIFIED carries neither an uncertainty nor a decision."""
    tally = {}
    for p in results["pairs"].values():
        for k, c in p["stats"].items():
            if isinstance(c, dict):
                tally[c["b"]] = tally.get(c["b"], 0) + 1
                assert c["b"] in ("COMPLETE", "UNQUANTIFIED"), (k, c)
                if c["b"] == "UNQUANTIFIED":
                    assert "u" not in c and c.get("dec") is None, (k, c)
    assert tally == results["analysis"]["evidence"]["basis"]
    assert tally.get("UNQUANTIFIED", 0) < 0.02 * sum(tally.values())


def test_residual_comparisons_only_where_both_residuals_are_resolved(results):
    for pid, p in results["residual_pairs"].items():
        for k in p["stats"]:
            w, stat = k.split(":")[1], k.split(":")[2]
            if stat in study.RESIDUAL_ALWAYS:          # amplitude-sensitive: always defined
                continue
            assert p["gates"][w] == [True, True], (pid, k)


def test_analysis_is_recomputed_from_the_stored_records(results, signatures):
    clean = lambda x: json.loads(study.dumps(x))
    base = {k: v for k, v in results.items() if k != "analysis"}
    assert clean(analysis.analyse(clean(base), None, signatures)) == results["analysis"]


def test_qh_prompt_is_unresolved_against_the_bh(results):
    """Physics sanity: the QH record is the BH plus a stored correction that vanishes before the delayed packet."""
    for e in results["inputs"]["entries"]:
        if e["model"] != "QH":
            continue
        s = results["pairs"][f"ECO_BH|{e['entry_id']}|BH"]["stats"]
        assert s["w:P:D_SC"]["dec"] == "UNRESOLVED" and s["w:R:D_SC"]["dec"] == "UNRESOLVED"
        assert s["w:L:D_SC"]["dec"] == "RESOLVED"


# the RESULTS.md Kendall table: row label -> the view compared with D_SC(F)
KENDALL_ROWS = {"M_SC(F)": "M_SC:F", "M_τφ(F)": "M_tauphi:F", "n60 M_τφ(F)": "n60:M_tauphi:F",
                "n200 M_τφ(F)": "n200:M_tauphi:F", "M_τφ(L)": "M_tauphi:L", "D_SC(L)": "D_SC:L", "M_PA(L)": "M_PA:L"}


def _kendall_table(text: str) -> dict:
    lines = text.splitlines()
    i = next(k for k, s in enumerate(lines) if s.startswith("| Ranking compared with D_SC(F) | Kendall τ |"))
    out = {}
    for s in lines[i + 2:]:
        if not s.startswith("|"):
            break
        lab, v = [x.strip() for x in s.strip("|").split("|")]
        out[lab] = v
    j = i - 1                                   # the paragraph that introduces the table, however it is wrapped
    while j > 0 and not lines[j - 1].strip():
        j -= 1
    k = j
    while k > 0 and lines[k - 1].strip():
        k -= 1
    return out, " ".join(lines[k:j])


def test_kendall_rankings_cover_the_91_eco_eco_pairs_and_every_document_says_so(results):
    """Regression (review of 424742f): the code ranks the 91 ECO-ECO pairs while the text said 105.  The population
    is recorded with the values, the RESULTS.md table repeats the stored values at its printed precision, and no
    statement about the Kendall rankings in RESULTS.md, README.md or the walkthrough counts 105 pairs.  (A paragraph
    that mentions the rankings may quote another 105, such as the quality-factor difference of 105 %.)"""
    import re
    from eco_distinguish.analysis import _kendall, val, views
    order = results["analysis"]["ordering"]
    pop = order["kendall_population"]
    assert pop["set"] == "ECO_ECO" and pop["n_pairs"] == 91 and set(pop["n_used"].values()) == {91}
    vw, pairs = views(), results["pairs"]
    eco = [p for p in pairs.values() if p["set"] == "ECO_ECO"]
    every = list(pairs.values())
    tau = lambda ps, la, lb: _kendall([val(p["stats"], vw[la]) for p in ps], [val(p["stats"], vw[lb]) for p in ps])
    stored = lambda x: json.loads(study.dumps(x))           # the run stores 10 significant digits
    assert stored(tau(eco, "D_SC:F", "M_PA:L")) == order["kendall"]["D_SC:F|M_PA:L"]
    assert stored(tau(every, "D_SC:F", "M_PA:L")) != order["kendall"]["D_SC:F|M_PA:L"]   # the population matters
    table, intro = _kendall_table((study.STAGE_DIR / "RESULTS.md").read_text(encoding="utf8"))
    assert "91 ECO–ECO pairs" in intro and set(table) == set(KENDALL_ROWS)
    for lab, printed in table.items():
        stored = order["kendall"][f"D_SC:F|{KENDALL_ROWS[lab]}"]
        digits = len(printed.split(".")[1])
        assert float(printed) == round(stored, digits), (lab, printed, stored)
    nb = json.loads((study.STAGE_DIR / "walkthrough.ipynb").read_text(encoding="utf8"))
    texts = [(study.STAGE_DIR / n).read_text(encoding="utf8") for n in ("RESULTS.md", "README.md")]
    texts += ["".join(c["source"]) for c in nb["cells"]]
    for text in texts:
        for para in text.replace("\r\n", "\n").split("\n\n"):
            if "Kendall" in para:
                assert not re.search(r"\b105\s+(ECO|pairs)", para), para[:200]


def test_the_late_bh_share_and_the_qh_correction_share_are_attributed_correctly(results):
    """Regression: 1.8e-4 is the BH's own late-window share of its F-window norm^2; the QH correction carries about
    1.2e-6 of the BH's F-window norm^2.  The README states each with its own attribution."""
    q = results["analysis"]["qh_prompt"]["entries"]
    for eid, row in q.items():
        assert row["w"]["bh_norm_share_L"] == pytest.approx(1.7736e-4, rel=1e-3)
        assert 1e-7 < row["w"]["residual_over_bh_norm_sq_F"] < 1e-5
    readme = (study.STAGE_DIR / "README.md").read_text(encoding="utf8").replace("\r\n", "\n")
    finding = next(p for p in readme.split("\n\n") if p.lstrip().startswith("1. **QH"))
    assert "1.8×10^-4" in finding and "QH equals the BH" not in finding
    assert "late correction carrying 1.8" not in finding


def test_mass_fits_use_the_corrected_definition(results, e0):
    """Every unknown-mass fit (METHOD.md sec. 5): the declared settings and pairs; the stored records obey the rules
    the checker enforces; records carry the section-7 evidence bases, and an incomplete one names what is missing."""
    clean = lambda x: json.loads(study.dumps(x))
    assert results["mass_settings"] == clean(study.mass_settings_doc())
    assert list(results["mass_fit"]) == [j["id"] for j in study.mass_jobs(results, e0)]
    assert len(results["mass_fit"]) == 26
    assert check.mass_static(results) == []
    for pid, r in results["mass_fit"].items():
        for k, c in list(r["stats"].items()) + [(f"gap_{l['label']}", l.get("gap")) for l in r["labels"][1:]]:
            if not isinstance(c, dict):
                continue
            assert c["b"] in ("COMPLETE", "REFINEMENT_ONLY", "UNQUANTIFIED"), (pid, k, c)
            if c["b"] == "REFINEMENT_ONLY":
                assert c.get("missing"), (pid, k, c)
            if c["b"] == "UNQUANTIFIED":
                assert "u" not in c and c.get("dec") is None
        assert r["stability"]["state"] in ("STABLE", "SWITCHES", "UNDECIDED", "SINGLE")
        assert r["location"]["state"] in ("INTERIOR_IDENTIFIED", "INTERIOR_UNRESOLVED", "BOUNDARY")
        assert r["mark_check"]["state"] in ("PASS", "INCOMPLETE")
        assert sorted(r["grid"], key=int) == [str(x) for x in mf.GRID_LEVELS]
    t = results["analysis"]["mass_fit"]["tallies"]
    assert all(sum(v.values()) == 26 for k, v in t.items() if k != "within_one_step_all")


def test_every_mass_record_carries_its_comparison_grid_term(results):
    """The comparison-grid study (METHOD.md sec. 5): every record with an uncertainty carries the grid state and either
    its term or the name 'grid' among its missing terms; a CONVERGED term is SAFETY_3LEVEL (16/15) |S(h/4) - S(h)|
    plus the bridge's excess, from the stored levels."""
    n = 0
    for pid, r in results["mass_fit"].items():
        for k, c in r["stats"].items():
            if not isinstance(c, dict) or c.get("u") is None:
                continue
            assert "gs" in c and (c.get("u_grid") is not None or "grid" in c.get("missing", [])), (pid, k)
            g = r["detail"][k]["grid"]
            if c["gs"] == "CONVERGED" and abs(g["p_obs"] - 2.0) < 1e-3:
                lv = c["gl"]
                want = 1.25 * (16.0 / 15.0) * abs(lv[2] - lv[0]) + g["bridge_excess"]
                # the stored levels are rounded to 10 significant digits (check.STORED_REL), which a small
                # difference of large values (a phase) feels
                rounding = 1.25 * (16.0 / 15.0) * 2 * check.STORED_REL * (abs(lv[0]) + abs(lv[2]))
                assert c["u_grid"] == pytest.approx(want, rel=1e-3, abs=rounding + 1e-15), (pid, k)
                n += 1
    assert n > 0


def test_a_recomputed_term_is_compared_within_the_resolution_of_its_statistic(results):
    """A grid term of a flat valley's optimum moves with the BLAS summation order.  The stored single-threaded record of
    QH 10^8 vs BH against the grid terms that a recomputation with eight BLAS threads gave: they differ beyond 10^-6 of
    themselves but by a fraction of their statistic's resolution, while a real change is still caught."""
    r = results["mass_fit"]["ECO_BH|qh-EplM-1e+08-E0|BH"]
    eight = {"w:Lu:tau": 2.5623293101300255e-08, "w:Lu:mu": 1.3926489591161348e-10,
             "w:Lu:phi": 8.868349018105922e-10}
    for key, new in eight.items():
        c = r["stats"][key]
        res = check._resolution(r, key, c["v"])
        assert not check._close_term(c["u_grid"], new, 0.0), key                # beyond the relative rule alone
        assert check._close_term(c["u_grid"], new, res), key
        assert abs(new - c["u_grid"]) < 0.5 * res, key                         # within half a resolution
        assert not check._close_term(c["u_grid"], c["u_grid"] + 17 * res, res), key   # beyond the allowance
    # the scales: a delay or a phase near zero by the extent of its domain, mu and the masses by their value
    tau = r["stats"]["w:Lu:tau"]
    assert abs(tau["v"]) < 0.01
    res_tau = check._resolution(r, "w:Lu:tau", tau["v"])
    assert res_tau == pytest.approx(C.ROUNDOFF_REL * C.MASS_FIT["tau_max"])
    assert not check._close_term(tau["u_grid"], tau["u_grid"] * 1.01, res_tau)     # a 1 % change is caught
    phi1 = r["stats"]["w:Lu:phi_1"]["v"]                                         # the phase at mu = 1
    assert abs(phi1) < 1e-3 and check._resolution(r, "w:Lu:phi_1", phi1) >= C.ROUNDOFF_REL * 3.14159
    assert check._resolution(r, "w:Lu:mu", r["stats"]["w:Lu:mu"]["v"]) == pytest.approx(C.ROUNDOFF_REL, rel=1e-4)
    m, g = r["stats"]["w:Lu:M_fit"], r["detail"]["w:Lu:M_fit"]["grid"]
    res_m = check._resolution(r, "w:Lu:M_fit", m["v"])
    assert res_m == max(g["floor"], C.ROUNDOFF_REL * max(abs(x) for x in g["levels"] + [m["v"]]))
    assert not check._close_term(m["u_grid"], m["u_grid"] * (1 + 1e-4), res_m)     # 10^-4 of M_fit's term
    # without grid evidence the value's own scale remains, and a missing term matches only a missing term
    assert check._resolution({}, "w:Lu:M_fit", 0.18) == pytest.approx(1.8e-13)
    assert check._close_term(None, None) and not check._close_term(None, 1e-9) and not check._close_term(1e-9, None)


def test_the_command_line_runs_its_workers_with_single_threaded_blas_unless_set(monkeypatch):
    from eco_distinguish import __main__ as cli
    monkeypatch.delenv("OPENBLAS_NUM_THREADS", raising=False)
    monkeypatch.delenv("MKL_NUM_THREADS", raising=False)
    monkeypatch.setenv("OMP_NUM_THREADS", "4")
    assert cli.pin_worker_threads() == {"OMP_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}


def test_mass_variants_cover_every_fit(results):
    """The question variants and controls of METHOD.md sec. 8 for each of the 26 pairs, each in the domain."""
    mv = results["mass_variants"]
    names = sorted(study.mass_question_variants())
    assert sorted(mv["settings"]) == names and sorted(mv["pairs"]) == sorted(results["mass_fit"])
    for pid, rows in mv["pairs"].items():
        assert sorted(rows) == names
        for name, row in rows.items():
            if row.get("state") == "UNSUPPORTED":
                continue
            assert C.MASS_FIT["mu_lo"] <= row["mu"] <= C.MASS_FIT["mu_hi"], (pid, name)


def _first_eco_eco(doc):
    return next(pid for pid in doc["mass_fit"] if pid.startswith("ECO_ECO"))


def _flip(c, key="dec"):
    c[key] = "UNRESOLVED" if c.get(key) == "RESOLVED" else "RESOLVED"


TAMPER = {
    "fit above mu = 1": lambda d, p: d["mass_fit"][p]["stats"]["w:Lu:M_fit"].update(
        v=d["mass_fit"][p]["stats"]["w:Lu:M_1"]["v"] + 0.1),
    "difference not of the stored values": lambda d, p: d["mass_fit"][p]["stats"]["w:Lu:dM_1"].update(
        v=d["mass_fit"][p]["stats"]["w:Lu:dM_1"]["v"] * 1.5 + 1e-6),
    "boundary flag": lambda d, p: d["mass_fit"][p]["stats"].update(
        {"w:Lu:boundary_tau": 1.0 - d["mass_fit"][p]["stats"]["w:Lu:boundary_tau"]}),
    "decision": lambda d, p: _flip(d["mass_fit"][p]["stats"]["w:Lu:M_fit"]),
    "stability state": lambda d, p: d["mass_fit"][p]["stability"].update(
        state="SWITCHES" if d["mass_fit"][p]["stability"]["state"] != "SWITCHES" else "STABLE"),
    "label order": lambda d, p: d["mass_fit"][p]["labels"][0].update(M=d["mass_fit"][p]["labels"][-1]["M"] + 1.0),
    "support": lambda d, p: d["mass_support"]["settings"]["production"].update(window_end_cap=398.0),
    "variant displacement flag": lambda d, p: d["mass_variants"]["pairs"][p]["start200"].update(
        within_one_step=not d["mass_variants"]["pairs"][p]["start200"]["within_one_step"]),
    "variant mapped delay": lambda d, p: d["mass_variants"]["pairs"][p]["prompt_clock"].update(
        tau_production_coordinates=d["mass_variants"]["pairs"][p]["prompt_clock"]["tau_production_coordinates"] + 1e-5),
    "variant mapped ratio": lambda d, p: d["mass_variants"]["pairs"][p]["swap"].update(
        mu_production_coordinates=d["mass_variants"]["pairs"][p]["swap"]["mu_production_coordinates"] * (1 + 1e-7)),
    "numerical term dropped": lambda d, p: d["mass_fit"][p]["stats"]["w:Lu:M_fit"].pop("u_num"),
    "numerical check dropped": lambda d, p: d["mass_fit"][p]["checks"].pop("start_minus"),
    "numerical check value": lambda d, p: d["mass_fit"][p]["checks"]["start_plus"].update(
        M_fit=d["mass_fit"][p]["checks"]["start_plus"]["M_fit"] + 1e-6),
    "optimizer floor": lambda d, p: d["mass_fit"][p]["detail"]["w:Lu:M_fit"]["grid"].update(
        floor=(d["mass_fit"][p]["detail"]["w:Lu:M_fit"]["grid"]["floor"] or 0.0) + 1e-6),
    "grid term dropped": lambda d, p: d["mass_fit"][p]["stats"]["w:Lu:M_fit"].pop("u_grid"),
    "grid evidence dropped": lambda d, p: d["mass_fit"][p]["detail"]["w:Lu:M_fit"].pop("grid"),
    "grid level dropped": lambda d, p: d["mass_fit"][p]["grid"].pop("4"),
    "grid state": lambda d, p: d["mass_fit"][p]["stats"]["w:Lu:M_fit"].update(gs="ROUNDOFF"),
    "grid difference": lambda d, p: d["mass_fit"][p]["detail"]["w:Lu:M_fit"]["grid"]["d"].__setitem__(
        1, d["mass_fit"][p]["detail"]["w:Lu:M_fit"]["grid"]["d"][1] * 3.0),
    "uncertainty altered": lambda d, p: d["mass_fit"][p]["stats"]["w:Lu:M_fit"].update(
        u=d["mass_fit"][p]["stats"]["w:Lu:M_fit"]["u"] * 0.5),
    "decision omitted": lambda d, p: d["mass_fit"][p]["stats"]["w:Lu:dM_1"].pop("dec"),
    "mark rows missing": lambda d, p: d["mass_fit"][p]["mark_check"]["by_mark"].pop("1"),
    "mark state": lambda d, p: d["mass_fit"][p]["mark_check"].update(state="FAIL"),
    "label counts": lambda d, p: d["mass_fit"][p]["stability"]["label0_states"].update(
        MATCHED=d["mass_fit"][p]["stability"]["label0_states"]["MATCHED"] - 1),
    "deeper minimum on a grid level": lambda d, p: d["mass_fit"][p]["grid"]["4"].update(n_deeper=1),
    "lower margin on a grid level": lambda d, p: d["mass_fit"][p]["grid"]["2"].update(margin=-0.5),
    "false identification": lambda d, p: _identify_falsely(d["mass_fit"][_boundary_fit(d)]),
    "location class": lambda d, p: d["mass_fit"][p]["location"].update(
        state="INTERIOR_IDENTIFIED" if d["mass_fit"][p]["location"]["state"] != "INTERIOR_IDENTIFIED"
        else "BOUNDARY"),
    "identifiability allowance": lambda d, p: d["mass_fit"][p]["identifiability"].update(
        delta=d["mass_fit"][p]["identifiability"]["delta"] * 2.0),
}


def _boundary_fit(doc):
    return next(pid for pid, r in doc["mass_fit"].items() if r["location"]["state"] == "BOUNDARY")


def _identify_falsely(r):
    r["identifiability"]["identified"] = True
    r["location"]["state"] = "INTERIOR_IDENTIFIED"


@pytest.mark.parametrize("name", sorted(TAMPER))
def test_the_mass_rules_catch_a_tampered_record(results, name):
    """Negative checks: each rule of check.mass_static fails on a copy of the stored results with one value changed."""
    import copy
    doc = copy.deepcopy(results)
    TAMPER[name](doc, _first_eco_eco(doc))
    assert check.mass_static(doc), name
