"""The studies of the corrected WH throat (RESULTS.md section 14): the parity test at pole level (parity.py), the
dominant WH pole between the sampled throats (dominance.py, whrecord.py) and the C* locator, which tracks the GS pole
from 0.47 in either direction.  None of these tests needs the raw runs: they test the rules on constructed inputs and
read the stored results.  The recomputations from the census and from the raw block roots are part of
``python -m eco_distinguish check`` and ``check --raw``."""
import cmath
import copy
import json
import math

import pytest

from eco_distinguish import cstar, dominance as dm, parity, whrecord as wr


@pytest.fixture(scope="module")
def par():
    assert parity.OUT_FILE.exists(), "results/parity.json is missing: python -m eco_distinguish parity"
    return json.loads(parity.OUT_FILE.read_text(encoding="utf8"))


@pytest.fixture(scope="module")
def dom():
    assert dm.OUT_FILE.exists(), "results/dominance.json is missing: python -m eco_distinguish dominance"
    return json.loads(dm.OUT_FILE.read_text(encoding="utf8"))


def matched(par):
    return [p for p in par["poles"] if p.get("match")]


# ------------------------------------------------------------------------------------------- parity: the rules
def test_verdicts_follow_the_declared_rules():
    t, u = parity.TAU, 1e-9
    assert parity.verdicts("WH-odd-1", "odd", 0.5 * t, u) == {"R1": "CONSISTENT", "R2": "CONSISTENT"}
    assert parity.verdicts("WH-odd-1", "odd", -2 * t, u) == {"R1": "INCONSISTENT", "R2": "INCONSISTENT"}
    assert parity.verdicts("WH-odd-3", "odd", 0.5 * t, u) == {"R1": "CONSISTENT", "R2": "INCONSISTENT"}
    assert parity.verdicts("WH-odd-3", "odd", 5 * t, u) == {"R1": "INCONSISTENT", "R2": "CONSISTENT"}
    assert parity.verdicts("WH-even-2", "even", -5 * t, u) == {"R1": "CONSISTENT", "R2": "CONSISTENT"}
    assert parity.verdicts("WH-even-2", "even", 0.5 * t, u) == {"R1": "INCONSISTENT", "R2": "INCONSISTENT"}


def test_a_pole_near_tau_or_without_a_spread_is_undecided():
    t = parity.TAU
    undecided = {"R1": "UNDECIDED", "R2": "UNDECIDED"}
    assert parity.verdicts("WH-odd-1", "odd", t - 2e-6, 1e-6) == undecided          # within 3 u of tau
    assert parity.verdicts("WH-even-2", "even", -(t + 2.9e-6), 1e-6) == undecided
    assert parity.verdicts("WH-odd-1", "odd", 0.5 * t, None) == undecided           # no usable spread
    assert parity.verdicts("WH-odd-1", "odd", t - 4e-6, 1e-6)["R2"] == "CONSISTENT"  # beyond 3 u


def test_census_contour_angle():
    """The census's angle: the default 0.65 rad while -arg w <= 0.30, then rotated 0.35 rad past the root, at most
    1.56 rad."""
    assert parity.census_angle(complex(1.0, -0.1)) == parity.DEFAULT_ANGLE
    assert parity.census_angle(cmath.rect(1.0, -0.29)) == parity.DEFAULT_ANGLE
    assert parity.census_angle(cmath.rect(1.0, -0.5)) == pytest.approx(0.85, abs=1e-15)
    assert parity.census_angle(cmath.rect(1.0, -1.4)) == 1.56


def test_grid_holds_the_sampled_throats_and_r0_inverts_x():
    xs = parity.grid()
    assert xs == sorted(set(xs)) and len(xs) == parity.GRID_POINTS + len(parity.GRID_EXTRA)
    assert xs[0] == parity.GRID_START and parity.r0_of(xs[-1]) == 2.5
    for r in parity.CENSUS_RADII:
        assert parity._x(r) in xs and parity.r0_of(parity._x(r)) == r     # as the census writes it
    assert all(abs(parity.r0_of(x) - 2.0 - x) < 1e-12 for x in xs)


# ------------------------------------------------------------------------------------- parity: the stored result
def test_stored_verdicts_are_the_rules_applied_to_the_stored_offsets(par):
    m = matched(par)
    assert len(m) == par["summary"]["matched"] == 270
    for p in m:
        assert p["match"]["verdict"] == parity.verdicts(p["name"], p["parity"], p["match"]["delta"],
                                                        p["match"]["u_delta"]), (p["name"], p["r0_over_M"])
    for rule in ("R1", "R2"):
        counts = {s: sum(p["match"]["verdict"][rule] == s for p in m) for s in ("CONSISTENT", "INCONSISTENT",
                                                                                  "UNDECIDED")}
        assert counts == par["summary"]["rules"][rule]["counts"]
    assert par["summary"]["rules"]["R2"]["state"] != par["summary"]["rules"]["R1"]["state"] == "DOES_NOT_HOLD"


def test_the_range_of_tau_for_which_R2_holds(par):
    """The root README's list of rules changed after a result was seen quotes this range: R2 holds for every tau with
    0.4323221 % < tau <= 2.5317894 %.  The lower end is WH-odd-1's largest offset, at the end of the grid."""
    m = matched(par)
    odd1 = [p for p in m if p["name"] == "WH-odd-1"]
    rest = [abs(p["match"]["delta"]) for p in m if p["name"] != "WH-odd-1"]
    lo_pole = max(odd1, key=lambda p: abs(p["match"]["delta"]))
    lo, hi = abs(lo_pole["match"]["delta"]), min(rest)
    assert lo < parity.TAU < hi
    assert (round(100 * lo, 7), round(100 * hi, 7)) == (0.4323221, 2.5317894)
    assert lo_pole["r0_over_M"] == parity.r0_of(parity.grid()[-1]) == 2.5


def test_compare_flags_a_changed_offset_and_nothing_else(par):
    assert parity.compare(par, par) == []
    bad = copy.deepcopy(par)
    p = next(p for p in bad["poles"] if p.get("match"))
    p["match"]["delta"] += 1e-6
    assert parity.compare(par, bad) == [f"{(p['x'], p['name'])}: matched point or delta"]


# ------------------------------------------------------------------------------------------------- dominance
def test_seven_throats_lie_on_the_parity_grid_between_the_sampled_ones(dom):
    th = wr.throats()
    assert [k for k, _ in th] == list(wr.GRID_K)
    on_grid = {parity.r0_of(x) for x in parity.grid()}                  # r0/M as results/parity.json writes it
    for _, r0 in th:
        assert r0 in on_grid and r0 not in parity.CENSUS_RADII
        assert parity.CENSUS_RADII[0] < r0 < parity.CENSUS_RADII[-1]
    new = [(row["k"], row["r0_over_M"]) for row in dom["throats"] if row["k"] is not None]
    assert new == th


def test_margin_without_a_runner_up():
    assert dm.margin({}, None) == {"state": "NO_RUNNER_UP"}


def test_summary_of_constructed_rows():
    rows = [{"r0_over_M": 2.0005, "dominant": {"name": "WH-even-4", "near": False}, "margin": {"state": "DECIDED"},
             "library_state": "ACCEPTED_V1", "usable_for_claims": True, "searches_stopped": []},
            {"r0_over_M": 2.02, "dominant": {"name": None, "near": None}, "margin": None,
             "library_state": "ACCEPTED_V1", "usable_for_claims": False,
             "searches_stopped": [{"component": [0.6, -0.2], "family": "odd"}]},
            {"r0_over_M": 2.05, "dominant": None, "margin": {"state": "UNDETERMINED"},
             "library_state": "INCONCLUSIVE", "usable_for_claims": True, "searches_stopped": []}]
    s = dm.summary(rows)
    assert [x["dominant"] for x in s["sequence"]] == ["WH-even-4", "UNNAMED", "NO_COMPONENT"]
    assert [x["supports_a_result"] for x in s["sequence"]] == [True, False, False]
    assert s["dominant_counts"] == {"NO_COMPONENT": 1, "UNNAMED": 1, "WH-even-4": 1}
    assert s["margin_states"] == {"DECIDED": 1, "None": 1, "UNDETERMINED": 1}
    assert s["near_at"] == [] and s["root_searches_stopped"] == [{"r0_over_M": 2.02, "component": [0.6, -0.2],
                                                                   "family": "odd"}]


def test_the_reading_recomputes_from_the_stored_records(dom):
    """The same comparison as check's: the reading at 11 throats from the stored records, signatures and parity
    file."""
    from eco_distinguish import cstar_record as cr
    again = json.loads(cr._dumps(dm.reread()))                          # written with every digit, as check reads it
    assert again["throats"] == dom["throats"] and again["summary"] == dom["summary"]


def test_the_one_stopped_search_names_neither_the_dominant_nor_the_runner_up(dom):
    stopped = dom["summary"]["root_searches_stopped"]
    assert len(stopped) == 1 and stopped[0]["r0_over_M"] == 2.001990535853
    s = stopped[0]
    assert math.hypot(*s["stopped_at"]) > wr.ROOT_SEARCH_BOUND
    row = next(r for r in dom["throats"] if r["r0_over_M"] == s["r0_over_M"])
    assert s["component"] not in (row["dominant"]["omega"], row["runner_up"]["omega"])


# --------------------------------------------------------------------------------------------------- whrecord
def test_bounded_root_check_stops_beyond_the_bound_and_is_unchanged_within_it():
    from eco_library import modes
    real = modes.wh_residual
    w_in = complex(0.4, -0.03)

    def original(model, value, comp):
        return {"state": "RAN", "value": modes.wh_residual(complex(*comp["omega"]), value, "odd")}
    check = wr.bounded_root_check(original)
    inside = check(wr.MODEL, 2.05, {"omega": [w_in.real, w_in.imag]})
    assert inside == {"state": "RAN", "value": real(w_in, 2.05, "odd")}
    out = check(wr.MODEL, 2.05, {"omega": [11.0, -0.5]})
    assert out["state"] == wr.SEARCH_STOPPED and out["family"] == "odd" and out["residual_evaluations"] == 1
    assert out["stopped_at"] == [11.0, -0.5] and out["bound_abs_M_omega"] == wr.ROOT_SEARCH_BOUND
    assert modes.wh_residual is real                                   # the library's function is restored

    seen = []
    other = wr.bounded_root_check(lambda model, value, comp: seen.append(modes.wh_residual is real) or "GS")
    assert other("GS", 0.47, {"omega": [11.0, -0.5]}) == "GS" and seen == [True]   # other models: unchanged


def test_stopped_searches_are_found_wherever_they_lie():
    stop = {"state": wr.SEARCH_STOPPED, "component": [1, 2], "family": "even", "stopped_at": [12, 0],
            "residual_evaluations": 3, "reason": "x"}
    sig = {"ringing": {"stable_components": [{"root_check": stop}, {"root_check": {"state": "CONFIRMED_POLE"}}]},
           "other": [[{"nested": stop}]]}
    found = wr.stopped_searches(sig)
    assert len(found) == 2 and all("reason" not in f for f in found)
    assert wr.stopped_searches({"root_check": {"state": wr.SEARCH_STOPPED}}) == []   # no stopping point: not one


def test_an_undeclared_difference_is_unexpected():
    assert wr.classify("modes/rows[0]/omega: something nobody declared") == "UNEXPECTED"


# ------------------------------------------------------------------------------------- C*: two directions
@pytest.fixture(scope="module", params=sorted(cstar.TARGETS))
def located(request):
    t = cstar.TARGETS[request.param]
    path = cstar.out_file(t)
    assert path.exists(), f"{path.name} is missing: python -m eco_distinguish cstar --target {t.key}"
    doc = json.loads(path.read_text(encoding="utf8"))
    assert cstar.target_of(doc) == t
    return doc


def test_the_track_runs_from_047_towards_the_target(located):
    tr, d = located["track"], located["method"]["direction"]
    cs, qs = [s["compactness"] for s in tr], [s["Q"] for s in tr]
    assert cs[0] == cstar.START and (len(tr) - 1) % cstar.BLOCK_STEPS == 0
    assert d == (1 if located["target"]["Q"] > qs[0] else -1)
    assert all((b - a) * d > 0 for a, b in zip(cs, cs[1:]))
    assert all((b - a) * d > 0 for a, b in zip(qs, qs[1:]))              # Q rises with M/a on this branch
    lo, hi = located["c_star"]["bracket"]
    assert lo < located["c_star"]["value"] < hi and min(cs) <= lo < hi <= max(cs)
    last = cs[-cstar.BLOCK_STEPS - 1:]                                   # bracketed only in the last block
    assert min(last) <= lo and hi <= max(last)


def test_the_winding_radius_stays_below_the_real_axis(located):
    """radius = min(0.02, 0.8 |Im omega|) at 0.47, at C* and at the track's end."""
    ws = [located["track"][0]["omega"], located["c_star"]["omega"], located["track"][-1]["omega"]]
    rows = located["branch_identity"]["winding"]
    assert [r["compactness"] for r in rows] == [cstar.START, located["c_star"]["value"],
                                                located["track"][-1]["compactness"]]
    for r, w in zip(rows, ws):
        assert r["radius"] == min(r["radius_requested"], cstar.WINDING_IM_FRACTION * abs(w[1]))
        assert r["radius"] < abs(w[1]) and r["count"] == 1


def test_both_directions_and_a_reduced_radius_occur():
    docs = [json.loads(cstar.out_file(t).read_text(encoding="utf8")) for t in cstar.TARGETS.values()]
    assert {d["method"]["direction"] for d in docs} == {1, -1}
    assert any(r["radius"] < r["radius_requested"] for d in docs for r in d["branch_identity"]["winding"])


def test_winding_of_a_function_with_a_pole_and_a_zero():
    def f(z):
        return (z - 0.1) / (z + 0.1)
    assert cstar.winding(f, 0.1, 0.05)["count"] == 1
    assert cstar.winding(f, -0.1, 0.05)["count"] == -1
    assert cstar.winding(f, 0.0, 0.5)["count"] == 0
