"""Tri-state BH-likeness read by the atlas, the controls categories and the figures.

A component whose BH-likeness is not decided (bh_qnm_like_state LEVEL_DEPENDENT: within the acceptance of the
Schwarzschild n = 0 mode on some refinement level and not on another; or UNQUANTIFIED: an unknown term or missing levels
leave it open) is neither the subtracted mode nor an object component, unless a verified pole identifies it
(cavity_pole True).  A statement it could change decides nothing:
GS-1's dominant late object component, CTL-1's object poles, and the BS's only late component in a control.  BS-1's
numbers label it, and fig2 draws it as its own kind.  A decided state (WITHIN, BEYOND) is read as before."""
from matplotlib.lines import Line2D

import test_closure_atlas as ta
import test_closure_figures as tf
from eco_atlas import figures
from eco_atlas.atlas import COMPLETE, FAIL, PASS, UNQUANTIFIED, UNT
from eco_signatures import evidence
from test_closure_atlas import cat  # noqa: F401 (fixture)
from test_closure_figures import fresh, out  # noqa: F401 (fixtures)

LD = evidence.LEVEL_DEPENDENT
DOM = "GS M/a=0.47: the dominant late object component"
NEAR_BH = [0.3737, -0.0890]


def test_gs1_dominant_candidate_with_undecided_bh_likeness(cat):
    sig = ta.make_sig()
    s = sig["entries"]["gs-compactness-0.47-E0"]
    assert ta.one(ta.run(sig)["GS-1"], DOM)["status"] == PASS
    big = ta.comp((0.6, -0.05), amp=0.5)            # the largest candidate, matched to no verified pole
    s["ringing"]["stable_components"].append(big)
    assert ta.one(ta.run(sig)["GS-1"], DOM)["status"] == FAIL      # decided: an unmatched dominant object component
    big["bh_qnm_like_state"] = evidence.BEYOND
    assert ta.one(ta.run(sig)["GS-1"], DOM)["status"] == FAIL
    big["bh_qnm_like_state"] = LD                    # it may be the subtracted BH mode: which one dominates is open
    cl = ta.one(ta.run(sig)["GS-1"], DOM)
    assert (cl["status"], cl["basis"]) == (UNT, UNQUANTIFIED) and "BH-likeness is not decided" in cl["clause"]
    assert cl["value"] == {"omega": [0.6, -0.05], "bh_qnm_like_state": LD}
    big["bh_qnm_like_state"] = UNQUANTIFIED          # an unknown term leaves it open as well: never read as an object
    cl = ta.one(ta.run(sig)["GS-1"], DOM)
    assert (cl["status"], cl["value"]) == (UNT, {"omega": [0.6, -0.05], "bh_qnm_like_state": UNQUANTIFIED})
    big["bh_qnm_like_state"] = LD
    big["cavity_pole"] = True                        # a verified pole identifies it: decided as an object component
    assert ta.one(ta.run(sig)["GS-1"], DOM)["status"] == FAIL
    # an undecided candidate that is not the largest changes nothing: the dominant component is decided either way
    big.update(cavity_pole=None, amplitude_at_start_over_A_ref=1e-4)
    assert ta.one(ta.run(sig)["GS-1"], DOM)["status"] == PASS


def test_ctl1_object_poles_with_an_undecided_component(cat):
    sig = ta.make_sig()
    ctl = ta.controls_file(sig)
    assert not ta.clauses(ta.run(sig, {"controls": ctl})["CTL-1"], "identified as the subtracted")
    # a new control component that may be an object pole on some refinement levels
    ctl["rows"]["GS@S5"]["new_in_control"] = [{"control": NEAR_BH, "category": "bh_likeness_undecided",
                                               "state": "NEW"}]
    c = ta.run(sig, {"controls": ctl})["CTL-1"]
    cl = ta.one(c, "GS@S5: every oscillatory late component is identified")
    assert (cl["status"], cl["basis"], cl["value"]) == (UNT, UNQUANTIFIED, [["control", NEAR_BH]])
    assert ta.run(sig, {"controls": ta.controls_file(sig)})["CTL-1"]["status"] == "ESTABLISHED_REFINEMENT_ONLY"
    assert c["status"] == "UNDETERMINED"                                   # established no longer
    # an E0 component and its matched control partner, both undecided: listed, no comparison read from them
    ctl = ta.controls_file(sig)
    ctl["rows"]["WH@O120"]["poles"].append({"e0": NEAR_BH, "control": NEAR_BH, "category": "bh_likeness_undecided",
                                            "control_category": "bh_likeness_undecided", "state": "UNCHANGED"})
    c = ta.run(sig, {"controls": ctl})["CTL-1"]
    cl = ta.one(c, "WH@O120: every oscillatory late component is identified")
    assert cl["status"] == UNT and [x[0] for x in cl["value"]] == ["e0", "control"]
    assert not ta.clauses(c, f"WH@O120: object pole {NEAR_BH[0]:.5f}")             # no pole clause read from it
    assert c["numbers"]["WH@O120"]["bh_likeness_undecided"] == [[NEAR_BH, NEAR_BH, "UNCHANGED"]]


def test_ctl1_bs_only_component_with_an_undecided_component(cat):
    sig = ta.make_sig()
    only = "BS@S3: the only oscillatory"
    ctl = ta.controls_file(sig)
    assert ta.one(ta.run(sig, {"controls": ctl})["CTL-1"], only)["status"] == PASS
    ctl["rows"]["BS@S3"]["new_in_control"] = [{"control": NEAR_BH, "category": "bh_likeness_undecided", "state": "NEW"}]
    cl = ta.one(ta.run(sig, {"controls": ctl})["CTL-1"], only)
    assert (cl["status"], cl["value"]) == (UNT, [NEAR_BH]) and "BH-likeness is not decided" in cl["clause"]
    # the subtracted mode's own control partner undecided: the subtracted mode is not shown to be the only one
    ctl = ta.controls_file(sig)
    ctl["rows"]["BS@S3"]["poles"][0]["control_category"] = "bh_likeness_undecided"
    assert ta.one(ta.run(sig, {"controls": ctl})["CTL-1"], only)["status"] == UNT
    # a decisive other component still fails, whatever the undecided ones
    ctl["rows"]["BS@S3"]["control_floor_L"] = {"state": COMPLETE}
    ctl["rows"]["BS@S3"]["new_in_control"] = [{"control": [0.6, -0.02], "category": "other_component", "state": "NEW"}]
    assert ta.one(ta.run(sig, {"controls": ctl})["CTL-1"], only)["status"] == FAIL


def test_bs1_labels_an_undecided_late_component(cat):
    sig = ta.make_sig()
    s = sig["entries"][ta.BS_ID]
    s["ringing"]["stable_components"] += [ta.comp((0.40, -0.09), amp=1e-3, bh_qnm_like_state=LD),
                                          ta.comp((0.45, -0.09), amp=1e-3, bh_qnm_like_state=evidence.BEYOND),
                                          ta.comp((0.42, -0.09), amp=1e-3, bh_qnm_like_state=UNQUANTIFIED)]
    labels = [x[1] for x in ta.run(sig)["BS-1"]["numbers"][ta.BS_ID]["late_components"]]
    # an UNQUANTIFIED BH-likeness (an unknown term) is undecided too, never 'other'
    assert labels == ["BH n=0", "BH-likeness not decided", "other", "BH-likeness not decided"]


def test_component_kind_bh_likeness_undecided():
    k = figures.component_kind
    c = tf._comp(complex(*NEAR_BH), unlisted=True, cavity_pole=None, bh_qnm_like_state=LD,
                 root_check={"state": "NOT_CONFIRMED"})
    assert k(c) == "bh_likeness_undecided"
    assert k({**c, "cavity_pole": True}) == "unlisted_confirmed"           # a confirmed root identifies it
    assert k({**c, "bh_qnm_like_state": evidence.BEYOND}) == "unlisted_undecided"
    assert k({**c, "bh_qnm_like_state": evidence.UNQUANTIFIED}) == "bh_likeness_undecided"     # an unknown term
    assert k({**c, "unlisted": False, "cavity_pole": False}) == "bh_likeness_undecided"    # a BS component
    assert k({**c, "bh_qnm_like": True, "bh_qnm_like_state": evidence.WITHIN}) == "bh_like"
    assert k({**c, "non_oscillatory": True}) == "tail"
    assert len({v[:2] for v in figures.KIND.values()}) == len(figures.KIND)


def test_fig2_draws_an_undecided_component_as_its_own_kind(out, fresh):
    sig = tf.make_sig()
    ring = sig["entries"]["gs-a"]["ringing"]
    ring["stable_components"].append(tf._comp(complex(*NEAR_BH), unlisted=True, cavity_pole=None,
                                              bh_qnm_like_state=LD, root_check={"state": "NOT_CONFIRMED"}))
    figures.fig_modes(tf.make_lib(), sig)
    fig = out.saved["fig2_modes_complex_plane.png"]
    kinds = {ln.get_gid().split(":")[-1]: ln for ln in tf.by_gid(fig, "component:gs-a", Line2D)}
    ln = kinds["bh_likeness_undecided"]
    assert (ln.get_marker(), ln.get_fillstyle()) == figures.KIND["bh_likeness_undecided"][:2]
    txt = tf.joined(fig)
    assert " ".join(figures.KIND["bh_likeness_undecided"][3].split()) in txt
    assert "neither the subtracted mode nor an object pole, decides nothing" in txt and "absent" not in txt.lower()
    ld = figures.STATUS["fig2_modes_complex_plane.png"]["level_dependent"]
    assert sum(x.endswith(": BH-likeness LEVEL_DEPENDENT") for x in ld) == 1


def test_fig2_root_check_note_states_the_terms_the_decision_used(out, fresh):
    """A ROOT_FOUND_LEVEL_DEPENDENT row is decided on the levels with the component's method + controls (without the
    controls on a REFINEMENT_ONLY row) + the root's sigma_num (rootcheck.decide_part): the note states that sum, not
    component_sigma (unknown on a REFINEMENT_ONLY row, and without the root's term)."""
    rc = {"state": "ROOT_FOUND_LEVEL_DEPENDENT", "root": [0.7301, -0.09], "refinement_mode": ["LEVELS", "ESTIMATE"],
          "basis": "REFINEMENT_ONLY", "component_sigma": [None, None], "component_sigma_known_terms": [2e-7, 3e-7],
          "root_sigma_num": 1e-8, "level_differences": {"re": [1e-4, 1e-8, 1e-8], "im": None}}
    assert figures.root_other_terms(rc) == [2.1e-7, 3.1e-7]
    assert figures.root_other_terms({**rc, "basis": "COMPLETE", "component_sigma": [4e-7, 5e-7]}) == [4.1e-7, 5.1e-7]
    assert figures.root_other_terms({**rc, "root_sigma_num": None}) == [None, None]
    sig = tf.make_sig()
    ring = sig["entries"]["gs-a"]["ringing"]
    ring["stable_components"].append(tf._comp(0.73 - 0.09j, unlisted=True, cavity_pole=None, root_check=rc))
    figures.fig_modes(tf.make_lib(), sig)
    txt = tf.joined(out.saved["fig2_modes_complex_plane.png"])
    assert "Re level differences 0.0001/1e-08/1e-08 (other terms 2.1e-07)" in txt


def test_levels_note_counts_the_comparisons_decided_on_the_levels():
    """GS-1, WH-1 and UNL-1 say 'within K sigma'; for a comparison on a NON_ASYMPTOTIC ladder that holds on every
    refinement level against the other terms alone, and the statement says for how many comparisons."""
    from eco_atlas.atlas import _levels_note
    est, lv = {"refinement_mode": ["ESTIMATE", "ESTIMATE"]}, {"refinement_mode": ["LEVELS", "ESTIMATE"]}
    assert _levels_note([est, est]) == "" and _levels_note([]) == ""
    note = _levels_note([est, lv, est])
    assert note.startswith(" (1 of 3 comparisons: on each of the three refinement levels against the other terms alone")
    assert "descriptive" in note
    assert _levels_note([{"refinement_mode": None}]) == ""            # an older layout: no mode, no note


def test_wh1_and_unl1_statements_state_the_levels_comparisons(cat):
    sig = ta.make_sig()
    st = ta.run(sig)["WH-1"]["statement"]
    assert "on each of the three refinement levels" not in st
    wh = next(s for s in sig["entries"].values() if s["model"] == "WH" and s.get("usable_for_claims"))
    row = next(m for m in wh["ringing"]["mode_comparison"] if m.get("state") == "CONSISTENT")
    row["refinement_mode"] = ["LEVELS", "ESTIMATE"]
    row["level_differences"] = {"re": [0.0, 0.0, 0.0], "im": None}
    c = ta.run(sig)["WH-1"]
    assert "comparisons: on each of the three refinement levels against the other terms alone" in c["statement"]
