"""Closure-pass adversarial tests of figures.py (synthetic inputs in a temporary output folder; no library data
except one real-data smoke run of fig9 on the stored long QH record).

Each test feeds the case that used to slip through and checks the honest drawing: a targeted figure drawn from a
stale input (or left over from an earlier run), an unsupported packet drawn like a supported one, an unknown value
drawn as zero, "absent" said of a non-detection, controls categories mixed in one panel, and a figure function that
raises leaving its old file behind.  The closure-finish tests (end of the file) feed the evidence bases the drawing
used to drop: an extraction that is not OK drawn as a completed search, an A_thr on an incomplete floor drawn
unqualified, a positive finding on such a floor drawn as a finding, controls sub-states drawn alike, a
REFINEMENT_ONLY forward prediction drawn as plain PASS, a refinement-only time bar drawn solid, and unknown levels
dropped from a table; where the atlas decides the point, its own function is the oracle."""
import hashlib
import itertools
import json
from pathlib import Path
from types import SimpleNamespace

import matplotlib
import matplotlib.figure
matplotlib.use("Agg")
import numpy as np  # noqa: E402
import pytest  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import to_hex  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.text import Text  # noqa: E402

from eco_atlas import atlas, figures  # noqa: E402
from eco_atlas import paths as atlas_paths  # noqa: E402
from eco_signatures import paths, qh, qhlong, rules  # noqa: E402

# the numbers that make a long-QH packet's stored support flag (qhlong.analyse); atlas._qh_support reads them
SUP = {"local_support_state": "SUPPORTED", "present_in_all_constructions": True, "peak_over_local_uncertainty": 276.0,
       "local_uncertainty_at_peak_over_A_ref": {k: 1e-9 for k in ("refinement", "construction", "start", "independent",
                                                                  "interpolation", "noncausal_floor")}}

DT = 0.07


# ------------------------------------------------------------------------------------------------ synthetic inputs
def _packet(t, t0, amp, width=12.0, omega=0.31):
    return amp * np.exp(-0.5 * ((t - t0) / width) ** 2) * np.cos(omega * (t - t0))


def _entry(eid, model, value, params, usable=True, t_end=520.0, x_interface=None, reflectivity=None):
    t = DT * np.arange(int(round(t_end / DT)) + 1)
    bh = _packet(t, 150.0, 1.0, 15.0, 0.37)
    if model == "QH":
        res = _packet(t, 325.0, 1e-3) + _packet(t, 485.0, 1e-5)
    else:
        res = _packet(t, 175.0, 0.1, 20.0, 0.44) + 1e-6 * np.exp(-((t - 300.0) / 80.0) ** 2)
    lv = lambda y: np.vstack([y * (1 + 1e-6), y * (1 + 1e-8), y])
    unit = {"GS": "M/a", "WH": "r0/M", "BS": "sigma_c", "QH": "E_Pl M"}[model]
    exp = {"source_global_rstar": 55.0, "observer_global_rstar": 95.0, "sigma": 4.0}
    return SimpleNamespace(entry_id=eid, model=model, value=value, params=params, usable_for_claims=usable, t=t,
                           bh=lv(bh), res=lv(res), eco=lv(bh + res), label=f"{model} {unit}={value:g}",
                           A_ref=float(np.max(np.abs(bh[(t >= 100) & (t < 190)]))), x_interface=x_interface,
                           experiment=exp, reflectivity=reflectivity)


class FakeLib:
    def __init__(self, entries):
        self.entries = {e.entry_id: e for e in entries}

    def by_model(self, model, accepted_only=False):
        return sorted([e for e in self.entries.values() if e.model == model and (e.usable_for_claims or not
                                                                                 accepted_only)],
                      key=lambda e: e.value)


def _reflectivity():
    w = np.linspace(0.05, 0.8, 200)
    side = lambda R, ok, tau: SimpleNamespace(R=np.full(w.size, R, complex), resolved=ok, tau=np.full(w.size, tau))
    return SimpleNamespace(omega=w, interface=side(0.9, np.ones(w.size, bool), 10.0),
                           barrier=side(0.5, np.r_[np.ones(150, bool), np.zeros(50, bool)], 2.0))


def make_lib():
    return FakeLib([
        _entry("gs-a", "GS", 0.44, {"compactness": 0.44}, x_interface=-40.0, reflectivity=_reflectivity()),
        _entry("wh-a", "WH", 2.005, {"r0_over_M": 2.005}),
        _entry("bs-sigma_c-0.22-E0", "BS", 0.22, {"sigma_c": 0.22}),
        _entry("bs-b", "BS", 0.30, {"sigma_c": 0.30}, usable=False),
        _entry("qh-a", "QH", 1e8, {"EplM": 1e8, "gamma": 1.0}),
        _entry("qh-b", "QH", 1e10, {"EplM": 1e10, "gamma": 1.0}, usable=False),
    ])


def _comp(w, **kw):
    c = {"omega": None if w is None else [w.real, w.imag], "tail_like": False, "non_oscillatory": False,
         "bh_qnm_like": False, "matched_mode": None, "verified_mode": None, "unlisted": False, "cavity_pole": None}
    c.update(kw)
    return c


def make_sig():
    """Signatures with every kind of component and every unknown the contracts allow (None, never 0)."""
    base = lambda eid, model, value, usable=True, **kw: {"entry_id": eid, "model": model, "value": value,
                                                         "label": f"{model} {value:g}", "usable_for_claims": usable,
                                                         "params": {}, "class": {"label": "INCONCLUSIVE",
                                                                                 "reason": "UNDETERMINED: X"}, **kw}
    gs = base("gs-a", "GS", 0.44, modes=[{"branch_id": "GS-0", "omega": [0.44, -0.0636]},
                                         {"branch_id": "GS-1", "omega": [0.60, -0.10]},
                                         {"branch_id": "GS-2", "omega": [0.70, -0.12]},
                                         {"branch_id": "GS-bad", "omega": [None, -0.1]}])
    gs["ringing"] = {
        "status": "OK", "floor_state": "COMPLETE",
        "stable_components": [
            _comp(0.44 - 0.0636j, matched_mode={"branch_id": "GS-0", "state": "CONSISTENT"}, verified_mode="GS-0",
                  cavity_pole=True),
            _comp(0.3737 - 0.0890j, bh_qnm_like=True, cavity_pole=False),
            _comp(0.010 - 0.001j, tail_like=True, non_oscillatory=True, cavity_pole=False),
            _comp(0.52 - 0.02j, unlisted=True, cavity_pole=True),
            _comp(0.55 - 0.03j, unlisted=True, cavity_pole=None),
            _comp(0.58 - 0.04j, unlisted=True, cavity_pole=False),
            _comp(0.61 - 0.05j, matched_mode={"branch_id": "GS-x", "state": "TENSION", "basis": "COMPLETE"}),
            _comp(0.64 - 0.06j, matched_mode={"branch_id": "GS-y", "state": "SEEN_UNQUANTIFIED"}),
            _comp(None),
            _comp(0.67 - 0.07j, matched_mode={"branch_id": "GS-z", "state": "TENSION", "basis": "REFINEMENT_ONLY"})],
        "mode_comparison": [
            {"branch_id": "GS-0", "state": "CONSISTENT", "mode": [0.44, -0.0636]},
            {"branch_id": "GS-1", "mode": [0.60, -0.10], "state": "NOT_SEEN",
             "not_seen_reason": "NO_STABLE_COMPONENT_IN_GATE",
             "recoverability": {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-6, "threshold_bracketed": False,
                                "floor_state": "REFINEMENT_ONLY"}},
            {"branch_id": "GS-2", "mode": [0.70, -0.12], "state": "NOT_SEEN", "recoverability": None}]}
    gs["cavity"] = {"modes": [
        {"branch_id": "GS-0", "omega": [0.44, -0.0636], "quality": 3.46, "sigma_num": 1e-12, "exact_state": "LOOP_ROOT",
         "exact": {"state": "COMPUTED", "offset": [1e-13, -1e-13], "spread": [1e-13, 1e-13]},
         "first_order": {"absL": 0.41, "im_ratio": 1.12, "phase_residual": -0.25,
                         "derivative_spread": {"im_ratio": None, "phase_residual": 1e-11},
                         "approximation_error_estimate": {"im_ratio": 0.19, "phase": None}},
         "first_order_label": "BELOW_Q_GATE (Q < 10; not tested)", "grid": {"im_ratio": 1.13, "phase_residual": None}},
        {"branch_id": "GS-1", "omega": [0.60, -0.10], "quality": None, "sigma_num": None,
         "exact_state": "UNQUANTIFIED", "exact": {"state": "COMPUTED", "offset": [1e-3, 1e-3], "spread": [0.0, 0.0]},
         "first_order": None, "grid": None},
        {"branch_id": "GS-2", "omega": None, "exact_state": None, "exact": None, "first_order": {"absL": None}}]}
    gs["class"]["trapping"] = {"slowest_decay_time": 15.7, "slowest_over_bh_decay_time_sigma": None,
                               "lifetime_state": None}
    gs["spectral"] = {"L": {"taper_fwhm": None}}
    wh = base("wh-a", "WH", 2.005, modes=[], ringing={}, cavity={})
    wh["class"]["trapping"] = None
    bs = base("bs-sigma_c-0.22-E0", "BS", 0.22, modes=[], modes_status="NOT_VALIDATED_MATCHING_ILL_CONDITIONED")
    bs["amplitudes"] = {"A_res_PR": {"value": 0.41, "sigma_total": None, "state": "CONVERGED", "basis": None}}
    bs["warnings"] = {"BH_DEFICIT_L": {"state": "CONFIRMED", "f_0": None, "f_0_uncertainty": None}}
    bs["ringing"] = {
        "status": "OK", "floor_state": "COMPLETE",
        "bs_recoverability": [
            {"omega": [0.25, -0.01], "state": "CALIBRATED", "A_thr_over_A_ref": 1e-8, "threshold_bracketed": False,
             "floor_state": "COMPLETE"},
            {"omega": [0.35, -0.03], "state": "CALIBRATED", "A_thr_over_A_ref": 3e-8, "threshold_bracketed": True,
             "floor_state": "COMPLETE"},
            {"omega": [0.50, -0.08], "state": "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE", "A_thr_over_A_ref": None},
            {"omega": [0.60, -0.08], "state": "FLOOR_UNKNOWN", "A_thr_over_A_ref": None},
            None],
        "bh_ringing": {"eco_total": {"status": "OK", "floor_state": "COMPLETE", "found": None, "found_amplitude": None,
                                     "found_state": "NOT_FOUND", "undecided": [],
                                     "recoverability": {"omega": [0.3737, -0.089], "state": "CALIBRATED",
                                                        "A_thr_over_A_ref": 3e-8, "threshold_bracketed": True,
                                                        "floor_state": "COMPLETE"}}},
        "stable_components": [_comp(0.3737 - 0.089j, bh_qnm_like=True, cavity_pole=False)],
        "mode_comparison": []}
    bs2 = base("bs-b", "BS", 0.30, usable=False, amplitudes={"A_res_PR": {"value": None}}, ringing={})
    qa = base("qh-a", "QH", 1e8, params={"EplM": 1e8, "gamma": 1.0})
    qa["pulses"] = {"search_state": "COMPLETED",
                    "pulses": [{"t": 325.0, "t_levels": {"state": "CONVERGED", "sigma_num": None}},
                               {"t": 485.0, "t_levels": {"state": "NON_ASYMPTOTIC", "sigma_num": 1e-7}}]}
    qa["qh_loop"] = {"forward_prediction": {"t_cut": 443.0, "status": "PASS", "basis": "COMPLETE",
                                            "max_mismatch_levels": [0.03, None, 0.03], "max_mismatch_method": 0.001},
                     "identity_check": {"status": "PASS"}}
    qb = base("qh-b", "QH", 1e10, usable=False, params={"EplM": 1e10}, pulses={"pulses": [{"t": None}]},
              qh_loop=None)
    return {"entries": {s["entry_id"]: s for s in (gs, wh, bs, bs2, qa, qb)},
            "qh_hierarchy_shifts": [{"levels": [1e-6, None, 2e-6]}, {"levels": [1e-6, 2e-6, 3e-6]}]}


def make_controls():
    pole = lambda cat, st, **kw: {"e0": [0.44, -0.06], "category": cat, "state": st, **kw}
    return {
        "points": {"GS": "gs-a", "WH": "wh-a", "BS": "bs-sigma_c-0.22-E0", "QH": "qh-a"},
        "experiments": {"S3": "S3-B0", "S5": "S5-B0"},
        "experiment_changes": {"S3": {"sigma": 3.0}, "S5": {"sigma": 5.0}},
        "rows": {
            "GS@S3": {"class_e0": "INCONCLUSIVE", "class_control": "INCONCLUSIVE",
                      "poles": [pole("object_pole", "UNCHANGED", difference=[1e-7, -1e-7], combined_sigma=[1e-6, 1e-6]),
                                pole("subtracted_bh_mode", "CHANGED", difference=[1e-4, 0.0],
                                     combined_sigma=[1e-6, 1e-6]),
                                # Re decided on the levels (NON_ASYMPTOTIC): within on the coarse level only
                                pole("tail_approximant", "LEVEL_DEPENDENT", difference=[1e-3, 1e-4],
                                     combined_sigma=[1e-4, 1e-4], refinement_mode=["LEVELS", "ESTIMATE"],
                                     level_differences={"re": [2e-4, 6e-4, 1e-3], "im": None}),
                                pole("object_pole", "UNQUANTIFIED", difference=[1e-6, 1e-6], combined_sigma=None,
                                     known_terms={"combined_sigma": [1e-6, None]}),
                                pole("object_pole", "UNQUANTIFIED", difference=[2e-6, 1e-6], combined_sigma=None,
                                     known_terms={"combined_sigma": [1e-6, 1e-6]}),
                                pole("object_pole", "NOT_SEEN_UNCALIBRATED", control=None,
                                     control_recovery={"state": "CALIBRATED", "A_thr_over_A_ref": 1e-6,
                                                       "threshold_bracketed": False, "floor_state": "COMPLETE"},
                                     expected_control_amplitude=1e-7, limit_usable=False, reason="not bracketed"),
                                pole(None, "UNCHANGED", difference=[1e-7, 1e-7], combined_sigma=[1e-6, 1e-6]),
                                pole("object_pole", "MOVED", comparison_state="UNQUANTIFIED", difference=[1e-3, 1e-3],
                                     combined_sigma=None, known_terms={"combined_sigma": [1e-4, 1e-4]},
                                     relative_re_shift=0.002)],
                      "new_in_control": [{"control": [0.7, -0.1], "category": "object_pole",
                                          "state": "NEW_UNCALIBRATED", "e0_recovery": None}],
                      "amplitude_ratios": {"A_res_L": {"value": 1.2, "relative_uncertainty": None,
                                                       "relative_uncertainty_lower_bound": 1e-3}},
                      "flips_on_incomplete_floor": ["window L resolved"]},
            "BS@S3": {"class_e0": "INCONCLUSIVE", "class_control": "INCONCLUSIVE",
                      "poles": [{"e0": [0.3737, -0.089], "category": "subtracted_bh_mode", "state": "UNCHANGED",
                                 "difference": [1e-8, 1e-8], "combined_sigma": [1e-7, 1e-7]}],
                      "new_in_control": [], "amplitude_ratios": {"A_res_L": {"value": None}}},
            "QH@S5": {"class_e0": "INCONCLUSIVE", "class_control": "NO_SIGNATURE", "poles": [], "new_in_control": [],
                      "amplitude_ratios": {"A_res_L": {"value": 0.9, "relative_uncertainty": 0.01}},
                      "qh_first_packet": {"shift": 1.5, "shift_sigma_num": None, "amplitude_ratio": 0.98}},
            "XX@S9": {"poles": [pole("object_pole", "UNCHANGED", difference=[1e-7, 1e-7],
                                     combined_sigma=[1e-6, 1e-6])]}}}


def make_qh_long():
    return {
        "code_sha256": "0" * 64,
        "record": {"params": {"EplM": 1e8, "gamma": 1.0}, "settings": {"t_end": 1000.0, "scattering_x_right": 600.0},
                   "endpoints": {"record_coverage_M": [0.0, 700.0], "envelope_samples_M": [0.0, 699.93],
                                 "packet_search_M": [198.0, 685.0], "record_edge_M": 15.0,
                                 "edge_sensitivity_cut_M": 685.0}},
        "A_ref": 0.62, "T_onset": 198.0, "noncausal_floor_over_A_ref": None,
        "inputs": {"runs/qh-long/medium.npz": "aa" * 32, "runs/qh-long/fine.npz": "bb" * 32},
        "packets": [
            {"index": 1, "window": [198.0, 440.0], "supported": True, **SUP, "amplitude_over_A_ref": 1e-3,
             "amplitude_uncertainty_over_A_ref": 1e-8, "observables": {"t_peak": {"value": 325.0, "total": 5e-4}},
             "local_total_over_A_ref": 8e-8},
            {"index": 2, "window": [440.0, 590.0], "supported": False, "amplitude_over_A_ref": 1e-5,
             "amplitude_uncertainty_over_A_ref": None, "observables": {"t_peak": {"value": 485.0, "total": None}},
             "local_total_over_A_ref": None, "reason": "peak below 3x the local uncertainty",
             "identity_check": {"status": "PASS", "max_mismatch_levels": [0.03, None, 0.03]},
             "forward_prediction": {"status": "FAIL", "max_mismatch_levels": [0.2, 0.2, 0.2],
                                    "uses_data_before_M": 440.0},
             "amplitude_ratio_to_previous": {"value": 0.01, "relative_uncertainty": None},
             "spacing_t_peak": {"value": 160.0, "uncertainty": None}},
            {"index": 3, "window": [590.0, None], "supported": False, "amplitude_over_A_ref": None,
             "amplitude_uncertainty_over_A_ref": None, "observables": {}, "forward_prediction": None}],
        "supported_packets": [1], "n_packets_found": 3}


# ------------------------------------------------------------------------------------------------ fixtures
@pytest.fixture
def out(tmp_path, monkeypatch):
    """Temporary results and atlas folders; figures captured (the Figure objects) as they are saved."""
    res, atl = tmp_path / "results", tmp_path / "signature-atlas"
    res.mkdir()
    for mod in (paths, figures):
        monkeypatch.setattr(mod, "RESULTS", res)
    for mod in (atlas_paths, figures):
        monkeypatch.setattr(mod, "ATLAS", atl)
    figures.STATUS.clear()
    savefig = matplotlib.figure.Figure.savefig
    monkeypatch.setattr(matplotlib.figure.Figure, "savefig", lambda self, f, *a, **k: savefig(self, f, *a, **{**k, "dpi": 20}))
    saved = {}
    orig = figures._save

    def spy(fig, name, *a, **k):
        saved[name] = fig
        fig._atlas_figure = name                 # its recorded notes (STATUS[name]["notes"]) belong to its text
        return orig(fig, name, *a, **k)
    monkeypatch.setattr(figures, "_save", spy)
    return SimpleNamespace(results=res, figs=atl / "figures", saved=saved, tmp=tmp_path)


@pytest.fixture
def fresh(monkeypatch):
    """The staleness guard as a spy that reports consistent inputs; records every call."""
    calls = []

    def guard(sig, sig_sha, targeted):
        calls.append((sig, sig_sha, targeted))
        return []
    monkeypatch.setattr(atlas, "staleness", guard)
    return calls


@pytest.fixture
def cheap_qh(monkeypatch):
    """Stand-ins for the QH loop (the real one integrates the library barrier: slow and not under test here)."""
    monkeypatch.setattr(qhlong, "_loop_conv", lambda t, c, EplM, n_fft: 0.01 * np.roll(c, int(160 / (t[1] - t[0]))))
    monkeypatch.setattr(qh, "predict_next_packet",
                        lambda t, c, t1, t_cut, EplM, **k: {"c2_pred": 0.01 * np.roll(c, int(160 / (t[1] - t[0])))})


def write(path, obj):
    path.write_text(json.dumps(obj, indent=1), encoding="utf8")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def recorded_notes(fig):
    """The audit notes recorded with the figure's outcome rather than drawn (figures.STATUS[name]["notes"]: fig2, fig8
    and fig9 keep their per-item notes there, in figures_status.json, to stay legible at document size)."""
    return [str(x) for x in (figures.STATUS.get(getattr(fig, "_atlas_figure", None)) or {}).get("notes") or []]


def texts(fig):
    """The figure's texts: every drawn text and its recorded notes."""
    return [t.get_text() for t in fig.findobj(Text) if t.get_text()] + recorded_notes(fig)


def joined(fig):
    """Every text of the figure (drawn or recorded with it), line breaks of wrapped notes and labels folded into
    single spaces."""
    return " ".join(" ".join(texts(fig)).split())


def by_gid(fig, prefix, cls=None):
    return [a for a in fig.findobj(cls) if (a.get_gid() or "").startswith(prefix)] if cls else \
        [a for a in fig.findobj() if (getattr(a, "get_gid", lambda: None)() or "").startswith(prefix)]


# ------------------------------------------------------------------------------------------------ staleness guard
def test_stale_targeted_input_is_not_drawn_and_replaces_the_old_figure(out, monkeypatch):
    sig = make_sig()
    write(out.results / "signatures.json", sig)
    write(out.results / "controls.json", {**make_controls(), "code_sha256": "0" * 64})
    write(out.results / "qh_long_packets.json", make_qh_long())
    out.figs.mkdir(parents=True)
    for name in ("fig8_controls.png", "fig9_qh_long.png"):
        (out.figs / name).write_bytes(b"an old figure from an earlier run")

    def no_raw(*a, **k):
        raise AssertionError("raw records loaded before the staleness guard refused the input")
    monkeypatch.setattr(qhlong, "_load", no_raw)
    for f, name, key in ((figures.fig_controls, "fig8_controls.png", "controls.json"),
                         (figures.fig_qh_long, "fig9_qh_long.png", "qh_long_packets.json")):
        p = f(None, sig)
        st = figures.STATUS[name]
        assert st["state"] == figures.NOT_DRAWN_STALE
        assert st["reasons"] == figures._staleness(sig, st["inputs"]["signatures.json"], {key.split(".")[0].replace(
            "_packets", ""): json.loads((out.results / key).read_text(encoding="utf8"))})   # the atlas guard's own list
        assert any(key in r and "code_sha256" in r for r in st["reasons"]), st["reasons"]
        assert any(r.startswith("signatures.json") for r in st["reasons"])  # the stale sig is a reason too
        assert Path(p).read_bytes()[:4] == b"\x89PNG"                        # the old file did not survive
        fig = out.saved[name]
        assert any("NOT DRAWN" in s for s in texts(fig))
        assert not by_gid(fig, "row:") and not by_gid(fig, "packet")
        assert st["inputs"][key] == hashlib.sha256((out.results / key).read_bytes()).hexdigest()


def test_missing_or_unreadable_targeted_input_is_a_placeholder(out):
    sig = make_sig()
    out.figs.mkdir(parents=True)
    (out.figs / "fig8_controls.png").write_bytes(b"old")
    figures.fig_controls(None, sig)
    assert figures.STATUS["fig8_controls.png"]["state"] == figures.NOT_DRAWN_MISSING
    assert (out.figs / "fig8_controls.png").read_bytes()[:4] == b"\x89PNG"
    (out.results / "qh_long_packets.json").write_text("{not json", encoding="utf8")
    figures.fig_qh_long(None, sig)
    assert figures.STATUS["fig9_qh_long.png"]["state"] == figures.NOT_DRAWN_REFUSED


def test_guard_is_the_atlas_guard_with_the_file_hash(out, fresh, cheap_qh):
    sig = make_sig()
    sha = write(out.results / "signatures.json", sig)
    ctl = make_controls()
    write(out.results / "controls.json", ctl)
    figures.fig_controls(None, sig)
    targeted = [c for c in fresh if c[2]]
    assert len(targeted) == 1
    s, s_sha, t = targeted[0]
    assert s is sig and s_sha == sha and t == {"controls": ctl}
    assert figures.STATUS["fig8_controls.png"]["state"] == figures.DRAWN
    # an analysis that is not the stored signatures.json cannot be matched to a targeted result: no hash is passed
    other = make_sig()
    other["entries"]["gs-a"]["value"] = 0.45
    fresh.clear()
    figures.fig_controls(None, other)
    assert [c[1] for c in fresh if c[2]] == [None]


def test_an_unevaluated_guard_is_never_consistency(out, monkeypatch):
    def broken(*a):
        raise RuntimeError("catalogue unreadable")
    monkeypatch.setattr(atlas, "staleness", broken)
    sig = make_sig()
    write(out.results / "signatures.json", sig)
    write(out.results / "controls.json", make_controls())
    figures.fig_controls(None, sig)
    st = figures.STATUS["fig8_controls.png"]
    assert st["state"] == figures.NOT_DRAWN_STALE
    assert any("staleness guard not evaluated" in r for r in st["reasons"])


def test_figure_from_stale_signatures_is_stamped(out):
    sig = {**make_sig(), "rules_version": "signature-rules/0"}
    figures.fig_trends(make_lib(), sig)
    st = figures.STATUS["fig7_trends.png"]
    assert st["state"] == figures.DRAWN_STALE
    assert any("rules_version" in r for r in st["reasons"])
    assert any(s.startswith("STALE INPUT") for s in texts(out.saved["fig7_trends.png"]))


# ------------------------------------------------------------------------------------------------ fig9 long QH record
def _fake_load(t_ok=True, sha_ok=True):
    def load(p, t, expect_settings=None, level=None, variant=None, identity=True):
        assert expect_settings is qhlong.EXPECTED and level in ("medium", "fine") and identity is True
        c = _packet(t, 325.0, 6e-4) + _packet(t, 485.0, 6e-6) + _packet(t, 635.0, 2e-7)
        return {"corr": c * (1 + (1e-8 if level == "medium" else 0.0)), "file": f"runs/qh-long/{level}.npz",
                "sha256": ("aa" if level == "medium" else "bb") * 32 if sha_ok else "cc" * 32}
    return load


def test_qh_long_unsupported_packets_hollow_unknowns_not_drawn(out, fresh, monkeypatch, cheap_qh):
    monkeypatch.setattr(qhlong, "_load", _fake_load())
    write(out.results / "qh_long_packets.json", make_qh_long())
    figures.fig_qh_long(None, make_sig())
    assert figures.STATUS["fig9_qh_long.png"]["state"] == figures.DRAWN      # three packets: five never required
    fig = out.saved["fig9_qh_long.png"]
    (p1,), (p2,) = by_gid(fig, "packet1:supported", Line2D), by_gid(fig, "packet2:unsupported", Line2D)
    assert p1.get_fillstyle() == "full" and p2.get_fillstyle() == "none"
    assert not by_gid(fig, "packet3")                                         # amplitude unknown: not drawn at 0
    assert by_gid(fig, "packet1:yerr", LineCollection) and by_gid(fig, "packet1:xerr", LineCollection)
    assert not by_gid(fig, "packet2:yerr") and not by_gid(fig, "packet2:xerr") and not by_gid(fig, "packet2:local")
    for ln in by_gid(fig, "packet", Line2D):
        assert np.all(np.asarray(ln.get_ydata(), float) > 0)
    txt = joined(fig)
    assert "x_R = 600" in txt
    assert "construction identity" in txt and "not a prediction" in txt
    # packet 2 is not supported: its recorded FAIL is no judgement (atlas QH-3 makes no clause for it)
    assert "FP not judged (packet not supported)" in txt and "FP FAIL" not in txt and "FP -" in txt
    # identity levels [0.03, None, 0.03]: the unknown level is printed, never dropped from the worst
    assert "PASS 0.03/unknown/0.03 (worst unknown)" in txt and "PASS 0.03 " not in txt
    assert txt.count("(first packet)") == 1                                   # packet 3 is not the first packet
    assert "packet 3: peak time or amplitude unknown (not drawn)" in txt
    assert "packet 2: amplitude uncertainty unknown (no bar)" in txt
    assert "packet 2 not supported: peak below 3x the local uncertainty" in txt
    assert "unknown" in txt and "absent" not in txt.lower()


@pytest.mark.parametrize("case", ["refused", "unrecorded"])
def test_qh_long_raw_records_must_be_the_recorded_ones(out, fresh, monkeypatch, cheap_qh, case):
    if case == "refused":
        def load(*a, **k):
            raise ValueError("settings differ from the claimed record")
        monkeypatch.setattr(qhlong, "_load", load)
    else:
        monkeypatch.setattr(qhlong, "_load", _fake_load(sha_ok=False))
    write(out.results / "qh_long_packets.json", make_qh_long())
    figures.fig_qh_long(None, make_sig())
    st = figures.STATUS["fig9_qh_long.png"]
    assert st["state"] == figures.NOT_DRAWN_REFUSED
    assert any(("settings differ" if case == "refused" else "not a recorded input") in r for r in st["reasons"])


# ------------------------------------------------------------------------------------------------ fig8 controls
def test_controls_categories_are_separate_panels(out, fresh):
    sig = make_sig()
    write(out.results / "signatures.json", sig)
    write(out.results / "controls.json", make_controls())
    figures.fig_controls(None, sig)
    fig = out.saved["fig8_controls.png"]
    panels = {ax.get_gid().split(":", 1)[1]: ax for ax in fig.axes if (ax.get_gid() or "").startswith("category:")}
    assert set(panels) == {"object_pole", "subtracted_bh_mode", "tail_approximant", "other_component"}
    for cat, ax in panels.items():
        rows = [ln for ln in ax.get_lines() if (ln.get_gid() or "").startswith("row:")]
        assert rows, cat
        assert all(ln.get_gid().split(":")[2] == cat for ln in rows), (cat, [ln.get_gid() for ln in rows])
    bs = [ln.get_gid() for ln in panels["subtracted_bh_mode"].get_lines() if (ln.get_gid() or "").startswith("row:BS")]
    assert bs, "the BS component is the subtracted Schwarzschild mode"
    assert not any((ln.get_gid() or "").startswith("row:BS") for c in ("object_pole", "other_component")
                   for ln in panels[c].get_lines())
    obj = {ln.get_gid(): ln for ln in panels["object_pole"].get_lines() if (ln.get_gid() or "").startswith("row:")}
    unknown = obj["row:GS@S3:object_pole:UNQUANTIFIED:e03"]          # a known-terms sigma is None
    assert unknown.get_transform() != panels["object_pole"].transData and list(unknown.get_ydata()) == [1.03]
    known = obj["row:GS@S3:object_pole:UNQUANTIFIED:e04"]            # known terms only: hollow, descriptive
    assert known.get_fillstyle() == "none" and known.get_ydata()[0] > 0
    assert obj["row:GS@S3:object_pole:MOVED:e07"].get_fillstyle() == "none"
    assert obj["row:GS@S3:object_pole:UNCHANGED:e00"].get_fillstyle() == "full"
    txt = joined(fig)
    assert "XX@S9: not a recorded point and experiment (not drawn)" in txt
    assert "1 component(s) record no controls.category (drawn under other components)" in txt
    assert "BS@S3: late residual peak ratio unknown (not drawn)" in txt
    assert "refinement-only lower bound" in txt
    assert "bracket: all phases from A_thr" in txt and "absent" not in txt.lower()
    assert not by_gid(fig, "amp:BS@S3")


# ------------------------------------------------------------------------------------------------ sig-based figures
def test_unknown_values_are_never_drawn_as_zero(out, fresh, cheap_qh):
    lib, sig = make_lib(), make_sig()
    for f in (figures.fig_modes, figures.fig_cavity, figures.fig_bs, figures.fig_trends, figures.fig_qh):
        f(lib, sig)
    m, c, b, tr = (out.saved[n] for n in ("fig2_modes_complex_plane.png", "fig3_cavity.png", "fig6_bs.png",
                                         "fig7_trends.png"))
    # fig2: one marker per kind; an unknown frequency is not drawn; the library pole with an unknown frequency neither
    kinds = sorted(ln.get_gid().split(":")[-1] for ln in by_gid(m, "component:gs-a", Line2D))
    assert kinds == sorted(["consistent", "bh_like", "tail", "unlisted_confirmed", "unlisted_undecided",
                            "unlisted_not_pole", "tension", "matched_unquantified", "tension_incomplete"])
    assert not by_gid(m, "mode:gs-a:GS-bad")
    ns = [" ".join(a.get_text().split()) for a in by_gid(m, "notseen:gs-a", Text)]
    # GS-1: A_thr on a REFINEMENT_ONLY floor can only be too low: never the bare "not recovered above A_thr"
    assert any("not recovered above A_thr = 1e-06 (REFINEMENT_ONLY floor: A_thr may be too low)" in s for s in ns), ns
    assert not any(s.endswith("not recovered above A_thr = 1e-06") for s in ns)
    assert any("no calibration" in s for s in ns)
    # fig3: NOT_RUN / UNQUANTIFIED have no exact-condition point; unknown spreads and estimates draw no bar
    assert by_gid(c, "exact:gs-a:GS-0", Line2D) and not by_gid(c, "exact:gs-a:GS-1") and not by_gid(c, "exact:gs-a:GS-2")
    assert not by_gid(c, "deriv:gs-a:GS-0:im_ratio") and by_gid(c, "deriv:gs-a:GS-0:phase_residual", LineCollection)
    assert by_gid(c, "approx:gs-a:GS-0:im_ratio", LineCollection) and not by_gid(c, "approx:gs-a:GS-0:phase_residual")
    assert by_gid(c, "grid:gs-a:GS-0:im_ratio", Line2D) and not by_gid(c, "grid:gs-a:GS-0:phase_residual")
    assert not by_gid(c, "first_order:gs-a:GS-1")
    assert by_gid(c, "cavity:gs-a:GS-0:absL", Line2D)[0].get_fillstyle() == "full"   # LOOP_ROOT
    ctext = joined(c)
    assert "GS 0.44 GS-1: exact loop condition UNQUANTIFIED" in ctext and "GS 0.44 GS-2: exact loop condition NOT_RUN" in ctext
    # fig6: unknown prompt value and uncertainty not drawn; each calibration state drawn as what it supports
    assert by_gid(b, "bs_prompt:bs-sigma_c-0.22-E0", Line2D) and not by_gid(b, "bs_prompt:bs-b")
    assert not by_gid(b, "bs_prompt_unc")
    assert by_gid(b, "recov:bs-sigma_c-0.22-E0:0:upper_bound", Line2D)[0].get_fillstyle() == "none"
    assert by_gid(b, "recov:bs-sigma_c-0.22-E0:1:bracketed", Line2D)[0].get_fillstyle() == "full"
    (none_rec,) = by_gid(b, "recov:bs-sigma_c-0.22-E0:2:none_recovered", Line2D)
    assert none_rec.get_ydata()[0] == max(rules.RECOVERY_AMPLITUDES)
    assert not by_gid(b, "recov:bs-sigma_c-0.22-E0:3") and not by_gid(b, "recov:bs-sigma_c-0.22-E0:4")
    btext = joined(b)
    assert "f_0 unknown" in btext and "no calibration (floor unknown)" in btext
    # fig7: unknown trapping not drawn; unknown decay-time sigma draws no bar
    assert by_gid(tr, "trend:gs-a", Line2D) and not by_gid(tr, "trend:wh-a") and not by_gid(tr, "trend:qh-b")
    trtext = joined(tr)
    assert "no trapping summary" in trtext and "decay-time uncertainty unknown (no bar)" in trtext
    for fig in (m, c, b, tr):
        for ln in fig.findobj(Line2D):
            if (ln.get_gid() or "") and ln.axes is not None and ln.axes.get_yscale() == "log":
                assert np.all(np.asarray(ln.get_ydata(), float) > 0), ln.get_gid()


def test_no_figure_says_absent_and_every_figure_regenerates(out, fresh, cheap_qh, monkeypatch):
    lib, sig = make_lib(), make_sig()
    write(out.results / "signatures.json", sig)
    write(out.results / "controls.json", make_controls())
    write(out.results / "qh_long_packets.json", make_qh_long())
    monkeypatch.setattr(qhlong, "_load", _fake_load())
    paths_out = figures.make_all(lib, sig)
    assert sorted(p.name for p in paths_out) == sorted(n for n, _ in figures.FIGURES)
    status = json.loads((out.figs / "figures_status.json").read_text(encoding="utf8"))
    assert {k: v["state"] for k, v in status["figures"].items()} == {n: figures.DRAWN for n, _ in figures.FIGURES}
    for name, fig in out.saved.items():
        txt = joined(fig).lower()
        assert "absent" not in txt, name
    assert "not recovered above a_thr" in joined(out.saved["fig6_bs.png"]).lower()
    qtext = joined(out.saved["fig5_qh.png"])
    for caveat in ("gamma = 1 fixed", "E_Pl M / gamma", "depends on the source and the conventions",
                   "not parameter estimation", "no validated complex-frequency continuation", "construction identity"):
        assert caveat in qtext, caveat
    assert "(1 pairs without three levels)" in qtext


def test_make_all_replaces_a_failing_figure_and_raises(out, fresh, cheap_qh, monkeypatch):
    lib, sig = make_lib(), make_sig()
    out.figs.mkdir(parents=True)
    (out.figs / "fig7_trends.png").write_bytes(b"old")

    def boom(lib, sig):
        raise KeyError("slowest_decay_time")
    figs = tuple((n, boom if n == "fig7_trends.png" else f) for n, f in figures.FIGURES)
    monkeypatch.setattr(figures, "FIGURES", figs)
    with pytest.raises(RuntimeError, match="fig7_trends|boom"):
        figures.make_all(lib, sig)
    assert (out.figs / "fig7_trends.png").read_bytes()[:4] == b"\x89PNG"
    status = json.loads((out.figs / "figures_status.json").read_text(encoding="utf8"))["figures"]
    assert status["fig7_trends.png"]["state"] == figures.NOT_DRAWN_ERROR
    assert status["fig8_controls.png"]["state"] == figures.NOT_DRAWN_MISSING      # the others were still drawn
    assert status["fig1_residuals.png"]["state"] == figures.DRAWN


# ------------------------------------------------------------------------------------------------ units
def test_component_kind_follows_the_cavity_pole_precedence():
    k = figures.component_kind
    assert k(_comp(0.4 - 0.1j, tail_like=True, unlisted=True, cavity_pole=True)) == "tail"
    assert k(_comp(0.37 - 0.09j, bh_qnm_like=True, matched_mode={"branch_id": "b", "state": "CONSISTENT"})) == "consistent"
    assert k(_comp(0.37 - 0.09j, bh_qnm_like=True, matched_mode={"branch_id": "b", "state": "TENSION"})) == "bh_like"
    tension = {"branch_id": "b", "state": "TENSION", "basis": "COMPLETE"}
    assert k(_comp(0.4 - 0.1j, matched_mode=tension), "COMPLETE") == "tension"
    assert k(_comp(0.4 - 0.1j, matched_mode=tension)) == "tension_incomplete"        # extraction floor not given
    assert k(_comp(0.4 - 0.1j, matched_mode={"branch_id": "b", "state": "TENSION"}), "COMPLETE") == "tension_incomplete"
    assert k(_comp(0.4 - 0.1j, matched_mode={"branch_id": "b", "state": None})) == "matched_unquantified"
    assert k(_comp(0.4 - 0.1j, verified_mode="b")) == "consistent"                 # older layout
    assert k(_comp(0.4 - 0.1j, unlisted=True, cavity_pole=None)) == "unlisted_undecided"
    assert k(_comp(0.4 - 0.1j, unlisted=True, cavity_pole=True)) == "unlisted_confirmed"
    assert k(_comp(0.4 - 0.1j, unlisted=True, cavity_pole=False)) == "unlisted_not_pole"
    assert k(_comp(0.4 - 0.1j)) == "other"


@pytest.mark.parametrize("rec", [None, {}, {"state": "CALIBRATED", "A_thr_over_A_ref": None},
                                 {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-7, "threshold_bracketed": None},
                                 {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-7, "threshold_bracketed": None,
                                  "floor_state": "COMPLETE"},
                                 {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-7, "threshold_bracketed": True,
                                  "floor_state": "COMPLETE"},
                                 {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-7, "threshold_bracketed": True,
                                  "floor_state": "REFINEMENT_ONLY"},
                                 {"state": "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE"}, {"state": "FLOOR_UNKNOWN"},
                                 {"state": "NOT_ANALYSED", "reason": "NO_SIGNAL"}, {"state": "SOMETHING_NEW"}])
@pytest.mark.parametrize("floor", [None, "COMPLETE", "REFINEMENT_ONLY", "UNQUANTIFIED"])
def test_recoverability_text_never_claims_absence(rec, floor):
    """A_thr is stated on the weaker of the calibration's and the extraction's floor: as is on COMPLETE, 'can only be
    too low' on REFINEMENT_ONLY, no limit on an unquantified or unrecorded floor (a missing floor is never COMPLETE)."""
    s, lab = figures.recoverability_text(rec, floor), figures.not_seen_label(rec, floor)
    assert "absent" not in s.lower() and s and "absent" not in lab.lower()
    cal = (rec or {}).get("A_thr_over_A_ref") and rec.get("state") == "CALIBRATED"
    b = atlas.worst(rec.get("floor_state"), *(() if floor is None else (floor,))) if cal else None   # atlas WH-1
    if cal and b in ("COMPLETE", "REFINEMENT_ONLY"):
        assert s.startswith("not recovered above A_thr") and lab.startswith("not recovered above A_thr")
        assert ("upper bound" in s) == (rec.get("threshold_bracketed") is not True)
        assert ("can only be too low" in s) == ("may be too low" in lab) == (b == "REFINEMENT_ONLY")
    elif cal:
        assert "no limit" in s and "no limit" in lab and "not recovered above" not in s + lab
    else:
        assert "A_thr =" not in s and "A_thr =" not in lab


def test_unknown_numbers_are_unknown():
    assert [figures._num(x) for x in (None, float("nan"), float("inf"), True, "1", 0, 0.0, 2)] == \
        [None, None, None, None, None, 0.0, 0.0, 2.0]
    assert figures._cplx([0.3, None]) is None and figures._cplx([0.3, -0.1]) == complex(0.3, -0.1)
    assert figures._g(None) == "unknown" and figures._g(float("nan")) == "unknown"
    assert np.isnan(figures._pos([0.0, -1.0, np.nan, 2.0])[:3]).all()


# ------------------------------------------------------------------------------------------------ real data (smoke)
def test_real_long_qh_record_smoke(out, fresh):
    """fig9 from the stored long QH result and its production records (the guard stood in by a consistent stand-in:
    the stored files may predate the current code; the raw records are loaded and checked by qhlong._load)."""
    src = paths.STAGE_ROOT / "results" / "qh_long_packets.json"
    lng = json.loads(src.read_text(encoding="utf8"))
    missing = [f for f in lng.get("inputs", {}) if not (paths.REPO_ROOT / f).is_file()]
    if missing:
        pytest.skip(f"production records not present: {missing[:2]}")
    write(out.results / "qh_long_packets.json", lng)
    figures.fig_qh_long(None, make_sig())
    st = figures.STATUS["fig9_qh_long.png"]
    assert st["state"] == figures.DRAWN, st["reasons"]
    fig = out.saved["fig9_qh_long.png"]
    n_sup = sum(1 for p in lng["packets"] if p.get("supported") is True)
    assert len(by_gid(fig, "packet", Line2D)) >= 1
    assert len([ln for ln in by_gid(fig, "packet", Line2D) if ln.get_gid().endswith(":supported")]) == n_sup
    assert f"x_R = {lng['record']['settings']['scattering_x_right']:.5g}" in joined(fig)


# ------------------------------------------------------------------------------------------------ closure finish
BASES = ["COMPLETE", "REFINEMENT_ONLY", "UNQUANTIFIED", None, "NOT_A_BASIS"]
GS_POLES = (("GS-0", [0.44, -0.0636]), ("GS-1", [0.60, -0.10]), ("GS-2", [0.70, -0.12]))


def _legend_ids(fig):
    out = set()
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is not None:
            out |= {id(t) for t in leg.get_texts()} | {id(leg.get_title())}
    return out


def drawn_texts(fig):
    """Texts outside the legends (notes drawn or recorded with the figure, annotations, titles), line breaks folded
    into single spaces."""
    leg = _legend_ids(fig)
    return ([" ".join(t.get_text().split()) for t in fig.findobj(Text) if t.get_text() and id(t) not in leg]
            + [" ".join(x.split()) for x in recorded_notes(fig)])


def legend_texts(fig):
    leg = _legend_ids(fig)
    return [" ".join(t.get_text().split()) for t in fig.findobj(Text) if t.get_text() and id(t) in leg]


def _clauses(claims, cid, needle):
    """Clauses of atlas claim ``cid`` whose text contains ``needle``, in the atlas's order."""
    return [c for c in next(x for x in claims if x["id"] == cid)["clauses"] if needle in c["clause"]]


def _set(d, key, value):
    """d[key] = value, or no key at all for None (an unrecorded field)."""
    d.pop(key, None)
    if value is not None:
        d[key] = value


# ---------------------------------------------------------------- defect 1: fig2 non-detections need a completed search
@pytest.mark.parametrize("status, floor", [("FLOOR_UNKNOWN", "UNQUANTIFIED"), ("NOT_MODE_DOMINATED", "COMPLETE"),
                                           ("NO_SIGNAL", None), (None, None), ("OK", "UNQUANTIFIED"), ("OK", None),
                                           ("OK", "REFINEMENT_ONLY"), ("OK", "COMPLETE")])
def test_fig2_non_detection_only_from_a_completed_extraction(out, fresh, status, floor):
    """A verified pole without a stable component is 'not recovered above A_thr' only when the extraction is OK
    against a quantified floor (oracle: atlas._ringing_clause), A_thr qualified on the weaker of its calibration's and
    the extraction's floor (atlas WH-1); after any other extraction it is 'not analysed', the status named.  The
    input is what signatures._ringing stores after an empty extraction: every pole NOT_SEEN, calibrated."""
    lib, sig = make_lib(), make_sig()
    ring = sig["entries"]["gs-a"]["ringing"]
    _set(ring, "status", status)
    _set(ring, "floor_state", floor)
    rec = {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-6, "threshold_bracketed": True, "floor_state": "COMPLETE"}
    ring["mode_comparison"] = [{"branch_id": b, "mode": w, "state": "NOT_SEEN", "recoverability": dict(rec),
                                "not_seen_reason": "NO_STABLE_COMPONENT_IN_GATE"} for b, w in GS_POLES]
    figures.fig_modes(lib, sig)
    fig = out.saved["fig2_modes_complex_plane.png"]
    ns = {a.get_gid().split(":")[-1]: " ".join(a.get_text().split()) for a in by_gid(fig, "notseen:gs-a", Text)}
    na = {a.get_gid().split(":")[-1]: a.get_text() for a in by_gid(fig, "notanalysed:gs-a", Text)}
    txt = " ".join(drawn_texts(fig))
    poles = sorted(b for b, _ in GS_POLES)
    if atlas._ringing_clause("GS 0.44", ring)[1]:          # a completed search: its non-detections stand
        b = atlas.worst(floor, rec["floor_state"])          # atlas WH-1
        assert not na and sorted(ns) == poles
        for s in ns.values():
            assert "not recovered above A_thr = 1e-06" in s
            assert ("(REFINEMENT_ONLY floor: A_thr may be too low)" in s) == (b == "REFINEMENT_ONLY")
        assert "GS 0.44: ringing extraction" not in txt
    else:
        assert not ns and sorted(na) == poles
        assert set(na.values()) == {f"not analysed (ringing extraction {status or 'not recorded'})"}
        assert (f"GS 0.44: ringing extraction {status or 'not recorded'} (floor {floor or 'not recorded'}): not a "
                "completed search against a quantified floor") in txt
        assert "not recovered" not in txt                  # no non-detection is stated anywhere but in the legend
        comps = by_gid(fig, "component:gs-a", Line2D)
        assert comps and all(ln.get_alpha() == 0.45 for ln in comps)
        assert not [ln for ln in comps if ln.get_gid().endswith(":tension")]   # no match decided (atlas: UNTESTED)


# ---------------------------------------------------------------- defect 6: a TENSION decides only on a COMPLETE basis
@pytest.mark.parametrize("basis, floor", list(itertools.product(BASES, BASES)))
def test_component_kind_tension_is_the_atlas_match_clause(basis, floor):
    """A matched component in TENSION is drawn decisive exactly when atlas._match_clause fails it (the weaker of the
    row's basis and the extraction floor is COMPLETE); any other basis, a missing one included, decides nothing."""
    m = {"branch_id": "GS-x", "state": "TENSION", "basis": basis}
    kind = figures.component_kind(_comp(0.61 - 0.05j, matched_mode=m), floor)
    assert kind in ("tension", "tension_incomplete")
    assert (kind == "tension") == (atlas._match_clause("GS 0.44", m, floor)["status"] == "FAIL")


@pytest.mark.parametrize("status, floor", [("OK", "COMPLETE"), ("OK", "REFINEMENT_ONLY"), ("FLOOR_UNKNOWN", "COMPLETE")])
def test_fig2_tension_markers_follow_the_atlas(out, fresh, status, floor):
    """fig2 draws a TENSION with the decisive marker only where the atlas fails the match (an extraction OK against a
    quantified floor and atlas._match_clause FAIL); otherwise with its own marker and a note naming the row basis, the
    extraction and its floor; both kinds are in the legend."""
    lib, sig = make_lib(), make_sig()
    ring = sig["entries"]["gs-a"]["ringing"]
    ring.update(status=status, floor_state=floor)
    figures.fig_modes(lib, sig)
    fig = out.saved["fig2_modes_complex_plane.png"]
    searched = atlas._ringing_clause("GS 0.44", ring)[1]
    txt, leg = " ".join(drawn_texts(fig)), " ".join(legend_texts(fig))
    styles = {}
    for k in (6, 9):                                        # TENSION on a COMPLETE and on a REFINEMENT_ONLY row basis
        mm = ring["stable_components"][k]["matched_mode"]
        decisive = searched and atlas._match_clause("GS 0.44", mm, floor)["status"] == "FAIL"
        want = "tension" if decisive else "tension_incomplete"
        (ln,) = by_gid(fig, f"component:gs-a:{k}:", Line2D)
        assert ln.get_gid() == f"component:gs-a:{k}:{want}"
        styles[want] = (ln.get_marker(), ln.get_fillstyle())
        note = (f"TENSION with {mm['branch_id']} within incomplete terms (row basis {mm['basis']}, extraction {status} "
                f"on floor {floor}): decides nothing")
        assert (note in txt) == (not decisive)
        assert figures.KIND[want][3] in leg
    assert len(set(styles.values())) == len(styles)
    assert ("tension" in styles) == (status == "OK" and floor == "COMPLETE")


# ---------------------------------------------------------------- defect 2: fig6, the BH n = 0 mode in the BS total
REC_C = {"omega": [0.3737, -0.089], "state": "CALIBRATED", "A_thr_over_A_ref": 3e-8, "threshold_bracketed": True,
         "floor_state": "COMPLETE"}
FOUND = [0.3737, -0.0891]
UND = {"omega": [0.3741, -0.089], "state": "LEVEL_DEPENDENT", "accepted": [True, False, True],
       "amplitude_at_start_over_A_ref": 2e-6, "a190_over_A_ref": [1e-6, 1e-6]}
ECO_TOTAL = {
    "found_complete": {"status": "OK", "floor_state": "COMPLETE", "found": FOUND, "found_amplitude": 2e-6,
                       "recoverability": REC_C},
    "found_refinement_only": {"status": "OK", "floor_state": "REFINEMENT_ONLY", "found": FOUND,
                              "found_amplitude": 2e-6, "recoverability": REC_C},
    "found_amplitude_unknown": {"status": "OK", "floor_state": "COMPLETE", "found": FOUND, "found_amplitude": None},
    "not_mode_dominated": {"status": "NOT_MODE_DOMINATED", "floor_state": "COMPLETE", "found": None, "found_state": "NOT_FOUND",
                           "recoverability": REC_C},
    "status_not_recorded": {"floor_state": "COMPLETE", "found": None, "found_state": "NOT_FOUND", "recoverability": REC_C},
    "calibrated_complete": {"status": "OK", "floor_state": "COMPLETE", "found": None, "found_state": "NOT_FOUND", "recoverability": REC_C},
    "total_refinement_only": {"status": "OK", "floor_state": "REFINEMENT_ONLY", "found": None, "found_state": "NOT_FOUND", "recoverability": REC_C},
    "calibration_refinement_only": {"status": "OK", "floor_state": "COMPLETE", "found": None, "found_state": "NOT_FOUND",
                                    "recoverability": {**REC_C, "floor_state": "REFINEMENT_ONLY",
                                                       "threshold_bracketed": False}},
    "total_floor_unquantified": {"status": "OK", "floor_state": "UNQUANTIFIED", "found": None, "found_state": "NOT_FOUND",
                                 "recoverability": REC_C},
    "calibration_floor_not_recorded": {"status": "OK", "floor_state": "COMPLETE", "found": None, "found_state": "NOT_FOUND",
                                       "recoverability": {k: v for k, v in REC_C.items() if k != "floor_state"}},
    "none_recovered": {"status": "OK", "floor_state": "COMPLETE", "found": None, "found_state": "NOT_FOUND",
                       "recoverability": {"omega": REC_C["omega"], "state": "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE"}},
    # re-audit F4/I4-F2: a component there whose BH-likeness is not decided, or no recorded reading, is neither a
    # finding nor a non-detection (it used to be drawn as a threshold on found = None)
    "undecided_component": {"status": "OK", "floor_state": "COMPLETE", "found": None, "found_state": "UNDECIDED",
                            "undecided": [UND], "recoverability": REC_C},
    "reading_not_recorded": {"status": "OK", "floor_state": "COMPLETE", "found": None, "recoverability": REC_C},
}


def _bs_for_atlas(sig):
    bs = sig["entries"][figures.BS_EXAMPLE]
    bs["ringing"]["bs_recoverability"] = [r for r in bs["ringing"]["bs_recoverability"] if isinstance(r, dict)]
    return bs


@pytest.mark.parametrize("case", sorted(ECO_TOTAL))
def test_fig6_bh_mode_in_the_bs_total_is_drawn_as_atlas_bhq1_reads_it(out, fresh, case):
    """The BH n = 0 mode in the BS total is drawn on the evidence atlas BHQ-1 decides it on (oracle: atlas.claims):
    FAIL (found against a COMPLETE floor) a filled star at its amplitude; PASS a threshold marker, framed when the
    clause basis is REFINEMENT_ONLY; UNTESTED nothing that reads as a finding or a limit (a hollow star for a positive
    finding on an incomplete floor, the no-limit marker when nothing was recovered); a non-OK extraction named."""
    lib, sig = make_lib(), make_sig()
    bs = _bs_for_atlas(sig)
    et = bs["ringing"]["bh_ringing"]["eco_total"] = json.loads(json.dumps(ECO_TOTAL[case]))
    (cl,) = _clauses(atlas.claims({"entries": {bs["entry_id"]: bs}}), "BHQ-1",
                     f"{bs['label']}: no stable n = 0 component of the total ECO signal")
    figures.fig_bs(lib, sig)
    fig = out.saved["fig6_bs.png"]
    drawn = {ln.get_gid().split(":", 2)[2]: ln for ln in by_gid(fig, f"bh_total:{bs['entry_id']}:", Line2D)}
    txt = joined(fig)
    if et.get("status") != "OK":
        assert cl["status"] == "UNTESTED" and not drawn
        assert f"ringing extraction of the total {et.get('status') or 'not recorded'}: not analysed" in txt
    if cl["status"] == "FAIL":
        if et.get("found_amplitude") is None:
            assert not drawn and "amplitude unknown (not drawn)" in txt
        else:
            assert set(drawn) == {"found"} and drawn["found"].get_fillstyle() == "full"
    elif cl["status"] == "PASS":
        assert set(drawn) - {"incomplete_floor"} in ({"bracketed"}, {"upper_bound"})
        assert ("incomplete_floor" in drawn) == (cl["basis"] == "REFINEMENT_ONLY")
        assert ("A_thr can only be too low" in txt) == (cl["basis"] == "REFINEMENT_ONLY")
    else:
        assert not set(drawn) & {"found", "bracketed", "upper_bound"}, (case, set(drawn))
        if et.get("status") == "OK" and et.get("found") is not None:
            assert set(drawn) == {"found_incomplete_floor"} and drawn["found_incomplete_floor"].get_fillstyle() == "none"
            assert "a positive finding NOT_RUN (BHQ-1 UNTESTED)" in txt
        if case == "undecided_component":
            assert not drawn and "whose BH-likeness is not decided" in txt and "LEVEL_DEPENDENT" in txt
            assert "neither a finding nor a non-detection, no limit (not drawn)" in txt
        if case == "reading_not_recorded":
            assert not drawn and "reading at the n = 0 frequency not recorded: no non-detection" in txt


def test_fig6_a_component_before_injection_is_a_finding_only_on_a_complete_floor(out, fresh):
    """A component recovered at a test pole before injection is no non-detection: a finding on a COMPLETE floor (WARN
    cross), a positive finding NOT_RUN on another (grey cross), as atlas BS-1 decides (oracle: atlas.claims)."""
    lib, sig = make_lib(), make_sig()
    bs = _bs_for_atlas(sig)
    r0, r1 = bs["ringing"]["bs_recoverability"][:2]
    bs["ringing"]["bs_recoverability"] = [{**r0, "component_before_injection": [0.25, -0.01]},
                                          {**r1, "floor_state": "REFINEMENT_ONLY",
                                           "component_before_injection": [0.35, -0.03]}]
    cls = _clauses(atlas.claims({"entries": {bs["entry_id"]: bs}}), "BS-1", "test pole")
    assert [c["status"] for c in cls] == ["FAIL", "UNTESTED"]
    figures.fig_bs(lib, sig)
    fig, eid = out.saved["fig6_bs.png"], bs["entry_id"]
    (x0,) = by_gid(fig, f"recov:{eid}:0:component_before_injection", Line2D)
    (x1,) = by_gid(fig, f"recov:{eid}:1:component_before_injection_incomplete_floor", Line2D)
    assert to_hex(x0.get_color()) == figures.WARN and to_hex(x1.get_color()) == figures.MUTED
    assert by_gid(fig, f"recov:{eid}:1:incomplete_floor", Line2D) and not by_gid(fig, f"recov:{eid}:0:incomplete_floor")
    txt = joined(fig)
    assert "before injection: a finding there, not a non-detection" in txt
    assert "before injection: on a REFINEMENT_ONLY floor a positive finding NOT_RUN" in txt


# ---------------------------------------------------------------- defect 3: fig8 sub-states
def _ctl_substates():
    """GS@S3 object-pole rows of every sub-state (E0 poles without a control counterpart, new control poles, and
    compared CHANGED / MOVED poles with and without the controls term on both sides)."""
    rec = lambda fl: {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-6, "threshold_bracketed": True, "floor_state": fl,
                      "A_first_failed_over_A_ref": 10 ** -6.5, "A_none_over_A_ref": 1e-7}
    # the expected range each limit state rests on (atlas and figures re-check it against the bracket)
    rng = lambda st: [5e-5, 2e-4] if "ABOVE" in st else [1e-8, 5e-8] if "BELOW" in st else [1e-7, 1e-5]
    pole = lambda st, fl="COMPLETE", lu=True: {"e0": [0.44, -0.06], "category": "object_pole", "state": st,
                                               "control": None, "control_recovery": rec(fl),
                                               "expected_control_amplitude": 1e-4,
                                               "expected_control_amplitude_range": rng(st), "limit_usable": lu}
    new = lambda st, fl="COMPLETE", lu=True: {"control": [0.7, -0.1], "category": "object_pole", "state": st,
                                              "e0_recovery": rec(fl), "expected_e0_amplitude": 1e-4,
                                              "expected_e0_amplitude_range": rng(st), "limit_usable": lu}
    moved = lambda st, cs=None, cb=("ASSESSED", "ASSESSED"): {
        "e0": [0.45, -0.07], "control": [0.46, -0.07], "category": "object_pole", "state": st, "comparison_state": cs,
        "difference": [1e-2, 0.0], "combined_sigma": [1e-4, 1e-4], "controls_basis": list(cb),
        "relative_re_shift": 0.02}
    return ([pole("NOT_SEEN_ABOVE_LIMIT"), pole("NOT_SEEN_ABOVE_LIMIT", "REFINEMENT_ONLY"),
             pole("NOT_SEEN_ABOVE_LIMIT", lu=False), pole("NOT_SEEN_BELOW_LIMIT"), pole("NOT_SEEN_UNCALIBRATED"),
             pole("NOT_SEEN"), moved("CHANGED"), moved("CHANGED", cb=("ASSESSED", "NOT_ASSESSED")),
             moved("MOVED", "CHANGED"), moved("MOVED", "UNQUANTIFIED")],
            [new("NEW_ABOVE_E0_LIMIT"), new("NEW_ABOVE_E0_LIMIT", "REFINEMENT_ONLY"), new("NEW_BELOW_E0_LIMIT"),
             new("NEW_UNCALIBRATED"), new("NEW")])


@pytest.mark.parametrize("floor", ["COMPLETE", "REFINEMENT_ONLY", None])
def test_fig8_rows_are_drawn_as_atlas_ctl1_decides_them(out, fresh, floor):
    """A controls row is drawn in WARN exactly when the atlas's CTL-1 clause for it fails (oracle:
    atlas.targeted_claims, with the control record's L floor ``floor``; a new pole or a changed one decides only
    against a COMPLETE control floor); a row without a counterpart by its sub-state, each kind its own marker and in
    the legend; no two markers in one place; a BS component other than the subtracted mode as the BS clause reads it."""
    from eco_signatures import controls
    poles, new = _ctl_substates()
    ctl = make_controls()
    ctl["rows"]["GS@S3"].update(poles=poles, new_in_control=new, control_floor_L={"state": floor})
    bs_new = [{"control": [0.5, -0.05], "category": "other_component", "state": "NEW_BELOW_E0_LIMIT",
               "e0_recovery": {"state": "CALIBRATED", "A_thr_over_A_ref": 1e-6, "floor_state": "COMPLETE"}}]
    ctl["rows"]["BS@S3"].update(new_in_control=bs_new, control_floor_L={"state": floor})
    e0 = lambda m: {"entry_id": controls.B0[m], "model": m, "label": m, "usable_for_claims": True,
                    "class": {"label": "INCONCLUSIVE"}}
    claims = atlas.targeted_claims({"entries": {controls.B0[m]: e0(m) for m in ("GS", "BS")}},
                                   {"controls": {"rows": {k: ctl["rows"][k] for k in ("GS@S3", "BS@S3")}}})
    # one clause per E0 pole, in pole order: "object pole ... unchanged" for a compared row, "E0 object pole ..., not
    # recovered in the control, lies below the control's sensitivity" for a row without a control counterpart
    e0_cl = [c for c in _clauses(claims, "CTL-1", "GS@S3: ")
             if c["clause"].startswith(("GS@S3: object pole", "GS@S3: E0 object pole"))]
    new_cl = _clauses(claims, "CTL-1", "GS@S3: no new object pole")
    (bs_cl,) = _clauses(claims, "CTL-1", "BS@S3: the only oscillatory late component")
    assert len(e0_cl) == len(poles) and len(new_cl) == len(new)
    sig = make_sig()
    write(out.results / "signatures.json", sig)
    write(out.results / "controls.json", ctl)
    figures.fig_controls(None, sig)
    fig = out.saved["fig8_controls.png"]
    styles, places, warn = {}, set(), []
    rows = [("GS@S3", "object_pole", "e0", i, p, c) for i, (p, c) in enumerate(zip(poles, e0_cl))]
    rows += [("GS@S3", "object_pole", "new", i, p, c) for i, (p, c) in enumerate(zip(new, new_cl))]
    rows += [("BS@S3", "other_component", "new", 0, bs_new[0], bs_cl)]
    for key, panel, side, i, p, c in rows:
        (ln,) = by_gid(fig, f"row:{key}:{panel}:{p['state']}:{side}{i}", Line2D)
        dec = figures.ctl_decisive(p, side == "new", key.split("@")[0], floor)
        assert dec == (to_hex(ln.get_color()) == figures.WARN) == (c["status"] == "FAIL"), (key, p["state"], c["status"])
        warn.append(dec)
        if key == "GS@S3" and (side == "new" or p["state"].startswith("NOT_SEEN")):
            kind = figures.ctl_edge_kind(p, side == "new", dec)
            assert styles.setdefault(kind, (ln.get_marker(), ln.get_fillstyle())) == (ln.get_marker(), ln.get_fillstyle())
            place = (round(float(ln.get_xdata()[0]), 6), round(float(ln.get_ydata()[0]), 6))
            assert place not in places, place
            places.add(place)
    assert any(warn) and not all(warn)
    assert len(set(styles.values())) == len(styles) == (10 if floor == "COMPLETE" else 9)
    leg, txt = " ".join(legend_texts(fig)), joined(fig)
    for kind in styles:
        assert kind.replace("_NOT_DECISIVE", " (not decisive)") in leg and " ".join(figures.CTL_EDGE[kind][3].split()) in leg
    assert "WARN colour: atlas CTL-1 fails on the row (decisive)" in leg
    assert ("CHANGED at 0.4500-0.0700i decides nothing (found without the controls term: controls basis ['ASSESSED', "
            f"'NOT_ASSESSED'], control floor {floor or 'not recorded'}; atlas CTL-1 UNTESTED)") in txt
    assert "MOVED at 0.4500-0.0700i decides nothing (found and compared without the controls term; atlas" in txt
    assert figures.ctl_edge_kind(poles[0], False) == "NOT_SEEN_ABOVE_LIMIT_NOT_DECISIVE"     # never decisive by default


@pytest.mark.parametrize("rec", [None, {}, {"floor_state": None}, {"floor_state": "COMPLETE"},
                                 {"floor_state": "REFINEMENT_ONLY"}, {"floor_state": "UNQUANTIFIED"}])
@pytest.mark.parametrize("lu", [True, False, None, "yes", "not recorded"])
def test_limit_usable_is_the_atlas_rule(rec, lu):
    p = {"control_recovery": rec, **({} if lu == "not recorded" else {"limit_usable": lu})}
    assert figures._limit_usable(p, "control_recovery") == atlas._limit_usable(p, "control_recovery")


def test_worst_is_the_atlas_rule():
    for n in range(4):
        for bases in itertools.product(BASES, repeat=n):
            assert figures._worst(*bases) == atlas.worst(*bases), bases


# ---------------------------------------------------------------- defects 4 and 8: fig9 forward prediction and table
def _long_record_fp():
    """Packets covering every forward-prediction case: the first; supported with PASS; not supported with FAIL;
    supported with NOT_RUN (a level unknown); supported without a record; supported with FAIL above the tolerance
    (no control term: not decisive); supported with a stored FAIL that its own levels contradict; and two packets
    stored as supported with a PASS that atlas QH-3 does not accept as supported (atlas._qh_support): 8, a support
    test on the levels of a NON_ASYMPTOTIC local ladder with one level below K_FLOOR; 9, the older layout (no local
    refinement mode) tested against a NON_ASYMPTOTIC local ladder (its local total may hold the descriptive spread)."""
    lng = make_qh_long()
    p1 = lng["packets"][0]
    pk = lambda i, t0, sup, fp: {"index": i, "window": [t0 - 50.0, t0 + 50.0], "supported": sup, **(SUP if sup else {}),
                                 "amplitude_over_A_ref": 1e-6, "amplitude_uncertainty_over_A_ref": None,
                                 "observables": {"t_peak": {"value": t0, "total": None}}, "forward_prediction": fp}
    fp = lambda st, lv, cut=None: {"status": st, "max_mismatch_levels": lv, "uses_data_before_M": cut,
                                   "max_mismatch_method": 0.001, "basis": "REFINEMENT_ONLY"}
    lng["packets"] = [p1, pk(2, 485.0, True, fp("PASS", [0.04, 0.04, 0.04], 440.0)),
                      pk(3, 635.0, False, fp("FAIL", [0.2, 0.2, 0.2], 590.0)),
                      pk(4, 700.0, True, fp("NOT_RUN", [0.02, None, 0.02])),
                      pk(5, 760.0, True, None),
                      pk(6, 820.0, True, fp("FAIL", [0.2, 0.2, 0.2], 790.0)),
                      pk(7, 880.0, True, fp("FAIL", [0.04, 0.04, 0.04], 850.0)),
                      {**pk(8, 920.0, True, fp("PASS", [0.03, 0.03, 0.03], 900.0)), "local_refinement_mode": "LEVELS",
                       "local_support_state": "SUPPORTED", "peak_over_local_uncertainty_levels": [5.0, 45.0, 50.0]},
                      {**pk(9, 960.0, True, fp("PASS", [0.03, 0.03, 0.03], 940.0)),
                       "local_refinement_state": "NON_ASYMPTOTIC"}]
    lng["supported_packets"], lng["n_packets_found"] = [1, 2, 4, 5, 6, 7, 8, 9], 9     # the stored flags
    return lng


def test_fig9_forward_prediction_is_judged_as_atlas_qh3(out, fresh, monkeypatch, cheap_qh):
    """The long-record forward prediction is judged only for supported packets after the first and decided from its
    levels exactly as atlas QH-3 decides it (oracle: atlas.targeted_claims): a verdict (with its REFINEMENT_ONLY
    basis and its numbers) only where the atlas has one; an excess without the control term, a stored status its own
    levels contradict, unknown levels and a missing record decide nothing."""
    lng = _long_record_fp()
    claims = atlas.targeted_claims({"entries": {}}, {"qh_long": lng})
    q3 = {int(c["clause"].split()[1].rstrip(":")): c for c in _clauses(claims, "QH-3", ": forward prediction")}
    assert sorted(q3) == [2, 4, 5, 6, 7]
    # the support as atlas QH-3 decides it (its 'packet k (t_peak = ...) supported' clauses): packets 8 and 9 are stored
    # as supported but not accepted by the atlas
    q3_sup = {int(c["clause"].split()[1]): c["status"] == "PASS" for c in _clauses(claims, "QH-3", ") supported: peak")}
    assert sorted(k for k, ok in q3_sup.items() if ok) == [1, 2, 4, 5, 6, 7]
    assert all(lng["packets"][k - 1]["supported"] is True for k in (8, 9))
    for j, p in enumerate(lng["packets"]):
        s, c = figures.fp_status_text(p, j == 0), q3.get(p["index"])
        assert figures.qh_support(p)[0] == q3_sup[p["index"]]
        assert figures._pk_row(p, j == 0).split()[2] == ("yes" if q3_sup[p["index"]] else "no")    # the sup column
        if j == 0:
            assert s == "- (first packet)" and c is None
        elif c is None:
            assert s == "not judged (packet not supported)" and not q3_sup[p["index"]]
        elif c["status"] in ("PASS", "FAIL"):
            assert c["basis"] == "REFINEMENT_ONLY"
            assert s.startswith(f"{c['status']} (REFINEMENT_ONLY) ")
        else:
            assert c["status"] == "UNTESTED" and not s.startswith(("PASS (", "FAIL (")), s
    monkeypatch.setattr(qhlong, "_load", _fake_load())
    write(out.results / "qh_long_packets.json", lng)
    figures.fig_qh_long(None, make_sig())
    assert figures.STATUS["fig9_qh_long.png"]["state"] == figures.DRAWN
    fig = out.saved["fig9_qh_long.png"]
    ann = {a.get_gid(): a.get_text() for a in by_gid(fig, "packet", Text) if a.get_gid().endswith(":fp")}
    assert ann == {"packet1:fp": "1\nFP -", "packet2:fp": "2\nFP PASS\n(REFINEMENT_ONLY)",
                   "packet3:fp": "3\nFP not judged\n(packet not supported)", "packet4:fp": "4\nFP NOT_RUN\n(not judged)",
                   "packet5:fp": "5\nFP not recorded", "packet6:fp": "6\nFP above tolerance\n(not decisive, REFINEMENT_ONLY)",
                   "packet7:fp": "7\nFP stored FAIL\ndisagrees with its levels",
                   "packet8:fp": "8\nFP not judged\n(packet not supported)",
                   "packet9:fp": "9\nFP not judged\n(packet not supported)"}
    # filled exactly where atlas QH-3 accepts the support: packets 8 and 9 hollow although stored as supported
    marks = {int(ln.get_gid().split(":")[0][6:]): ln for ln in by_gid(fig, "packet", Line2D)
             if ln.get_gid().endswith(("supported", "unsupported"))}
    assert sorted(marks) == list(range(1, 10))
    for k, ln in marks.items():
        assert (ln.get_fillstyle() == "full") == q3_sup[k] == ln.get_gid().endswith(":supported"), k
    txt = joined(fig)
    assert "PASS (REFINEMENT_ONLY) 0.04 + window-edge term 0.001 (data < 440 M)" in txt
    assert "above tolerance, not decisive (REFINEMENT_ONLY) 0.2 + window-edge term 0.001" in txt and "FAIL (" not in txt
    assert "stored FAIL disagrees with its levels 0.04 + window-edge term 0.001 (not judged)" in txt
    assert "0.03 (data <" not in txt                                      # no verdict for packets 8 and 9
    assert txt.count("(first packet)") == 1
    assert "9 packet(s) found, supported [1, 2, 4, 5, 6, 7]" in txt          # the title follows the atlas
    assert ("packet 8 not supported: stored as supported, not used by atlas QH-3 (the stored support is not shown on "
            "every refinement level by its own numbers)") in txt
    assert ("packet 9 not supported: stored as supported, not used by atlas QH-3 (recorded without a refinement mode "
            "against a NON_ASYMPTOTIC local ladder") in txt
    assert "stored supported_packets [1, 2, 4, 5, 6, 7, 8, 9]; supported as atlas QH-3 reads" in txt


LEVELS = [[0.03] * 3, [0.049] * 3, [0.06] * 3, [0.06, 0.01, 0.01], [0.03, None, 0.03], [0.03] * 2, None,
          [0.03, float("nan"), 0.03]]


@pytest.mark.parametrize("levels", LEVELS)
@pytest.mark.parametrize("u", [None, 0.0, 0.002, float("nan")])
@pytest.mark.parametrize("basis", ["COMPLETE", "REFINEMENT_ONLY", None])
@pytest.mark.parametrize("stored", [None, "PASS", "FAIL", "NOT_RUN"])
def test_forward_prediction_verdict_is_the_atlas_rule(levels, u, basis, stored):
    """A forward prediction is decided from its levels as atlas._levels_tol decides it, checked against the stored
    status as atlas._checked does (oracle: the atlas functions on the same numbers): a verdict with its basis only
    where the atlas has one, otherwise no verdict."""
    full = figures._judged({"status": stored, "max_mismatch_levels": levels}, u, basis)[1]
    a = atlas._checked(atlas._levels_tol("m", levels, u, rules.LOOP_IDENTITY_MAX, basis), stored)
    verdict = full.split(" ", 1)[0] if full.startswith(("PASS (", "FAIL (")) else "UNTESTED"
    assert verdict == a["status"], (full, a["clause"])
    if verdict != "UNTESTED":
        assert full.startswith(f"{verdict} ({a['basis']}) ")


@pytest.mark.parametrize("levels", [[0.03] * 3, [0.049] * 3, [0.06] * 3, [0.06, 0.01, 0.01], [0.03, None, 0.03]])
@pytest.mark.parametrize("u", [None, 0.0, 0.002, 0.005, float("nan")])
@pytest.mark.parametrize("basis", ["COMPLETE", "REFINEMENT_ONLY", None])
@pytest.mark.parametrize("stored", [None, "PASS", "FAIL", "NOT_DECISIVE"])
@pytest.mark.parametrize("m", [0.001, 0.004, None, float("nan")])
def test_fig9_forward_prediction_with_its_control_sensitivity_is_atlas_qh3(levels, u, basis, stored, m):
    """A long-record forward prediction recorded with its control sensitivity (max_mismatch_controls), its
    comparison-window edge term (max_mismatch_method) and a basis label is judged by fig9 exactly as atlas QH-3 judges
    it (oracle: atlas.targeted_claims on the same record); an unknown edge term draws no verdict."""
    lng = make_qh_long()
    p1 = lng["packets"][0]
    fp = {"status": stored, "max_mismatch_levels": levels, "max_mismatch_controls": u}
    if m is not None:
        fp["max_mismatch_method"] = m
    if basis is not None:
        fp["basis"] = basis
    p2 = {"index": 2, "window": [440.0, 590.0], "supported": True, **SUP, "amplitude_over_A_ref": 1e-6,
          "amplitude_uncertainty_over_A_ref": None, "observables": {"t_peak": {"value": 485.0, "total": None}},
          "forward_prediction": fp}
    lng["packets"], lng["supported_packets"], lng["n_packets_found"] = [p1, p2], [1, 2], 2
    c = _clauses(atlas.targeted_claims({"entries": {}}, {"qh_long": lng}), "QH-3", "packet 2: forward prediction")
    assert len(c) == 1
    full = figures.fp_status_text(p2)
    verdict = full.split(" ", 1)[0] if full.startswith(("PASS (", "FAIL (")) else "UNTESTED"
    assert verdict == c[0]["status"], (full, c[0]["clause"])
    if verdict != "UNTESTED":
        assert full.startswith(f"{verdict} ({c[0]['basis']}) "), full
        if u is not None:
            assert f"control sensitivity {figures._g(u, 2)}" in full, full
        assert f"window-edge term {figures._g(m, 2)}" in full, full
    elif m is None or u is not None and figures._num(u) is None or figures._num(m) is None:
        assert "decides nothing" in full and "not judged" in full, full


def test_packet_table_prints_unknown_levels_and_no_number_after_a_non_verdict():
    """The worst mismatch level is the maximum of three known levels, otherwise every level with the unknown named;
    a status other than a verdict carries no number; '-' only for the first packet, 'not recorded' otherwise."""
    p = {"index": 2, "window": [440.0, 590.0], "supported": True, **SUP, "amplitude_over_A_ref": 1e-5,
         "amplitude_uncertainty_over_A_ref": 1e-9,
         "identity_check": {"status": "PASS", "max_mismatch_levels": [0.03, None, 0.03]},
         "forward_prediction": {"status": "NOT_RUN", "max_mismatch_levels": [0.02, float("nan"), 0.02],
                                "uses_data_before_M": 440.0, "max_mismatch_method": 0.001},
         "amplitude_ratio_to_previous": {"value": 0.01, "relative_uncertainty": 0.001},
         "spacing_t_peak": {"value": 160.0, "uncertainty": 0.01}}
    row = figures._pk_row(p)
    assert "PASS 0.03/unknown/0.03 (worst unknown)" in row and "PASS 0.03 " not in row
    assert row.endswith("NOT_RUN: not judged") and "0.02" not in row and "data <" not in row
    p["identity_check"]["max_mismatch_levels"] = [0.03, 0.9, 0.03]
    assert "PASS 0.9 " in figures._pk_row(p)
    p["identity_check"] = {"status": "NOT_RUN", "max_mismatch_levels": [0.07, 0.07, 0.07]}
    assert figures._check_text(p["identity_check"]) == "NOT_RUN" and "0.07" not in figures._pk_row(p)
    p["identity_check"] = {"status": "PASS", "max_mismatch_levels": [0.03, 0.9, 0.03]}
    p["forward_prediction"] = {"status": "PASS", "max_mismatch_levels": [0.01, 0.03, 0.02], "uses_data_before_M": 440.0,
                               "max_mismatch_method": 0.001, "basis": "REFINEMENT_ONLY"}
    assert figures._pk_row(p).endswith("PASS (REFINEMENT_ONLY) 0.03 + window-edge term 0.001 (data < 440 M)")
    p["forward_prediction"].pop("max_mismatch_method")          # no edge term recorded: no verdict, no number
    assert figures._pk_row(p).endswith("PASS: not judged (the comparison-window edge term is not recorded: an unknown "
                                       "method term decides nothing)")
    p["forward_prediction"] = {"status": "FAIL", "max_mismatch_levels": [0.2, 0.3, 0.1], "uses_data_before_M": 440.0,
                               "max_mismatch_method": 0.001, "basis": "REFINEMENT_ONLY"}
    assert figures._pk_row(p).endswith("above tolerance, not decisive (REFINEMENT_ONLY) 0.3 + window-edge term 0.001")
    nd = {"status": "NOT_DECISIVE", "max_mismatch_levels": [0.029] * 3, "uses_data_before_M": 440.0,
          "max_mismatch_controls": 4e-5, "max_mismatch_method": 0.023, "basis": "COMPLETE"}
    row = figures._pk_row({**p, "forward_prediction": nd})        # within the tolerance; only its terms reach it
    assert row.endswith("within tolerance only without its terms, not decisive (COMPLETE) 0.029 + control "
                        "sensitivity 4e-05 + window-edge term 0.023") and "above tolerance" not in row
    assert figures._fp_text(nd)[0] == "within tolerance only\nwithout its terms (not decisive, COMPLETE)"
    p["forward_prediction"]["max_mismatch_levels"] = [0.2, None, 0.1]
    assert figures._pk_row(p).endswith("FAIL with levels 0.2/unknown/0.1 (worst unknown) + window-edge term 0.001: "
                                       "not judged")
    p["supported"] = False
    assert figures._pk_row(p).endswith("not judged (packet not supported)")
    bare = {"index": 3, "supported": True, **SUP}
    assert figures._pk_row(bare).count("not recorded") == 4 and "(first packet)" not in figures._pk_row(bare)
    first = figures._pk_row(bare, first=True)
    assert first.endswith("- (first packet)") and "not recorded" not in first
    assert figures._levels_text({"max_mismatch_levels": [0.1, 0.2]}) == "0.1/0.2 (worst unknown)"
    assert figures._levels_text({}) == "levels unknown"
    assert figures._check_text({"max_mismatch_levels": [0.1] * 3}) == "status not recorded"


# ---------------------------------------------------------------- defect 5: fig7 first-packet time
def _qh_pulses(ladder="CONVERGED", sn=0.4, method=True, controls="ASSESSED", dt=0.9, state="COMPLETED",
               interp="ASSESSED", idt=0.0):
    """A first QH packet whose time and amplitude terms are set alike (atlas._amp_sigma reads the amplitude as
    t1_uncertainty should read the time): refinement sn, timing method 1.2 (|t - t_crest|), controls dt, interpolation
    idt (re-audit I2-F4; interp None: no record)."""
    p = {"t": 325.0, "t_crest": 326.2 if method else None, "amplitude_over_A_ref": 1.0,
         "sigma_method_amplitude_over_A_ref": 1.2 if method else None,
         "t_levels": {"state": ladder, "sigma_num": sn}, "a_levels": {"state": ladder, "sigma_num": sn}}
    pu = {"search_state": state, "pulses": [p]}
    if controls is not None:
        pu["controls"] = {"state": controls, "sum_abs_dt": [dt], "sum_rel_da": [dt]}
    if interp is not None:
        pu["interpolation"] = {"state": interp, "abs_dt": [idt], "rel_da": [idt]}
    return pu


@pytest.mark.parametrize("ladder, sn", [("CONVERGED", 0.4), ("CONVERGED", None), ("NON_ASYMPTOTIC", 0.4)])
@pytest.mark.parametrize("method", [True, False])
@pytest.mark.parametrize("controls, dt", [("ASSESSED", 0.9), ("ASSESSED", None), ("NOT_ASSESSED", 0.9), (None, None)])
@pytest.mark.parametrize("interp, idt", [("ASSESSED", 0.1), ("ASSESSED", None), ("NOT_ASSESSED", 0.1), (None, None)])
def test_first_packet_time_uncertainty_has_the_atlas_terms(ladder, sn, method, controls, dt, interp, idt):
    """The first-packet time uncertainty has the terms atlas._amp_sigma uses for the amplitude (refinement of a
    CONVERGED ladder, timing method, controls and interpolation when ASSESSED) and its basis: COMPLETE with both the
    controls and the interpolation term, REFINEMENT_ONLY without either, unknown (never zero) when a term is unknown
    (re-audit I2-F4: an interpolation term that lost the packet is unknown, not zero)."""
    pu = _qh_pulses(ladder, sn, method, controls, dt, interp=interp, idt=idt)
    u, basis, missing = figures.t1_uncertainty(pu)
    ua, ba = atlas._amp_sigma({"pulses": pu}, 0)
    assert basis == ba and (u is None) == (ua is None) == bool(missing)
    assert ("interpolation" in missing) == (interp == "ASSESSED" and idt is None)
    if u is not None:
        want = 0.4 + 1.2 + (0.9 if controls == "ASSESSED" else 0.0) + (0.1 if interp == "ASSESSED" else 0.0)
        assert u == pytest.approx(ua) == pytest.approx(want)
        assert basis == ("COMPLETE" if controls == interp == "ASSESSED" else "REFINEMENT_ONLY")


@pytest.mark.parametrize("controls, dt, want", [("ASSESSED", 0.9, "COMPLETE"), ("NOT_ASSESSED", 0.9, "REFINEMENT_ONLY"),
                                                ("ASSESSED", None, None)])
def test_fig7_first_packet_bar_is_drawn_on_its_basis(out, fresh, controls, dt, want):
    """The bar is solid only on a COMPLETE basis (refinement 0.4 + timing method 1.2 + controls 0.9 = 2.5), dashed
    and noted REFINEMENT_ONLY without the controls term (1.6), absent and noted when a term is unknown."""
    lib, sig = make_lib(), make_sig()
    sig["entries"]["qh-a"]["pulses"] = _qh_pulses(controls=controls, dt=dt)
    figures.fig_trends(lib, sig)
    fig = out.saved["fig7_trends.png"]
    bars, txt = by_gid(fig, "trend_unc:qh-a", LineCollection), joined(fig)
    if want is None:
        assert not bars and not by_gid(fig, "trend_spread:qh-a")
        assert "first-packet time uncertainty unknown (controls unknown) (no bar)" in txt
        return
    (bar,) = bars
    assert bar.get_gid() == f"trend_unc:qh-a:{want}"
    (seg,) = bar.get_segments()
    assert (seg[1][1] - seg[0][1]) / 2 == pytest.approx(2.5 if want == "COMPLETE" else 1.6)
    assert (bar.get_linestyle()[0][1] is None) == (want == "COMPLETE")
    assert ("first-packet time bar REFINEMENT_ONLY (dashed)" in txt) == (want == "REFINEMENT_ONLY")


def test_fig7_undetermined_slowest_pole_is_a_lower_limit(out, fresh):
    """classify._trapping: a component whose cavity-pole status is unknown decays more slowly than every confirmed
    pole, so the slowest cavity pole is UNDETERMINED.  Fig 7 then draws the slowest confirmed pole's decay time as an
    open triangle with an upward arrow (a lower limit, no bar), never as the slowest pole, and names the component."""
    lib, sig = make_lib(), make_sig()
    sig["entries"]["wh-a"]["class"]["trapping"] = {
        "slowest_state": "UNDETERMINED", "slowest_decay_time": None, "slowest_confirmed_decay_time": 2.1e4,
        "slowest_undecided_components": [[0.1218677, -2.459e-7]], "slowest_over_bh_decay_time_sigma": None}
    figures.fig_trends(lib, sig)
    fig = out.saved["fig7_trends.png"]
    (pt,) = by_gid(fig, "trend_lower:wh-a", Line2D)
    assert pt.get_fillstyle() == "none" and list(pt.get_ydata()) == [pytest.approx(2.1e4)]
    assert not by_gid(fig, "trend:wh-a") and not by_gid(fig, "trend_unc:wh-a")
    txt = joined(fig)
    assert "WH 2.005: slowest cavity pole UNDETERMINED: a component whose cavity-pole status is unknown " \
           "(0.1219-2.46e-07i) decays more slowly than every confirmed pole" in txt
    assert "the slowest confirmed pole's decay time 2.1e+04 M, a lower limit (no bar)" in txt
    sig["entries"]["wh-a"]["value"] = 2.0               # off the axis: noted, not drawn
    figures.fig_trends(lib, sig)
    fig = out.saved["fig7_trends.png"]
    assert not by_gid(fig, "trend_lower:wh-a") and "decays more slowly than every confirmed pole; not drawn" in joined(fig)


@pytest.mark.parametrize("state", ["COMPLETED", "COMPLETED_REFINEMENT_ONLY", "FLOOR_UNKNOWN", None])
def test_fig7_first_packet_is_a_finding_only_after_a_completed_search(out, fresh, state):
    """The first-packet time is filled only after a COMPLETED packet search (atlas QH-1 uses first packets only
    then); otherwise hollow, the search state written beside it and noted, and the guide not anchored on it."""
    lib, sig = make_lib(), make_sig()
    _set(sig["entries"]["qh-a"]["pulses"], "search_state", state)
    figures.fig_trends(lib, sig)
    fig = out.saved["fig7_trends.png"]
    (pt,) = by_gid(fig, "trend:qh-a", Line2D)
    ann, txt = [a.get_text() for a in by_gid(fig, "trend_search:qh-a", Text)], joined(fig)
    if state == "COMPLETED":
        assert pt.get_fillstyle() == "full" and not ann and "guide only" not in txt
    else:
        assert pt.get_fillstyle() == "none" and ann == [f"search {state or 'state not recorded'}"]
        assert f"packet search {state or 'state not recorded'}: the first packet is" in txt
        assert ("positive finding NOT_RUN" in txt) == (state == "COMPLETED_REFINEMENT_ONLY")
        assert "anchor: no accepted COMPLETED search; guide only" in txt


# ---------------------------------------------------------------- defect 7: fig5 forward-prediction reason
FP5 = {"t_cut": 443.0, "status": "PASS", "basis": "COMPLETE", "max_mismatch_levels": [0.03, 0.03, 0.03],
       "max_mismatch_method": 0.001}
C2 = {"search_state": "COMPLETED", "n_separated": 2}
NOT_JUDGED = "its stored status PASS (basis COMPLETE) is not judged"


@pytest.mark.parametrize("pu, fp, n, tcut, t1, want", [
    (C2, FP5, 2, 443.0, 325.0,
     "forward prediction of the second packet PASS (REFINEMENT_ONLY) 0.03 + window-edge term 0.001"),
    (C2, {**FP5, "max_mismatch_controls": 0.01}, 2, 443.0, 325.0,
     "forward prediction of the second packet PASS (COMPLETE) 0.03 + control sensitivity 0.01 + window-edge term 0.001"),
    (C2, {**FP5, "status": "FAIL", "max_mismatch_levels": [0.2] * 3}, 2, 443.0, 325.0,
     "forward prediction of the second packet above tolerance, not decisive (REFINEMENT_ONLY) 0.2 + window-edge term "
     "0.001"),
    (C2, {**FP5, "status": "FAIL", "max_mismatch_levels": [0.2] * 3, "max_mismatch_controls": 0.01}, 2, 443.0, 325.0,
     "forward prediction of the second packet FAIL (COMPLETE) 0.2 + control sensitivity 0.01 + window-edge term 0.001"),
    (C2, {**FP5, "status": "FAIL"}, 2, 443.0, 325.0,
     "forward prediction of the second packet stored FAIL disagrees with its levels 0.03 + window-edge term 0.001 (not "
     "judged)"),
    (C2, {**FP5, "max_mismatch_method": None}, 2, 443.0, 325.0,
     "forward prediction of the second packet PASS: not judged (the comparison-window edge term is not recorded: an "
     "unknown method term decides nothing)"),
    (C2, {**FP5, "t_cut": None}, 2, None, 325.0,
     "forward prediction of the second packet PASS (REFINEMENT_ONLY) 0.03 + window-edge term 0.001 (not drawn: its "
     "t_cut is unknown)"),
    ({**C2, "search_state": "COMPLETED_REFINEMENT_ONLY"}, FP5, 2, 443.0, 325.0,
     f"forward prediction drawn for display only (the second packet is a positive finding NOT_RUN); {NOT_JUDGED}"),
    ({**C2, "search_state": "FLOOR_UNKNOWN"}, FP5, 2, 443.0, 325.0,
     f"forward prediction drawn for display only (packet search FLOOR_UNKNOWN: nothing concluded); {NOT_JUDGED}"),
    ({"search_state": "COMPLETED"}, FP5, 2, 443.0, 325.0,
     f"forward prediction drawn for display only (number of separated packets not recorded); {NOT_JUDGED}"),
    ({**C2, "n_separated": 1}, FP5, 2, 443.0, 325.0,
     f"forward prediction drawn for display only (fewer than two separated packets); {NOT_JUDGED}"),
    ({"search_state": "FLOOR_UNKNOWN", "n_separated": 1}, {**FP5, "t_cut": None}, 1, None, None,
     "forward prediction recorded, not drawn (its t_cut and first-packet time are unknown) (packet search "
     f"FLOOR_UNKNOWN: nothing concluded); {NOT_JUDGED}"),
    ({}, None, 0, None, None, "no forward prediction (packet search state not recorded: nothing concluded)"),
    ({"search_state": "FLOOR_UNKNOWN", "n_separated": 1}, None, 1, None, 325.0,
     "no forward prediction (packet search FLOOR_UNKNOWN: nothing concluded)"),
    ({**C2, "n_separated": 1}, None, 1, None, 325.0,
     "no forward prediction (fewer than two separated packets; search COMPLETED)"),
    ({"search_state": "COMPLETED_REFINEMENT_ONLY", "n_separated": 0}, None, 0, None, None,
     "no forward prediction (fewer than two separated packets; search COMPLETED_REFINEMENT_ONLY)"),
    (C2, None, 2, None, 325.0, "forward prediction not recorded"),
    ({"search_state": "COMPLETED"}, None, 1, None, 325.0,
     "forward prediction not recorded (number of separated packets not recorded)")])
def test_fig5_forward_prediction_reason_is_built_from_the_data(pu, fp, n, tcut, t1, want):
    """The second-packet forward prediction is judged (from its numbers, qh2_fp_text) only where atlas QH-2 judges it:
    two separated packets after a COMPLETED search; 'fewer than two separated packets' is said only when the search
    completed and recorded fewer than two (a negative finding); a search that did not complete concludes nothing; a
    recorded prediction is never 'none'."""
    s = figures._fp_title(pu, fp, n, tcut, t1)
    assert s == want
    ns, done = pu.get("n_separated"), str(pu.get("search_state")).startswith("COMPLETED")
    assert ("fewer than two separated" in s) == (done and ns is not None and ns < 2)
    assert s.startswith("forward prediction of the second packet") == (
        fp is not None and pu.get("search_state") == "COMPLETED" and (ns or 0) >= 2)


@pytest.mark.parametrize("case", ["two_packets_no_fp", "search_floor_unknown"])
def test_fig5_title_states_what_the_data_say(out, fresh, cheap_qh, case):
    lib, sig = make_lib(), make_sig()
    qa = sig["entries"]["qh-a"]
    if case == "two_packets_no_fp":
        qa["qh_loop"] = {"identity_check": {"status": "PASS"}}
        want = "QH E_Pl M=1e+08: forward prediction not recorded"
    else:
        qa["pulses"] = {"search_state": "FLOOR_UNKNOWN", "pulses": qa["pulses"]["pulses"][:1]}
        qa["qh_loop"] = {}
        want = "QH E_Pl M=1e+08: no forward prediction (packet search FLOOR_UNKNOWN: nothing concluded)"
    figures.fig_qh(lib, sig)
    txt = joined(out.saved["fig5_qh.png"])
    assert want in txt and "fewer than two" not in txt


def test_fig8_floor_note_is_built_from_the_rows():
    """re-audit I5-3: fig8 said 'Control records carry no systematic controls (NOT_ASSESSED)' whatever controls.json
    held; the note is now built from each row's control_floor_L."""
    rows = {"GS@S3": {"control_floor_L": {"state": "COMPLETE", "controls": "ASSESSED"}},
            "WH@S5": {"control_floor_L": {"state": "COMPLETE", "controls": "ASSESSED"}}}
    assert figures.ctl_floor_note(rows) == ("Every control record carries its own systematic controls "
                                            "(COMPLETE L floors).")
    rows["WH@S5"]["control_floor_L"] = {"state": "REFINEMENT_ONLY", "controls": "NOT_ASSESSED",
                                        "controls_reason": "no re-run block root S5-B0"}
    rows["QH@O120"] = {}
    note = figures.ctl_floor_note(rows)
    assert "QH@O120 (not recorded: controls not recorded)" in note
    assert "WH@S5 (REFINEMENT_ONLY: controls NOT_ASSESSED, no re-run block root S5-B0)" in note
    assert "GS@S3" not in note and "Every control record" not in note
    assert figures.ctl_floor_note({}) == "No control record."
