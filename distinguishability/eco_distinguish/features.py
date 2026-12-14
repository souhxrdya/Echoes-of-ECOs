"""Stage-3 signatures compared one observable at a time (METHOD.md, sec. 9).

Each observable is read from ``signatures/results/signatures.json`` with its own stage-3 uncertainty and is labelled
by what extracting it from a waveform needs.  A pair difference is decided with the stage-3 rule
(``evidence.decide`` with ``within_rule``: BEYOND = the observable separates the pair, WITHIN = it does not, at
K_SIG = 3; LEVEL_DEPENDENT when the levels disagree).  An observable missing for either member is MISSING, never zero;
a missing ringing component is not evidence against a model.  No combined feature vector is formed.
"""
from __future__ import annotations

import math
from typing import Optional

from eco_signatures import evidence as ev3

# What extracting the observable from data needs (or loses when unknown).
NEEDS = {
    "source_clock": "a known source time (absolute arrival time)",
    "bh_template": "the matched BH waveform (mass, time, amplitude and phase) to form the residual",
    "mass": "the mass (scales as 1/M or M)",
    "mass_invariant": "nothing about the mass (a dimensionless ratio)",
    "window_in_M": ("a window fixed in t / M from the source time (so the source time and the mass): an equal-mass "
                    "diagnostic of that window, since a mass rescaling moves the window across the signal"),
    "amplitude_ratio": "nothing about the overall amplitude (a ratio of two amplitudes in one record)",
    "model_internal": "the model itself: not measured by any waveform comparison",
}

OBSERVABLES = [
    # name, label, needs, how to read it
    ("onset_1e-3", "residual onset (|R| > 1e-3 A_ref), t / M", ("source_clock", "bh_template", "mass")),
    ("A_res_PR", "prompt residual peak / A_ref", ("source_clock", "bh_template", "window_in_M", "amplitude_ratio")),
    ("A_res_L", "late residual peak / A_ref", ("source_clock", "bh_template", "window_in_M", "amplitude_ratio")),
    ("t_peak_res_L", "late residual peak time, t / M", ("source_clock", "bh_template", "mass")),
    ("first_packet_t", "first separated residual packet, t / M", ("source_clock", "bh_template", "mass")),
    ("packet_spacing", "spacing of the first two packets, / M", ("bh_template", "mass")),
    ("dominant_re", "dominant late component Re(M omega)", ("bh_template", "mass")),
    ("dominant_im", "dominant late component Im(M omega)", ("bh_template", "mass")),
    ("dominant_Q", "dominant late component Q = Re/(2|Im|)", ("bh_template", "mass_invariant")),
    ("class", "stage-3 class", ("model_internal",)),
    ("x_interface", "interface tortoise position x / M", ("model_internal",)),
]


def _num(x) -> Optional[float]:
    return float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) else None


def _scalar(rec: Optional[dict]) -> Optional[dict]:
    """A stage-3 scalar record -> {v, lad, u_other, basis}; None when absent or without a value."""
    if not isinstance(rec, dict) or _num(rec.get("value")) is None:
        return None
    lad = {"state": rec.get("state"), "sigma_num": rec.get("sigma_num"), "levels": rec.get("levels")}
    return {"v": float(rec["value"]), "lad": lad, "u_other": _num(rec.get("sigma_other")),
            "basis": rec.get("basis"), "u": _num(rec.get("sigma_total"))}


def _component_scalar(c: dict, part: str) -> dict:
    lad = c.get(part) or {}
    other = 0.0
    for k in (f"sigma_method_{part}", f"sigma_controls_{part}", f"sigma_interp_{part}"):
        v = _num(c.get(k))
        if v is None:
            return {"v": c["omega"][0 if part == "re" else 1], "lad": lad, "u_other": None, "basis": None, "u": None}
        other += v
    v = float(c["omega"][0 if part == "re" else 1])
    sig = _num(lad.get("sigma_num"))
    return {"v": v, "lad": {"state": lad.get("state"), "sigma_num": sig, "levels": lad.get("levels")},
            "u_other": other, "basis": "COMPLETE" if c.get("controls_state") == "ASSESSED" and
            c.get("interp_state") == "ASSESSED" else "REFINEMENT_ONLY",
            "u": None if sig is None else sig + other}


def _q_scalar(re: dict, im: dict) -> dict:
    """Q = Re / (2 |Im|) with linear propagation; levels from the component's levels."""
    q = re["v"] / (2.0 * abs(im["v"]))
    lv = None
    lr, li = re["lad"].get("levels"), im["lad"].get("levels")
    if isinstance(lr, list) and isinstance(li, list) and len(lr) == 3 and len(li) == 3 and all(
            _num(a) is not None and _num(b) not in (None, 0.0) for a, b in zip(lr, li)):
        lv = [a / (2.0 * abs(b)) for a, b in zip(lr, li)]
    sr, si = _num(re["lad"].get("sigma_num")), _num(im["lad"].get("sigma_num"))
    st = re["lad"].get("state") if re["lad"].get("state") == im["lad"].get("state") else (
        ev3.UNQUANTIFIED if ev3.UNQUANTIFIED in (re["lad"].get("state"), im["lad"].get("state")) else
        ev3.NON_ASYMPTOTIC)
    sig = None if sr is None or si is None else abs(q) * (sr / abs(re["v"]) + si / abs(im["v"]))
    uo = None if re["u_other"] is None or im["u_other"] is None else \
        abs(q) * (re["u_other"] / abs(re["v"]) + im["u_other"] / abs(im["v"]))
    return {"v": q, "lad": {"state": st, "sigma_num": sig, "levels": lv}, "u_other": uo, "basis": re["basis"],
            "u": None if sig is None or uo is None else sig + uo}


def dominant_component(entry: dict) -> Optional[dict]:
    """The stable late component with the largest starting amplitude that is not BH-QNM-like (None if none)."""
    comps = [c for c in (entry.get("ringing", {}).get("stable_components") or []) if not c.get("bh_qnm_like")]
    if not comps:
        return None
    return max(comps, key=lambda c: abs(_num(c.get("amplitude_at_start_over_A_ref")) or 0.0))


def entry_features(entry: dict) -> dict:
    """The observables of one stage-3 entry record (None = missing)."""
    out = {}
    on = (entry.get("onset") or {}).get("measured") or {}
    out["onset_1e-3"] = _scalar(on.get("0.001"))
    amp = entry.get("amplitudes") or {}
    out["A_res_PR"] = _scalar(amp.get("A_res_PR"))
    out["A_res_L"] = _scalar(amp.get("A_res_L"))
    out["t_peak_res_L"] = _scalar(amp.get("t_peak_res_L"))
    pulses = (entry.get("pulses") or {}).get("pulses") or []

    def pulse_t(p):
        # stage 3 grades packet times on their refinement levels only: controls, interpolation and method terms are
        # not assessed, so a difference can be found WITHIN but never SEPARATES (REFINEMENT_ONLY, NOT_DECISIVE)
        lv = p.get("t_levels") or {}
        return {"v": float(p["t"]), "lad": {"state": lv.get("state"), "sigma_num": lv.get("sigma_num"),
                                            "levels": lv.get("levels")},
                "u_other": 0.0, "basis": "REFINEMENT_ONLY", "u": _num(lv.get("sigma_num"))}

    out["first_packet_t"] = pulse_t(pulses[0]) if pulses else None
    if len(pulses) >= 2:
        a, b = pulse_t(pulses[0]), pulse_t(pulses[1])
        lv = None
        if all(isinstance(x["lad"].get("levels"), list) and len(x["lad"]["levels"]) == 3 for x in (a, b)):
            lv = [y - x for x, y in zip(a["lad"]["levels"], b["lad"]["levels"])]
        sa, sb = _num(a["lad"].get("sigma_num")), _num(b["lad"].get("sigma_num"))
        st = a["lad"].get("state") if a["lad"].get("state") == b["lad"].get("state") else ev3.NON_ASYMPTOTIC
        out["packet_spacing"] = {"v": b["v"] - a["v"],
                                 "lad": {"state": st, "sigma_num": None if sa is None or sb is None else sa + sb,
                                         "levels": lv},
                                 "u_other": None if a["u_other"] is None or b["u_other"] is None else
                                 a["u_other"] + b["u_other"], "basis": a["basis"], "u": None}
    else:
        out["packet_spacing"] = None
    dom = dominant_component(entry)
    if dom is not None:
        re, im = _component_scalar(dom, "re"), _component_scalar(dom, "im")
        out["dominant_re"], out["dominant_im"] = re, im
        out["dominant_Q"] = _q_scalar(re, im)
        out["dominant_mode"] = (dom.get("matched_mode") or {}).get("branch_id") if dom.get("matched_mode") else None
    else:
        out["dominant_re"] = out["dominant_im"] = out["dominant_Q"] = None
        out["dominant_mode"] = None
    out["class"] = (entry.get("class") or {}).get("label")
    out["x_interface"] = _num((entry.get("onset") or {}).get("x_interface"))
    out["components"] = [{"omega": c["omega"], "Q": _num(c.get("quality")), "bh_qnm_like": bool(c.get("bh_qnm_like")),
                          "amplitude_over_A_ref": _num(c.get("amplitude_at_start_over_A_ref")),
                          "mode": (c.get("matched_mode") or {}).get("branch_id") if c.get("matched_mode") else None}
                         for c in (entry.get("ringing", {}).get("stable_components") or [])]
    return out


def _decide(a: dict, b: dict) -> dict:
    q = a["v"] - b["v"]
    la, lb = a["lad"].get("levels"), b["lad"].get("levels")
    ql = None
    if isinstance(la, list) and isinstance(lb, list) and len(la) == 3 and len(lb) == 3 and all(
            _num(x) is not None and _num(y) is not None for x, y in zip(la, lb)):
        ql = [x - y for x, y in zip(la, lb)]
    uo = None if a["u_other"] is None or b["u_other"] is None else a["u_other"] + b["u_other"]
    d = ev3.decide(ev3.within_rule(), q, uo, [a["lad"], b["lad"]], ql)
    st = d["state"]
    if st == ev3.BEYOND and not (a.get("basis") == "COMPLETE" and b.get("basis") == "COMPLETE"):
        st = "NOT_DECISIVE"
    return {"difference": q, "state": {ev3.BEYOND: "SEPARATES", ev3.WITHIN: "WITHIN"}.get(st, st or "UNQUANTIFIED"),
            "mode": d["refinement_mode"], "u_used": d["uncertainty"]}


def compare(fa: dict, fb: dict) -> list:
    """One row per observable for the pair (a, b)."""
    rows = []
    for name, label, needs in OBSERVABLES:
        xa, xb = fa.get(name), fb.get(name)
        row = {"observable": name, "label": label, "needs": list(needs)}
        if name in ("class",):
            row.update(a=xa, b=xb, state="MISSING" if xa is None or xb is None else
                       ("SAME" if xa == xb else "DIFFERENT"))
        elif name == "x_interface":
            row.update(a=xa, b=xb, state="MISSING" if xa is None or xb is None else "MODEL_INTERNAL")
        elif xa is None or xb is None:
            row.update(a=None if xa is None else xa["v"], b=None if xb is None else xb["v"], state="MISSING")
        else:
            row.update(a=xa["v"], b=xb["v"], u_a=xa.get("u"), u_b=xb.get("u"), **_decide(xa, xb))
        rows.append(row)
    return rows
