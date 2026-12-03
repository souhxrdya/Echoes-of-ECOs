"""Evidence-based classes of the late response.

Classes, strongest first (the label is the strongest class whose whole evidence set passes; weaker classes
that also pass are listed; a criterion that was not run is not a criterion that passed):

CLEAN_ECHO_TRAIN        >= 3 separated, pulse-like packets after t_c(8), count stable across levels,
                        spacing scatter <= 25%, spacing consistent with an independent loop delay.
                        A point meeting the pulse criteria without a loop-delay test is
                        INCONCLUSIVE(UNTESTABLE), never a weaker class.
TRAPPED_RESONANCE       cavity structure; late residual resolved; its long-lived ringing is carried by
                        stable time-domain components that are cavity poles: consistent with a verified
                        library mode (waveform route vs complex-plane root), or with the first-order
                        cavity condition of the exported reflection coefficients; no echo train.
STELLAR_RESPONSE        no photon-sphere cavity and no sharp interface; residual resolved in P or R; no
                        late component other than the BH ringdown itself (the late residual is the
                        removal of BH ringing: BH_DEFICIT confirmed).
WEAK_DELAYED_CORRECTION residual resolved in L, first packet after t_c(8), at most two separated packets
                        (no regularity test possible), peak below WEAK_AMPLITUDE x A_ref.
NO_RESOLVED_DEVIATION   residual below 10x its floor in P, R and L.
INCONCLUSIVE(reason)    LIBRARY_GATE (entry not accepted by the library), UNTESTABLE, CONFLICTING.

Structure (cavity or not) decides admissibility only; it is stated with its basis.
"""
from __future__ import annotations

from typing import List, Optional

from . import rules
from .ringing import BH_QNM

PASS, FAIL, NOT_RUN, NA = "PASS", "FAIL", "NOT_RUN", "NOT_APPLICABLE"

STRUCTURE = {
    "GS": {"cavity": True, "basis": "shell radius a = M/C <= 2.5 M lies inside the exterior photon-sphere barrier "
           "(r = 3M); the regular de Sitter centre reflects totally (|R_interface| = 1 on the exported grid)"},
    "WH": {"cavity": True, "basis": "throat r0 < 3M lies inside the photon-sphere barrier on each side; the "
           "delta throat and the opposite exterior reflect (exported R_interface)"},
    "QH": {"cavity": True, "basis": "Schwarzschild exterior (photon-sphere barrier) with the OWA reflectivity "
           "|R| = exp(-4 pi |omega|) at the near-horizon boundary"},
    "BS": {"cavity": False, "basis": "mini boson star: no photon sphere (compactness well below 1/3; library "
           "background) and no sharp interface (interface_kind NO_SHARP_INTERFACE)"},
}


def _crit(name, status, value=None, note=""):
    return {"criterion": name, "status": status, "value": value, "note": note}


def classify(entry, sig: dict) -> dict:
    model = entry.model
    cav = STRUCTURE[model]["cavity"]
    win = sig["windows"]
    res_L = win["L"]["resolved"]
    res_P, res_R = win["P"]["resolved"], win["R"]["resolved"]
    pulses = sig["pulses"]
    ring = sig["ringing"]
    warn = sig["warnings"]
    out = {"structure": STRUCTURE[model], "tables": {}, "weaker_satisfied": [], "would_upgrade_if": []}
    if not entry.usable_for_claims:
        out.update(label="INCONCLUSIVE", reason="LIBRARY_GATE: " + "; ".join(entry.reasons))
        return out

    # ---- CLEAN_ECHO_TRAIN
    n_sep = pulses["n_separated"]
    first_after = pulses["first_pulse_after_onset"]
    loop_test = sig.get("echo_loop_test")
    clean = [
        _crit("cavity structure", PASS if cav else FAIL),
        _crit(">= 3 separated packets", PASS if n_sep >= rules.TRAIN_MIN_PULSES else FAIL, n_sep),
        _crit("pulse-like (FWHM <= 0.5 spacing)", NA if n_sep < 2 else (PASS if pulses["pulse_like"] else FAIL),
              pulses["pulse_like"]),
        _crit("spacing scatter <= 0.25", NA if pulses["spacing_scatter"] is None else
              (PASS if pulses["spacing_scatter"] <= rules.SPACING_SCATTER else FAIL), pulses["spacing_scatter"]),
        _crit("count stable across levels", PASS if pulses["count_stable_across_levels"] else FAIL,
              pulses["count_per_level"]),
        _crit("first packet after t_c(8)", NA if first_after is None else (PASS if first_after else FAIL)),
        _crit("spacing consistent with loop delay", NOT_RUN if loop_test is None else loop_test["status"],
              None if loop_test is None else loop_test.get("value")),
    ]
    out["tables"]["CLEAN_ECHO_TRAIN"] = clean
    core = all(c["status"] == PASS for c in clean[:6])

    # ---- TRAPPED_RESONANCE
    cav_poles = [c for c in ring.get("stable_components", []) if c.get("cavity_pole")]
    assoc = sig["spectral"]["L"].get("n_peaks_associated_with_verified_modes", 0)
    trapped = [
        _crit("cavity structure", PASS if cav else FAIL),
        _crit("late residual resolved (L)", PASS if res_L else FAIL, win["L"]["snr_num"]),
        _crit("(a) stable late components that are cavity poles", PASS if cav_poles else FAIL,
              [c["omega"] for c in cav_poles]),
        _crit("(b) >= 2 late spectral peaks associated with verified modes", PASS if assoc >= 2 else FAIL, assoc),
        _crit("no echo train", PASS if not core else FAIL),
        _crit("first feature after t_c(8)", NA if first_after is None else (PASS if first_after else FAIL)),
    ]
    out["tables"]["TRAPPED_RESONANCE"] = trapped
    trapped_ok = (trapped[0]["status"] == PASS and trapped[1]["status"] == PASS and
                  PASS in (trapped[2]["status"], trapped[3]["status"]) and trapped[4]["status"] == PASS and
                  trapped[5]["status"] in (PASS, NA))

    # ---- STELLAR_RESPONSE
    deficit = warn["BH_DEFICIT_L"]["state"]
    late_non_bh = [c for c in ring.get("stable_components", []) if not c.get("bh_qnm_like")]
    stellar = [
        _crit("no photon-sphere cavity, no sharp interface", PASS if not cav else FAIL),
        _crit("residual resolved in P or R", PASS if (res_P or res_R) else FAIL),
        _crit("no late component other than the BH ringdown", PASS if not late_non_bh else FAIL,
              [c["omega"] for c in late_non_bh]),
        _crit("late residual is BH-ringdown removal (BH_DEFICIT confirmed in L)",
              PASS if deficit == "CONFIRMED" else FAIL, deficit),
    ]
    out["tables"]["STELLAR_RESPONSE"] = stellar
    stellar_ok = all(c["status"] == PASS for c in stellar)

    # ---- WEAK_DELAYED_CORRECTION
    peak = sig["amplitudes"]["A_res_L"]["value"]
    weak = [
        _crit("residual resolved in L", PASS if res_L else FAIL, win["L"]["snr_num"]),
        _crit("first packet after t_c(8)", NA if first_after is None else (PASS if first_after else FAIL)),
        _crit("at most two separated packets", PASS if n_sep <= 2 else FAIL, n_sep),
        _crit(f"peak below {rules.WEAK_AMPLITUDE:g} A_ref", PASS if peak < rules.WEAK_AMPLITUDE else FAIL, peak),
        _crit("not a trapped resonance", PASS if not trapped_ok else FAIL),
    ]
    out["tables"]["WEAK_DELAYED_CORRECTION"] = weak
    weak_ok = all(c["status"] in (PASS,) for c in weak) and cav

    # ---- NO_RESOLVED_DEVIATION
    nrd_ok = all(win[w]["resolved"] is False for w in ("P", "R", "L"))
    out["tables"]["NO_RESOLVED_DEVIATION"] = [_crit("residual below 10x floor in P, R, L", PASS if nrd_ok else FAIL)]

    if cav_poles:
        dom = max(cav_poles, key=lambda c: c["amplitude_at_start_over_A_ref"])
        slow = max(cav_poles, key=lambda c: c["decay_time"])
        out["trapping"] = {"dominant_pole": dom["omega"], "dominant_decay_time": dom["decay_time"],
                           "slowest_pole": slow["omega"], "slowest_decay_time": slow["decay_time"],
                           "slowest_over_bh_decay_time": slow["decay_time"] * abs(BH_QNM.imag),
                           "qualifier": ("long-lived (slowest cavity pole decays >= 2x slower than the BH ringdown)"
                                         if slow["decay_time"] * abs(BH_QNM.imag) >= 2.0 else
                                         "short-lived (cavity poles decay about as fast as the BH ringdown)")}
    passed = [name for name, ok in (("TRAPPED_RESONANCE", trapped_ok), ("STELLAR_RESPONSE", stellar_ok),
                                    ("WEAK_DELAYED_CORRECTION", weak_ok), ("NO_RESOLVED_DEVIATION", nrd_ok)) if ok]
    if core and clean[6]["status"] == PASS:
        out.update(label="CLEAN_ECHO_TRAIN", reason="")
        out["weaker_satisfied"] = passed
    elif core:
        out.update(label="INCONCLUSIVE", reason="UNTESTABLE: pulse criteria met, loop-delay consistency "
                                                f"{clean[6]['status']}")
        out["would_upgrade_if"] = ["spacing consistent with an independent loop delay"]
    elif passed:
        out.update(label=passed[0], reason="")
        out["weaker_satisfied"] = passed[1:]
    else:
        out.update(label="INCONCLUSIVE", reason="UNTESTABLE: no class has its whole evidence set")
        out["would_upgrade_if"] = sorted({f"{k}: {c['criterion']}" for k, tab in out["tables"].items() for c in tab
                                          if c["status"] in (FAIL, NOT_RUN)})
    return out
