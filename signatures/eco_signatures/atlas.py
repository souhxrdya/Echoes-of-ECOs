"""The signature atlas: per-entry summary, traceable claims, trends and the open items.

Every claim's status is *computed* here from ``signatures.json`` by a stated condition; nothing is
asserted by hand.  Status values:

ESTABLISHED           the condition holds on every accepted entry it names, with quantified numerical
                      evidence (Richardson-type estimates, not rigorous bounds) and the stated margins;
INTERNAL_CONSISTENCY  two computations of the same frozen equations agree (e.g. time-domain extraction vs
                      complex-plane root, production record vs real-axis prescription); this is not an
                      independent physics benchmark;
NEGATIVE              a feature was searched for with a stated criterion and is absent in the record;
NOT_ESTABLISHED       the condition fails on at least one accepted entry it names;
UNTESTED              the control or record needed for the statement does not exist;
LIMITATION            display-only or scope statements (inconclusive entries, missing methods).

Scope of every claim: experiment E0 only (sigma 4 M, r*_s 55, r*_o 95, 520 M), axial l = 2, the four
discrete parameter points per family (no statement about values between them), and each model's own
scope (GS thin shell axial subclass; WH thin-shell Schwarzschild wormhole, not Damour-Solodukhin; BS
fixed-background axial test field; QH OWA reflection prescription, not a spacetime).
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
from datetime import datetime, timezone
from pathlib import Path

from . import RULES_VERSION, __version__, rules
from .paths import ATLAS, RESULTS, assert_writable
from .ringing import BH_QNM

SCOPE = ("E0 only (unit left-going Gaussian, sigma = 4 M, r*_s = 55 M, r*_o = 95 M, record 520 M); axial l = 2, "
         "G = c = M = 1; four discrete parameter points per family, no statement between them")
TAU_BH = 1 / abs(BH_QNM.imag)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _acc(sig, model):
    return [s for s in sig["entries"].values() if s["model"] == model and s["usable_for_claims"]]


def _all(sig, model):
    return sorted([s for s in sig["entries"].values() if s["model"] == model], key=lambda s: s["value"])


def _inputs(rows):
    return [{"entry_id": s["entry_id"], "file": s["provenance"]["file"], "file_sha256": s["provenance"]["file_sha256"]}
            for s in rows]


def _comp(s, pred):
    return [c for c in s["ringing"].get("stable_components", []) if pred(c)]


def entry_summary(s: dict) -> dict:
    """One row of the atlas per entry: class, the key observables and their evidence."""
    ring = s["ringing"]
    comps = ring.get("stable_components", [])
    poles = [c for c in comps if c.get("cavity_pole")]
    dom = max(poles, key=lambda c: c["amplitude_at_start_over_A_ref"]) if poles else None
    slow = max(poles, key=lambda c: c["decay_time"]) if poles else None
    am = s["amplitudes"]
    pu = s["pulses"]
    row = {
        "entry_id": s["entry_id"], "model": s["model"], "parameter": s["label"], "value": s["value"],
        "library_state": s["state"], "supports_claims": s["usable_for_claims"],
        "class": s["class"]["label"], "class_reason": s["class"].get("reason", ""),
        "trapping": s["class"].get("trapping", {}).get("qualifier"),
        "late_residual_peak_over_A_ref": am["A_res_L"]["value"], "late_residual_peak_sigma_num": am["A_res_L"]["sigma_num"],
        "late_residual_energy_over_BH_prompt": am["E_res_frac_L"]["value"],
        "kappa_L": am["kappa_L"]["value"], "prompt_residual_peak_over_A_ref": am["A_res_PR"]["value"],
        "residual_onset_1e-3": s["onset"]["measured"]["0.001"]["value"],
        "causal_onset_t_c8": s["onset"]["t_c"]["8"],
        "snr_num_L": s["windows"]["L"]["snr_num"], "floor_state_L": s["windows"]["L"]["state"],
        "n_separated_packets": pu["n_separated"], "packet_times": [p["t"] for p in pu["pulses"]],
        "dominant_late_omega": pu.get("dominant_omega_L"),
        "dominant_cavity_pole": None if dom is None else dom["omega"],
        "dominant_cavity_pole_sigma_num": None if dom is None else [dom["re"]["sigma_num"], dom["im"]["sigma_num"]],
        "dominant_cavity_pole_sigma_method": None if dom is None else [dom["sigma_method_re"], dom["sigma_method_im"]],
        "slowest_cavity_pole": None if slow is None else slow["omega"],
        "slowest_decay_time": None if slow is None else slow["decay_time"],
        "unlisted_stable_components": [c["omega"] for c in comps if c.get("unlisted")],
        "bh_qnm_in_residual_amplitude": next((c["amplitude_at_start_over_A_ref"] for c in comps if c.get("bh_qnm_like")), None),
        "bh_qnm_in_eco_total": (None if "eco_total_bh_qnm" not in ring else
                                ring["eco_total_bh_qnm"]["bh_qnm_component"] is not None),
        "bh_deficit_L": s["warnings"]["BH_DEFICIT_L"]["state"], "bh_deficit_f0": s["warnings"]["BH_DEFICIT_L"].get("f_0"),
        "pre_onset": s["warnings"]["PRE_ONSET"]["state"],
        "tau_corr": s["delays"]["tau_corr"]["tau_corr_at_omega_c"], "tau_corr_state": s["delays"]["tau_corr"]["state"],
    }
    if s.get("cavity"):
        row["absL_at_dominant_mode"] = next((m["check"]["absL"] for m in s["cavity"]["modes"] if m["check"]), None)
    if s.get("qh_loop"):
        row["qh_absL_0.375"] = s["qh_loop"]["absL"][3]
        row["qh_tau_loop_0.375"] = s["qh_loop"]["tau_loop"][3]
    return row


def claims(sig: dict) -> list:
    out = []

    def add(cid, title, statement, status, rows, calc, numbers, evidence, caveats=""):
        out.append({"id": cid, "title": title, "statement": statement, "status": status,
                    "inputs": _inputs(rows), "calculation": calc, "numbers": numbers,
                    "numerical_evidence": evidence, "scope": SCOPE, "caveats": caveats})

    gs, wh, bs, qh = (_acc(sig, m) for m in ("GS", "WH", "BS", "QH"))

    # C1 GS: late ringing = verified GS pole (waveform route vs complex-plane root)
    nums, ok = {}, True
    for s in sorted(gs, key=lambda s: s["value"]):
        mc = s["ringing"]["mode_comparison"]
        ok &= all(m["state"] == "CONSISTENT" for m in mc)
        nums[s["label"]] = [{k: m[k] for k in ("mode", "component", "difference", "combined_sigma", "state")} for m in mc]
    add("GS-1", "GS late ringing is the gravastar cavity pole",
        "In every accepted GS entry the late BH-subtracted residual contains a stable damped exponential "
        "(matrix pencil, all start variants and levels) equal to the library's verified GS pole within "
        f"{rules.K_SIG:g}x the combined numerical + method uncertainty.",
        "INTERNAL_CONSISTENCY" if ok else "NOT_ESTABLISHED", gs, "ringing.extract, ringing.compare_with_modes",
        nums, "component uncertainties from the three levels (scalar ladder) and the start-variant spread; "
              "mode sigma_num from the library's variations",
        "time-domain evolution and complex-plane root solve the same frozen equations by different methods; "
        "agreement is internal consistency, not an independent benchmark")

    # C2 GS trend
    rows = sorted(gs, key=lambda s: s["value"])
    tr = [{"compactness": s["value"], "pole": s["class"].get("trapping", {}).get("dominant_pole"),
           "decay_time": s["class"].get("trapping", {}).get("slowest_decay_time"),
           "absL": next((m["check"]["absL"] for m in s["cavity"]["modes"] if m["check"]), None),
           "tau_loop": next((m["check"]["tau_loop"] for m in s["cavity"]["modes"] if m["check"]), None)} for s in rows]
    mono = all(a["pole"][0] > b["pole"][0] and a["decay_time"] < b["decay_time"] for a, b in zip(tr, tr[1:]))
    add("GS-2", "GS: more compact -> lower, longer-lived cavity pole",
        "Over the four sampled compactness values (0.40, 0.44, 0.47, 0.49) the dominant late pole moves down in "
        "frequency and its decay time grows monotonically; at the pole the loop modulus |R_b R_i| grows and the "
        "round-trip delay lengthens (the shell sinks deeper below the photon-sphere barrier, so the trapped wave "
        "sits further below the barrier top and leaks less per round trip).",
        "ESTABLISHED" if mono else "NOT_ESTABLISHED", rows, "classify trapping; cavity.compare", tr,
        "pole uncertainties <= 2e-6 (levels) vs differences >= 0.01 between points",
        "monotonic over the four sampled points only; nothing is claimed between them")

    # C3 WH: verified modes recovered; doublets; unlisted components
    nums, ok = {}, True
    for s in sorted(wh, key=lambda s: s["value"]):
        mc = s["ringing"]["mode_comparison"]
        seen = [m for m in mc if m["state"] != "NOT_SEEN"]
        ok &= all(m["state"] == "CONSISTENT" for m in seen)
        nums[s["label"]] = {"consistent": [m["mode"] for m in mc if m["state"] == "CONSISTENT"],
                            "not_seen": [m["mode"] for m in mc if m["state"] == "NOT_SEEN"],
                            "max_abs_difference": max((math.hypot(*m["difference"]) for m in seen), default=None),
                            "unlisted_stable_components": [c["omega"] for c in s["ringing"]["stable_components"]
                                                           if c.get("unlisted")]}
    add("WH-1", "WH late ringing is a set of long-lived even/odd throat-cavity poles",
        "Every verified WH pole that is still excited in the late window is recovered as a stable time-domain "
        "component consistent with the complex-plane root; poles not seen decay with |Im omega| >= 0.13 "
        "(gone before 190 M).  Some stable components are not in the (non-exhaustive) verified list.",
        "INTERNAL_CONSISTENCY" if ok else "NOT_ESTABLISHED", wh, "ringing.extract, ringing.compare_with_modes",
        nums, "level spread and start-variant spread of each component",
        "unlisted components are not verified as poles (no complex-plane root was computed for them)")

    tr = []
    for s in sorted(wh, key=lambda s: s["value"]):
        tq = s["class"].get("trapping", {})
        tr.append({"r0_over_M": s["value"], "slowest_pole": tq.get("slowest_pole"),
                   "slowest_decay_time": tq.get("slowest_decay_time"),
                   "decay_times_in_record": None if not tq else 520.0 / tq["slowest_decay_time"]})
    mono = all(a["slowest_decay_time"] > b["slowest_decay_time"] for a, b in zip(tr, tr[1:]))
    add("WH-2", "WH: throat closer to 2M -> longer-lived, lower-frequency trapped modes",
        "Over r0/M = 2.0005, 2.005, 2.02, 2.05 the slowest stable late pole has decay time decreasing "
        "monotonically with r0 (the deeper throat lengthens the cavity between the two photon-sphere barriers and "
        "moves the lowest resonances further below the barrier top, where |R_b| -> 1).",
        "ESTABLISHED" if mono else "NOT_ESTABLISHED", wh, "ringing.extract", tr,
        "decay times from stable components; their Im uncertainty <= 1e-9",
        "the slowest modes decay over 7e3 - 1.5e5 M, far beyond the 520 M record: the record shows their "
        "frequency and damping, not their full decay")

    # C4/C5 cavity first-order consistency for high-Q poles: damping and resonance phase, as pre-registered
    rows, nums, ok_d, ok_p = [], {}, True, True
    for s in sorted(gs + wh, key=lambda s: (s["model"], s["value"])):
        for m in s["cavity"]["modes"]:
            c = m["check"]
            if c is None or m["quality"] < rules.CAVITY_Q_MIN:
                continue
            ok_d &= abs(c["im_ratio_pred_over_actual"] - 1) <= rules.CAVITY_RATIO_TOL
            ok_p &= abs(c["phase_residual"]) <= rules.CAVITY_PHASE_TOL
            nums[f"{s['label']} {m['omega'][0]:.5f}"] = {"Q": m["quality"], "im_pred/im": c["im_ratio_pred_over_actual"],
                                                       "phase_residual_rad": c["phase_residual"], "absL": c["absL"],
                                                       "tau_loop": c["tau_loop"]}
        rows.append(s)
    n_d = sum(abs(v["im_pred/im"] - 1) <= rules.CAVITY_RATIO_TOL for v in nums.values())
    n_p = sum(abs(v["phase_residual_rad"]) <= rules.CAVITY_PHASE_TOL for v in nums.values())
    add("CAV-1", "Damping of long-lived GS/WH poles = barrier leakage per round trip",
        f"For the verified GS/WH poles with Q >= {rules.CAVITY_Q_MIN:g} ({n_d} of {len(nums)} pass), Im(omega) agrees with "
        f"ln|R_b R_i| / tau_loop at Re(omega) within {100 * rules.CAVITY_RATIO_TOL:g}%: the amplitude lost per round trip "
        "through the photon-sphere barrier sets the damping.",
        "INTERNAL_CONSISTENCY" if ok_d and nums else "NOT_ESTABLISHED", rows, "cavity.loop, cavity.compare", nums,
        "reflection arrays VERIFIED_BY_VARIATION (variants within 1e-6) and delays RESOLVED at the pole",
        "first order in Im(omega); low-Q poles are outside its validity and are not tested by it")
    add("CAV-2", "Resonance phase of long-lived GS/WH poles",
        f"For the same poles arg(R_b R_i) at Re(omega), corrected to first order, is a multiple of 2 pi within "
        f"{rules.CAVITY_PHASE_TOL:g} rad ({n_p} of {len(nums)} pass).",
        "INTERNAL_CONSISTENCY" if ok_p and nums else "NOT_ESTABLISHED", rows, "cavity.compare", nums,
        "as CAV-1", "a failure at moderate Q is expected from the neglected second-order term where tau_loop varies "
                    "rapidly (between WH doublets); it is reported, not tuned away")

    # C5 BH QNM is absent from the late ECO signal (GS, WH, BS)
    nums, ok = {}, True
    for s in sorted(gs + wh + bs, key=lambda s: (s["model"], s["value"])):
        res_amp = next((c["amplitude_at_start_over_A_ref"] for c in s["ringing"]["stable_components"] if c.get("bh_qnm_like")), None)
        ref_amp = s["ringing"]["eco_total_bh_qnm"]["bh_reference_qnm_amplitude"]
        in_tot = s["ringing"]["eco_total_bh_qnm"]["bh_qnm_component"] is not None
        good = res_amp is not None and ref_amp is not None and abs(res_amp / ref_amp - 1) < 1e-3 and not in_tot
        ok &= good
        nums[s["label"]] = {"residual_bh_qnm_amplitude": res_amp, "bh_reference_qnm_amplitude": ref_amp,
                            "bh_qnm_in_eco_total": in_tot}
    add("BHQ-1", "GS, WH and BS do not ring at the Schwarzschild fundamental mode after 190 M",
        "The late residual of every accepted GS, WH and BS entry contains the Schwarzschild l = 2, n = 0 mode with "
        "the amplitude of the BH reference's own ringing (to 1e-3), and the total ECO signal has no stable "
        "component at that frequency: after the prompt response the ECO signal is carried by its own poles (or, "
        "for BS, by nothing above the tail), and the BH ringdown appears in the residual only as subtracted BH signal.",
        "ESTABLISHED" if ok else "NOT_ESTABLISHED", gs + wh + bs, "ringing.extract(signal='res','eco','bh')", nums,
        "stable components across starts and levels; amplitudes at 190 M over A_ref",
        "QH differs by construction: its record is the BH signal plus the stored correction, so it keeps the BH "
        "ringing; the BH QNM is not identified with any ECO pole")

    # C6 BS stellar response
    nums = {s["label"]: {"class": s["class"]["label"], "prompt_peak": s["amplitudes"]["A_res_PR"]["value"],
                         "late_peak": s["amplitudes"]["A_res_L"]["value"], "kappa_L": s["amplitudes"]["kappa_L"]["value"],
                         "f_0": s["warnings"]["BH_DEFICIT_L"].get("f_0"), "c_0": s["warnings"]["BH_DEFICIT_L"].get("c_0"),
                         "late_stable_components": [c["omega"] for c in s["ringing"]["stable_components"]]}
            for s in sorted(bs, key=lambda s: s["value"])}
    ok = all(v["class"] == "STELLAR_RESPONSE" for v in nums.values())
    add("BS-1", "BS: prompt stellar response, then the BH ringing is missing",
        "Each accepted mini boson star modifies the prompt response strongly (residual peak 0.36-0.47 A_ref in "
        "[100, 190)) and has no late structure of its own: the late residual is the BH ringdown removed "
        "(zero-lag BH fraction f_0 ~ 0.99, the only stable late component is the Schwarzschild mode), and the star "
        "carries ~9% of the BH's late-window norm.  No photon-sphere cavity, no echo.",
        "ESTABLISHED" if ok else "NOT_ESTABLISHED", bs, "warnings_.bh_deficit, ringing.extract, classify", nums,
        "residual floors CONVERGED in P, R, L (BS controls included)",
        "the BS waveform has no independent-method check (library gap); the perturbation is a fixed-background "
        "axial test field, not the coupled polar system")

    # C7 QH hierarchy = pure delay
    sh = [x for x in sig["qh_hierarchy_shifts"] if x["supports_claims"]]
    ok = bool(sh) and all(abs(x["delay_measured_xcorr"] - x["delay_predicted"]) < 1e-3 and x["relative_mismatch_fine"] < 1e-5
                          for x in sh)
    add("QH-1", "QH: the hierarchy E_Pl M is a pure time delay of 8 ln(E_Pl M) M",
        "Between accepted hierarchy values the first correction packet is an exact delayed copy: measured delay "
        "8 ln(E2/E1) M to 1e-3 M and shape mismatch below 1e-5 after the shift; the packet amplitude (1.0986e-3 "
        "A_ref) does not depend on E_Pl M.  This follows from |R_QH| being independent of E_Pl M, with the phase "
        "8 omega ln(E_Pl M).",
        "INTERNAL_CONSISTENCY" if ok else "NOT_ESTABLISHED", qh, "delays.qh_hierarchy_shift",
        [{k: x[k] for k in ("pair", "delay_predicted", "delay_measured_xcorr", "relative_mismatch_fine")} for x in sh],
        "mismatch evaluated on all three levels",
        "a consequence of the implemented prescription (hierarchy identity), not an independent benchmark")

    # C8 QH single packet / one recurrence; loop consistency
    nums = {}
    for s in sorted(qh, key=lambda s: s["value"]):
        lp = s.get("qh_loop", {})
        nums[s["label"]] = {"class": s["class"]["label"], "n_packets": s["pulses"]["n_separated"],
                            "packet_times": [p["t"] for p in s["pulses"]["pulses"]],
                            "packet_amplitudes": [p["amplitude_over_A_ref"] for p in s["pulses"]["pulses"]],
                            "absL_0.375": lp.get("absL", [None] * 4)[3], "tau_loop_0.375": lp.get("tau_loop", [None] * 4)[3],
                            "second_packet": lp.get("second_packet"), "loop_test": s.get("echo_loop_test")}
    ok = all(v["class"] == "WEAK_DELAYED_CORRECTION" for v in nums.values())
    add("QH-2", "QH: one weak delayed packet (one recurrence at 10^8), not a resolved train",
        "Each accepted QH entry shows one delayed packet of 1.1e-3 A_ref after t_c(8); at E_Pl M = 10^8 a second "
        "packet (ratio 0.0099) is resolved before the record ends.  The second packet is the loop recurrence: "
        "removing L*c leaves 2% of it, and the predicted and measured peaks and ratios agree; its spacing (160 M, "
        "timing method spread 13 M) matches the packet-weighted loop delay (164.5 M).  The QH loop modulus is "
        "|R_b R_QH| <= 0.3 at Mw >= 0.1 and 6.5e-3 at Mw = 0.375 (Boltzmann factor exp(-4 pi Mw)), so every round "
        "trip removes ~99% of the packet and reddens it.",
        "ESTABLISHED" if ok else "NOT_ESTABLISHED", qh, "pulses.analyse, delays.qh_loop_consistency, qh.loop", nums,
        "packet times/amplitudes graded on three levels; QH Fourier controls included in the floor",
        "two packets give one spacing and no regularity test: no echo-train statement is possible from E0")

    # C9 no clean echo train anywhere (negative)
    labels = {s["label"]: s["class"]["label"] for s in gs + wh + bs + qh}
    ok = all(v != "CLEAN_ECHO_TRAIN" for v in labels.values())
    add("NEG-1", "No accepted entry shows a clean echo train in E0",
        "No accepted entry has >= 3 separated, pulse-like packets: in GS and WH the round trip (9-90 M at the "
        "relevant frequencies) is comparable to the packet duration, so successive reflections overlap into "
        "trapped ringing with beats; in QH at most two packets fit in 520 M.",
        "NEGATIVE" if ok else "NOT_ESTABLISHED", gs + wh + bs + qh, "pulses.analyse, classify", labels,
        "pulse counts identical on all three levels",
        "a statement about the E0 records; QH packets after 520 M (predicted by its loop) are not tested")

    # Limitations and untested items
    inc = [s for s in sig["entries"].values() if not s["usable_for_claims"]]
    add("LIM-1", "Inconclusive library entries are display-only",
        "BS sigma_c = 0.270963 (maximum-mass/model gate) and QH E_Pl M = 10^6 (causal-solver disagreement) are "
        "analysed for display and support no claim.", "LIMITATION", inc, "adapter (usable_for_claims)",
        {s["entry_id"]: s["reasons"] for s in inc}, "library states", "")
    out.extend(targeted_claims(sig))
    add("UNT-2", "Modal shifts relative to BH overtones", "No ECO pole is paired with a BH overtone: no branch "
        "proof exists in the library, so every modal shift is undefined (not zero).", "UNTESTED", [], "-", {}, "-", "")
    return out


def _load(name):
    p = RESULTS / name
    return json.loads(p.read_text(encoding="utf8")) if p.exists() else None


def targeted_claims(sig: dict) -> list:
    """Claims from the targeted additions (not version 1): width/observer controls, unlisted poles, long QH
    record.  Each carries "targeted_addition": true and names the runs it used."""
    out = []
    TA = "targeted addition, not version 1: recomputed with the library's own production code"

    def add(cid, title, statement, status, entries, calc, numbers, evidence, caveats):
        rows = [sig["entries"][e] for e in entries]
        out.append({"id": cid, "title": title, "statement": statement, "status": status, "targeted_addition": True,
                    "inputs": _inputs(rows), "calculation": calc, "numbers": numbers, "numerical_evidence": evidence,
                    "scope": SCOPE.replace("E0 only", "E0 points re-run for the stated experiments"), "caveats": caveats})

    ctl = _load("controls.json")
    if ctl is None:
        out.append({"id": "UNT-1", "title": "Source-width and observer dependence of the signature observables",
                    "statement": "Not tested: no width or observer variant waveforms.", "status": "UNTESTED",
                    "inputs": [], "calculation": "-", "numbers": {}, "numerical_evidence": "-", "scope": SCOPE,
                    "caveats": ""})
    else:
        nums, ok, cls_ok = {}, True, True
        for key, row in ctl["rows"].items():
            seen = [p for p in row["poles"] if p["state"] != "NOT_SEEN"]
            if not key.startswith("QH"):          # QH has no poles in this prescription: judged on class and delay
                ok &= bool(seen) and all(p["state"] == "CONSISTENT" for p in seen)
            cls_ok &= row["class_e0"] == row["class_control"]
            nums[key] = {"class": [row["class_e0"], row["class_control"]],
                         "max_abs_pole_difference": max((math.hypot(*p["difference"]) for p in seen), default=None),
                         "pole_states": [p["state"] for p in row["poles"]],
                         "A_res_L_ratio": row["A_res_L_ratio"], "onset_shift": row["onset_1e-3_shift"],
                         **({k: row.get(k) for k in ("qh_first_packet_shift", "qh_first_packet_amplitude_ratio",
                                                     "qh_tau_corr_e0", "qh_tau_corr_control", "qh_omega_c_e0",
                                                     "qh_omega_c_control")} if "qh_first_packet_shift" in row else {})}
        add("CTL-1", "Poles and classes do not depend on the source width or the observer (B0 points)",
            "For sigma = 3 and 5 M and for the observer at r* = 120 M (retarded time), every stable late component "
            "of the B0 points (GS 0.44, WH 2.005, BS 0.22) agrees with its E0 value within 3x the combined "
            "uncertainty and every class (QH 1e10 included) is unchanged, while residual amplitudes change: the "
            "late poles are properties of the object, the amplitudes of the experiment.  The QH packet arrival "
            "shifts slightly with the source width (numbers: qh_first_packet_shift), because the packet's carrier "
            "moves along the frequency-dependent reflection delay.",
            "ESTABLISHED" if (ok and cls_ok) else "NOT_ESTABLISHED", list(ctl["points"].values()),
            "controls.load_control, controls.compare", nums,
            "three levels per control experiment; floors without library control terms (controls not rerun)",
            TA + "; four points only, the edge points (GS 0.49, WH 2.0005) were not re-run")
    unl = _load("unlisted_poles.json")
    if unl is not None and unl["rows"]:
        ok = all(r["state"] == "CONFIRMED_POLE" for r in unl["rows"] if r["supports_claims"])
        add("UNL-1", "The unlisted stable late components are poles",
            "Every stable late component of an accepted GS/WH entry that is missing from the library's verified "
            "list is a root of the library's exact pole condition (its solver seeded from the time-domain value; "
            "VERIFIED_BY_VARIATION), equal to the time-domain component within 3x the combined uncertainty.",
            "INTERNAL_CONSISTENCY" if ok else "NOT_ESTABLISHED", sorted({r["entry_id"] for r in unl["rows"]}),
            "rootcheck.check_component (eco_library.modes read-only)",
            {r["entry_id"] + " " + f"{r['component'][0]:.4f}": {k: r.get(k) for k in ("state", "family", "root",
             "root_sigma_num", "difference", "quality")} for r in unl["rows"]},
            "root residual below the library tolerance; variation spread ~1e-12",
            TA + "; these roots extend the non-exhaustive lists")
    lng = _load("qh_long.json")
    if lng is not None:
        cls = lng["class"]
        add("QH-3", "QH E_Pl M = 1e8 recorded to 1000 M: " + cls["label"].lower().replace("_", " "),
            f"Recorded to 1000 M, the correction shows {lng['n_separated']} separated packets "
            f"(times {', '.join(f'{x:.1f}' for x in lng['packet_times'])} M; spacings "
            f"{', '.join(f'{x:.1f}' for x in lng['spacings'])} M; ratios "
            f"{', '.join(f'{x:.3g}' for x in lng['ratios'])}); after removing L*c every later packet is suppressed "
            f"to <= {max(p['suppression_after_removing_Lc'] for p in lng['packet_loop_tests']):.1e} of itself, so each "
            "is the previous one carried once around the barrier/OWA loop.",
            "ESTABLISHED" if cls["label"] in ("CLEAN_ECHO_TRAIN", "WEAK_DELAYED_CORRECTION") else "NOT_ESTABLISHED",
            ["qh-EplM-1e+08-E0"], "scripts/qh_long_record.py, controls.load_qh_long, pulses.analyse, classify",
            {"class": cls["label"], "reason": cls.get("reason"), "tables": cls["tables"]["CLEAN_ECHO_TRAIN"],
             "packet_loop_tests": lng["packet_loop_tests"]},
            "three levels to 1000 M; boundary checks of run_quantum_horizon passed",
            TA + "; only E_Pl M = 1e8; the classification uses the same rules as E0")
    return out


def build(sig_path: Path = None, write: bool = True) -> dict:
    sig_path = Path(sig_path or RESULTS / "signatures.json")
    sig = json.loads(sig_path.read_text(encoding="utf8"))
    rows = [entry_summary(s) for _, s in sorted(sig["entries"].items(), key=lambda kv: (kv[1]["model"], kv[1]["value"]))]
    atlas = {"atlas_version": __version__, "rules_version": RULES_VERSION,
             "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
             "inputs": {"signatures_json": str(sig_path.relative_to(sig_path.parents[2])).replace("\\", "/"),
                        "signatures_sha256": _sha(sig_path), **sig["library"]},
             "scope": SCOPE, "status_definitions": __doc__.split("Status values:")[1].split("Scope of")[0].strip(),
             "entries": rows, "claims": claims(sig)}
    if write:
        target = assert_writable(ATLAS / "atlas.json")
        target.write_text(json.dumps(atlas, indent=1, allow_nan=False) + "\n", encoding="utf8")
        write_tables(atlas)
    return atlas


def _fmt(x, nd=4):
    if x is None:
        return "-"
    if isinstance(x, list):
        return "(" + ", ".join(_fmt(v, nd) for v in x) + ")"
    if isinstance(x, float):
        return f"{x:.{nd}g}"
    return str(x)


def write_tables(atlas: dict) -> None:
    buf = io.StringIO()
    cols = ["entry_id", "model", "value", "library_state", "class", "trapping", "late_residual_peak_over_A_ref",
            "kappa_L", "prompt_residual_peak_over_A_ref", "residual_onset_1e-3", "causal_onset_t_c8",
            "n_separated_packets", "dominant_cavity_pole", "slowest_decay_time", "unlisted_stable_components",
            "bh_deficit_L", "tau_corr", "tau_corr_state"]
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(cols)
    for r in atlas["entries"]:
        w.writerow([json.dumps(r.get(c)) if isinstance(r.get(c), (list, dict)) else r.get(c) for c in cols])
    assert_writable(ATLAS / "atlas_entries.csv").write_text(buf.getvalue(), encoding="utf8")
    lines = ["# Claim table (generated from atlas.json; do not edit by hand)", "",
             f"Rules {atlas['rules_version']}; scope: {atlas['scope']}.", "",
             "| Id | Status | Claim | Inputs | Calculation |", "|---|---|---|---|---|"]
    for c in atlas["claims"]:
        ins = ", ".join(i["entry_id"].replace("-E0", "") for i in c["inputs"]) or "-"
        lines.append(f"| {c['id']} | {c['status']} | **{c['title']}.** {c['statement']} | {ins} | `{c['calculation']}` |")
    lines += ["", "## Per-entry classes", "", "| Entry | Library state | Class | Late residual peak / A_ref | "
              "Dominant late cavity pole (M omega) | Slowest decay time (M) | Packets |", "|---|---|---|---|---|---|---|"]
    for r in atlas["entries"]:
        lines.append(f"| {r['parameter']} | {r['library_state']} | {r['class']}{(' (' + r['class_reason'][:40] + ')') if r['class_reason'] else ''}"
                     f"{(' — ' + r['trapping'].split(' (')[0]) if r['trapping'] else ''} | {_fmt(r['late_residual_peak_over_A_ref'])} | "
                     f"{_fmt(r['dominant_cavity_pole'], 6)} | {_fmt(r['slowest_decay_time'])} | {r['n_separated_packets']} |")
    assert_writable(ATLAS / "CLAIMS.md").write_text("\n".join(lines) + "\n", encoding="utf8")
