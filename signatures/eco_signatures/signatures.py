"""Per-entry signature pipeline: every measurement with its numerical evidence, method spread and scope.

``analyse_entry`` returns a JSON-serialisable record; ``analyse_library`` adds the cross-entry QH tests
and writes ``signatures/results/signatures.json``.  Inconclusive library entries are analysed for
display only and are marked so; they support no claim.
"""
from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

import numpy as np

from . import RULES_VERSION, __version__, cavity, classify, delays, evidence, measures, pulses, qh, ringing, rules
from . import spectral
from . import warnings_ as warn
from .paths import RESULTS, assert_writable


def _f(x):
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, complex):
        return [x.real, x.imag]
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x))


def _peak_rows(res: spectral.SpectrumResult, modes, components, p_decl) -> list:
    rows = []
    for pk in res.peaks:
        if not pk.above_floor:
            continue
        if pk.leakage_candidate:
            rows.append({"omega": pk.omega, "rel_power": pk.rel_power, "leakage_candidate": True,
                         "note": "explainable as taper leakage of a stronger peak: not a line"})
            continue
        lv = [spectral.match(pk.omega, ps, 0.5 * res.width0) for ps in res.level_peaks]
        ev = evidence.scalar_uncertainty([None if x is None else x.omega for x in lv], p_decl)
        tw = [spectral.match(pk.omega, ps, w0) for w0, ps in res.taper_peaks.values()]
        tw_w = [x.omega for x in tw if x is not None]
        meth = float(np.ptp(tw_w + [pk.omega])) if len(tw_w) == len(tw) else None
        tol = max(rules.ASSOC_WIDTH0 * res.width0, rules.ASSOC_FWHM * (pk.fwhm or 0.0))
        mode = min(modes, key=lambda m: abs(m.omega.real - pk.omega), default=None)
        mode_ok = mode is not None and abs(mode.omega.real - pk.omega) <= tol
        comp = min(components, key=lambda c: abs(c["omega"][0] - pk.omega), default=None)
        comp_ok = comp is not None and abs(comp["omega"][0] - pk.omega) <= tol
        rows.append({"omega": pk.omega, "rel_power": pk.rel_power, "leakage_candidate": False, "fwhm": pk.fwhm,
                     "width_state": pk.width_state,
                     "blended": pk.blended, "floor_ratio": pk.floor_ratio, "omega_levels": ev.as_dict(),
                     "sigma_method_taper": meth, "taper_found_in": f"{len(tw_w)}/{len(tw)}",
                     "verified_mode": mode.branch_id if mode_ok else None,
                     "verified_mode_omega": [mode.omega.real, mode.omega.imag] if mode_ok else None,
                     "width_vs_2Im": None if not (mode_ok and pk.width_state == "RESOLVED") else
                     pk.fwhm / (2 * abs(mode.omega.imag)),
                     "time_domain_component": comp["omega"] if comp_ok else None})
    # one line per verified pole: keep the closest line, release the others
    for key in ("verified_mode",):
        for mid in {r.get(key) for r in rows if r.get(key)}:
            claim = [r for r in rows if r.get(key) == mid]
            best = min(claim, key=lambda r: abs(r["omega"] - r["verified_mode_omega"][0]))
            for r in claim:
                if r is not best:
                    r[key], r["verified_mode_omega"], r["width_vs_2Im"] = None, None, None
    return rows


def _spectral(entry, modes, components) -> dict:
    out = {}
    for name in ("L", "L1", "L2"):
        lo, hi, _ = rules.WINDOWS[name]
        hi = min(hi, float(entry.t[-1]))
        res = spectral.analyse_window(entry.t, entry.res, lo, hi)
        rows = _peak_rows(res, modes, components, entry.declared_order["residual"])
        end_frac = float(np.max(np.abs(entry.res[2][(entry.t >= hi - 10) & (entry.t <= hi)])) /
                         max(np.max(np.abs(entry.res[2][(entry.t >= lo) & (entry.t <= hi)])), 1e-300))
        out[name] = {"window": [lo, hi], "taper": res.taper, "taper_fwhm": res.width0,
                     "fourier_2pi_over_T": 2 * math.pi / (hi - lo), "peaks": rows,
                     "n_lines_above_floor": sum(not r["leakage_candidate"] for r in rows),
                     "n_leakage_candidates": sum(r["leakage_candidate"] for r in rows),
                     "n_peaks_associated_with_verified_modes": len({r["verified_mode"] for r in rows
                                                                    if not r["leakage_candidate"] and r["verified_mode"]}),
                     "truncation_fraction_at_window_end": end_frac,
                     "truncation_note": ("the residual at the window end is {:.1e} of its window maximum: lines of a "
                                         "ringing that continues past the end are truncation-broadened".format(end_frac))}
    return out


def _ringing(entry, floor_rms: float, a_ref: float) -> dict:
    rr = ringing.extract(entry, floor_rms, a_ref)
    out = rr.as_dict()
    comps = out["stable_components"]
    lp = cavity.loop(entry.reflectivity) if entry.reflectivity is not None else None
    mode_cmp = ringing.compare_with_modes(comps, entry.modes)
    for c in comps:
        w = complex(*c["omega"])
        c["bh_qnm_like"] = abs(w - ringing.BH_QNM) / abs(ringing.BH_QNM) < rules.BH_QNM_LIKE_REL
        c["verified_mode"] = next((m["branch_id"] for m in mode_cmp if m["state"] == "CONSISTENT" and
                                   m["component"] == c["omega"]), None)
        cc = cavity.compare(lp, w) if lp is not None else None
        c["cavity_check"] = cc
        first_order = (cc is not None and c["quality"] >= rules.CAVITY_Q_MIN and
                       abs(cc["im_ratio_pred_over_actual"] - 1) <= rules.CAVITY_RATIO_TOL and
                       abs(cc["phase_residual"]) <= rules.CAVITY_PHASE_TOL)
        c["cavity_first_order"] = ("NOT_APPLICABLE" if cc is None else "CONSISTENT" if first_order else
                                   "APPROXIMATION_NOT_VALID (Q < %g)" % rules.CAVITY_Q_MIN
                                   if c["quality"] < rules.CAVITY_Q_MIN else "INCONSISTENT")
        c["cavity_pole"] = (not c["bh_qnm_like"]) and (c["verified_mode"] is not None or first_order)
        c["unlisted"] = (not c["bh_qnm_like"]) and c["verified_mode"] is None
    out["mode_comparison"] = mode_cmp
    out["bh_like"] = ringing.bh_like(comps)
    # the total ECO signal: does it still carry the Schwarzschild ringing in the late window?
    tot = ringing.extract(entry, floor_rms, a_ref, signal="eco")
    near = [c for c in tot.stable if abs(complex(*c["omega"]) - ringing.BH_QNM) / abs(ringing.BH_QNM) < rules.BH_QNM_LIKE_REL]
    bh = ringing.extract(entry, floor_rms, a_ref, signal="bh")
    bhq = [c for c in bh.stable if abs(complex(*c["omega"]) - ringing.BH_QNM) / abs(ringing.BH_QNM) < rules.BH_QNM_LIKE_REL]
    out["eco_total_bh_qnm"] = {"status": tot.status, "n_stable": len(tot.stable),
                               "bh_qnm_component": near[0] if near else None,
                               "bh_reference_qnm_amplitude": bhq[0]["amplitude_at_start_over_A_ref"] if bhq else None}
    return out


def _cavity(entry, ring: dict) -> Optional[dict]:
    if entry.reflectivity is None:
        return None
    lp = cavity.loop(entry.reflectivity)
    rows = []
    for m in entry.modes:
        c = cavity.compare(lp, m.omega)
        rows.append({"branch_id": m.branch_id, "omega": [m.omega.real, m.omega.imag], "quality": m.quality,
                     "decay_time": m.decay_time, "check": c})
    Ri = entry.reflectivity.interface
    return {"plane": entry.reflectivity.plane, "resolved_fraction": float(lp["ok"].mean()),
            "max_abs_Ri_minus_1": float(np.max(np.abs(np.abs(Ri.R) - 1))),
            "tau_loop_at": {f"{w:g}": (float(np.interp(w, lp["omega"], lp["tau_loop"])) if cavity.at(lp, w) else None)
                            for w in (0.1, 0.2, 0.3, 0.4)},
            "absL_at": {f"{w:g}": float(np.interp(w, lp["omega"], lp["absL"])) for w in (0.1, 0.2, 0.3, 0.4)},
            "modes": rows}


def analyse_entry(entry) -> dict:
    t = entry.t
    a_ref = entry.A_ref
    wins = evidence.all_windows(entry)
    sig = {"entry_id": entry.entry_id, "model": entry.model, "params": entry.params, "value": entry.value,
           "label": entry.label, "state": entry.state, "reasons": entry.reasons,
           "usable_for_claims": entry.usable_for_claims, "residual_source": entry.residual_source,
           "provenance": entry.provenance, "adapter_checks": entry.checks,
           "scope": {"experiment": "E0 only (sigma 4 M, r*_s 55, r*_o 95, record 520 M)",
                     "not_covered": entry.not_covered, "coverage": entry.coverage,
                     "independent_method": entry.independent_method.get("state"),
                     "prescription_domain": entry.prescription_domain},
           "windows": {k: v.as_dict() for k, v in wins.items()}}
    sig["amplitudes"] = measures.amplitude_energy(entry)
    sig["onset"] = measures.onset(entry)
    sig["ringing"] = _ringing(entry, wins["L"].e_rms, a_ref) if entry.model != "QH" else {
        "status": "NOT_APPLIED", "note": "QH has no modes in this prescription (real-axis only); its late signal "
        "is analysed as delayed packets", "stable_components": []}
    comps = sig["ringing"].get("stable_components", [])
    sig["spectral"] = _spectral(entry, entry.modes, comps)
    sig["cavity"] = _cavity(entry, sig["ringing"])
    peaks_L = [p for p in sig["spectral"]["L"]["peaks"] if not p["leakage_candidate"]]
    w_dom = max(peaks_L, key=lambda p: p["rel_power"])["omega"] if peaks_L else 0.375
    tc8 = measures.causal_onset(entry, 8)
    pa = pulses.analyse(entry, 2 * math.pi / w_dom, tc8, t_from=100.0)
    sig["pulses"] = pa.as_dict(a_ref, entry.declared_order["residual"])
    sig["pulses"]["dominant_omega_L"] = w_dom
    sig["delays"] = {"tau_corr": delays.tau_corr(t, entry.res[2], entry.bh[2])}
    sig["warnings"] = {f"BH_DEFICIT_{w}": warn.bh_deficit(entry, w) for w in ("L", "L1", "L2")}
    sig["warnings"]["BH_DEFICIT_L_levels"] = [warn.bh_deficit(entry, "L", lv).get("f_0") for lv in range(3)]
    sig["warnings"]["PRE_ONSET"] = warn.pre_onset(entry)
    if entry.model == "QH":
        lp = qh.loop(np.array([0.1, 0.2, 0.3, 0.375, 0.4]), entry.params["EplM"])
        sig["qh_loop"] = {"omega": lp["omega"].tolist(), "absL": lp["absL"].tolist(),
                          "abs_R_qh": np.abs(lp["R_qh0"]).tolist(), "abs_R_b": np.abs(lp["Rb0"]).tolist(),
                          "tau_qh": lp["tau_qh"].tolist(), "tau_b": lp["tau_b"].tolist(),
                          "tau_loop": lp["tau_loop"].tolist()}
        ps = sig["pulses"]["pulses"]
        if len(ps) >= 2:
            lc = delays.qh_loop_consistency(entry, ps[0]["t"], ps[1]["t"] - ps[0]["t"])
            sig["qh_loop"]["second_packet"] = lc
            sp = sig["pulses"]["spacings"][0]
            meth = abs(lc["second_peak_time_measured"] - ps[1]["t"])          # crest vs analytic timing
            sig["echo_loop_test"] = {
                "status": "PASS" if abs(sp["value"] - lc["loop_weighted_tau"]) <= rules.K_SIG * (meth + (sp["sigma_num"] or 0)) else "FAIL",
                "value": {"spacing": sp["value"], "loop_weighted_tau": lc["loop_weighted_tau"],
                          "timing_method_spread": meth}}
    sig["class"] = classify.classify(entry, sig)
    return sig


def analyse_library(lib, write: bool = True, path: Optional[Path] = None) -> dict:
    out = {"version": __version__, "rules_version": RULES_VERSION,
           "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "library": {"catalogue_sha256": lib.catalogue_sha256, "entries_index_sha256": lib.index_sha256,
                       "cross_checks": lib.cross_checks},
           "entries": {}}
    for eid, e in sorted(lib.entries.items()):
        out["entries"][eid] = analyse_entry(e)
    qhs = lib.by_model("QH")
    shifts = []
    for a, b in zip(qhs, qhs[1:]):
        p = out["entries"][b.entry_id]["pulses"]["pulses"]
        if p:
            s = delays.qh_hierarchy_shift(a, b, p[0]["t"])
            s.update(pair=[a.entry_id, b.entry_id], supports_claims=a.usable_for_claims and b.usable_for_claims)
            shifts.append(s)
    out["qh_hierarchy_shifts"] = shifts
    if write:
        target = assert_writable(path or RESULTS / "signatures.json")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(out, indent=1, default=_f, allow_nan=False) + "\n", encoding="utf8")
    return out
