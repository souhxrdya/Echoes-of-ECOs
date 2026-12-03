"""Targeted controls (not version 1): source width and observer position at the B0 points.

The library's own block runner (``python -m eco_library offfiducial plan --experiment ...`` and ``run``) was
used, unchanged, to recompute the production sequences (three levels, ECO and matched BH reference) of the B0
points GS M/a = 0.44, WH r0/M = 2.005, BS sigma_c = 0.22 and QH E_Pl M = 1e10 for three experiments: S3
(sigma = 3 M), S5 (sigma = 5 M) and O120 (observer r* = 120 M).  The records live in
``signatures/runs/<exp>-B0`` (not tracked).  This module turns them into analysis records and compares
every signature observable with the E0 entry of the same point:

* poles (frequency, damping) should not depend on the source or observer: a control pole is CONSISTENT
  with the E0 pole if both components agree within K_SIG x the sum of their numerical and method
  uncertainties;
* amplitudes and energies are expected to change (they are properties of the injected pulse);
* the O120 records are compared at retarded time t - 25 M (the library's propagation convention), so the
  E0 windows and causal-onset bound apply unchanged.

Only the production sequences were rerun; the library's systematic controls (time step, domain, BS
background, QH Fourier settings) were not, so the control floors contain no control term.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

from . import paths, rules
from .adapter import EntryRecord

EXPERIMENTS = {"S3": "S3-B0", "S5": "S5-B0", "O120": "O120-B0"}
B0 = {"GS": "gs-compactness-0.44-E0", "WH": "wh-r0_over_M-2.005-E0", "BS": "bs-sigma_c-0.22-E0",
      "QH": "qh-EplM-1e+10-E0"}


def _off():
    lib = str(paths.LIBRARY_ROOT)
    if lib not in sys.path:
        sys.path.insert(0, lib)
    from eco_library import offfiducial as off            # noqa: E402 (read-only use)
    from eco_library.convergence import common_series     # noqa: E402
    return off, common_series


def load_control(tag: str, model: str, e0: EntryRecord) -> EntryRecord:
    """An analysis record of one control run (checks passed, record = stage + correction for QH)."""
    off, common_series = _off()
    root = paths.EXTRA_RUNS / EXPERIMENTS[tag]
    plan = json.loads((root / "plan.json").read_text(encoding="utf8"))
    point = plan["points"][model]
    if point["params"] != e0.params:
        raise ValueError(f"{tag}: control point {point['params']} is not the E0 point {e0.params}")
    labels = plan["sequences"][point["sequence"]]["labels"]
    pay = [off.load_job(root, plan["jobs"][lb], None, mode="historical") for lb in labels]
    failed = {lb: [k for k, v in p["checks"].items() if not v.get("passed")] for lb, p in zip(labels, pay)}
    if any(failed.values()):
        raise ValueError(f"{tag} {model}: failed record checks {failed}")
    series = [{"t": np.asarray(p["t"]), "psi": np.asarray(p["psi"])} for p in pay]
    if model == "QH":
        bh = [{"t": np.asarray(p["result"]["bh_reference"]["t"]), "psi": np.asarray(p["result"]["bh_reference"]["psi"])}
              for p in pay]
        corr = [{"t": np.asarray(p["t"]), "psi": np.asarray(p["result"]["response"]["correction"])} for p in pay]
        for s, b, c in zip(series, bh, corr):
            if not np.array_equal(s["psi"], b["psi"] + c["psi"]):
                raise ValueError(f"{tag} QH: record != stage + correction")
        t, ys = common_series(series + bh + corr, dt=0.07)
    else:
        bl = plan["sequences"][point["bh_sequence"]]["labels"]
        bpay = [off.load_job(root, plan["jobs"][lb], None, mode="historical") for lb in bl]
        bh = [{"t": np.asarray(p["t"]), "psi": np.asarray(p["psi"])} for p in bpay]
        t, ys = common_series(series + bh, dt=0.07)
    shift = float(plan["common_experiment"]["window_shift_M"])
    keep = (t - shift) >= 0.0
    t = (t - shift)[keep]
    eco, bhc = np.vstack([y[keep] for y in ys[:3]]), np.vstack([y[keep] for y in ys[3:6]])
    res = np.vstack([y[keep] for y in ys[6:9]]) if model == "QH" else eco - bhc
    exp = dict(plan["experiment"])
    exp_ret = {**exp, "observer_global_rstar": exp["observer_global_rstar"] - shift}   # retarded frame
    return EntryRecord(
        entry_id=f"{e0.entry_id}@{tag}", model=model, params=dict(e0.params), value=e0.value,
        state=f"CONTROL_{tag}", reasons=[], block="B0", usable_for_claims=True, experiment=exp_ret,
        coordinates={}, x_interface=e0.x_interface, interface_kind=e0.interface_kind, t=t, eco=eco, bh=bhc,
        res=res, residual_source=e0.residual_source, native={}, dx=e0.dx, dx_bh=e0.dx_bh, ratio=2.0,
        declared_order=dict(e0.declared_order), bh_reference={}, record_ids={}, modes=e0.modes,
        modes_status=e0.modes_status, modes_withdrawn=e0.modes_withdrawn, reflectivity=e0.reflectivity,
        library_windows={"observable_resolution": {}}, coverage={}, not_covered=[], independent_method={},
        prescription_domain=None,
        provenance={"file": f"signatures/runs/{EXPERIMENTS[tag]} (not tracked)", "file_sha256": None,
                    "experiment": exp, "retarded_time_shift_M": shift, "plan_sha256": None},
        checks=[f"{tag}: all record checks passed on {len(labels)} ECO levels and their references"])


def _poles(sig):
    return [c for c in sig["ringing"].get("stable_components", [])]


def compare(e0_sig: dict, c_sig: dict) -> dict:
    out = {"class_e0": e0_sig["class"]["label"], "class_control": c_sig["class"]["label"], "poles": []}
    for c in _poles(e0_sig):
        w0 = complex(*c["omega"])
        best = min(_poles(c_sig), key=lambda d: abs(complex(*d["omega"]) - w0), default=None)
        if best is None or abs(complex(*best["omega"]) - w0) > rules.MP_STABLE_REL * w0.real:
            out["poles"].append({"e0": c["omega"], "control": None, "state": "NOT_SEEN"})
            continue
        d = complex(*best["omega"]) - w0
        s_re = sum((x["re"]["sigma_num"] or 0.0) + x["sigma_method_re"] for x in (c, best))
        s_im = sum((x["im"]["sigma_num"] or 0.0) + x["sigma_method_im"] for x in (c, best))
        quant = c["re"]["sigma_num"] is not None and best["re"]["sigma_num"] is not None
        ok = abs(d.real) <= rules.K_SIG * s_re and abs(d.imag) <= rules.K_SIG * s_im
        out["poles"].append({"e0": c["omega"], "control": best["omega"], "difference": [d.real, d.imag],
                             "combined_sigma": [s_re, s_im], "bh_qnm_like": c.get("bh_qnm_like"),
                             "amplitude_ratio": best["amplitude_at_start_over_A_ref"] / c["amplitude_at_start_over_A_ref"],
                             "state": ("CONSISTENT" if ok else "TENSION") if quant else "SEEN_UNQUANTIFIED"})
    a0, ac = e0_sig["amplitudes"], c_sig["amplitudes"]
    out["A_res_L_ratio"] = ac["A_res_L"]["value"] / a0["A_res_L"]["value"]
    out["E_res_L_ratio"] = ac["E_res_frac_L"]["value"] / a0["E_res_frac_L"]["value"]
    out["A_ref_ratio"] = ac["A_ref"]["value"] / a0["A_ref"]["value"]
    on0, onc = e0_sig["onset"]["measured"]["0.001"]["value"], c_sig["onset"]["measured"]["0.001"]["value"]
    out["onset_1e-3_shift"] = None if (on0 is None or onc is None) else onc - on0
    p0, pc = e0_sig["pulses"]["pulses"], c_sig["pulses"]["pulses"]
    out["packets"] = {"e0": [p["t"] for p in p0], "control": [p["t"] for p in pc]}
    if e0_sig["model"] == "QH" and p0 and pc:
        out["qh_first_packet_shift"] = pc[0]["t"] - p0[0]["t"]
        out["qh_first_packet_amplitude_ratio"] = pc[0]["amplitude_over_A_ref"] / p0[0]["amplitude_over_A_ref"]
        out["qh_tau_corr_e0"] = e0_sig["delays"]["tau_corr"]["tau_corr_at_omega_c"]
        out["qh_tau_corr_control"] = c_sig["delays"]["tau_corr"]["tau_corr_at_omega_c"]
        out["qh_omega_c_e0"] = e0_sig["delays"]["tau_corr"]["omega_c"]
        out["qh_omega_c_control"] = c_sig["delays"]["tau_corr"]["omega_c"]
    if e0_sig["model"] == "BS":
        out["bs_f0"] = [e0_sig["warnings"]["BH_DEFICIT_L"].get("f_0"), c_sig["warnings"]["BH_DEFICIT_L"].get("f_0")]
    return out


def run(lib, write: bool = True) -> dict:
    from . import signatures
    stored = json.loads((paths.RESULTS / "signatures.json").read_text(encoding="utf8"))
    out = {"note": __doc__.strip().splitlines()[0], "points": B0, "experiments": EXPERIMENTS, "rows": {}}
    for model, eid in B0.items():
        e0 = lib.entries[eid]
        for tag in EXPERIMENTS:
            rec = load_control(tag, model, e0)
            sig = json.loads(json.dumps(signatures.analyse_entry(rec), default=signatures._f))
            out["rows"][f"{model}@{tag}"] = {"experiment": rec.provenance["experiment"],
                                             "retarded_shift_M": rec.provenance["retarded_time_shift_M"],
                                             **compare(stored["entries"][eid], sig)}
    if write:
        target = paths.assert_writable(paths.RESULTS / "controls.json")
        target.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf8")
    return out


# --------------------------------------------------------------------------- long QH record
QH_LONG = "qh-long"


QH_LONG_TAG = "-xR600"     # scattering data started at x = 600 (see scattering_plane_test)


def scattering_plane_test() -> dict:
    """The production QH scattering data start the outgoing Jost solution as a plane wave at x_R = 200 M,
    neglecting the l(l+1)/r^2 tail beyond.  The start plane then reflects weakly, and every packet acquires
    spurious delayed copies ~2(x_R - 95) and ~2 x_R + tau_b later (beyond every 520 M E0 record; inside E0
    the effect is the library's QH_RADIUS300 control, already in the QH floors).  The coarse long record at
    x_R = 200, 300, 600 shows the features moving with x_R; the long-record analysis uses x_R = 600."""
    from scipy.interpolate import CubicSpline
    from scipy.signal import find_peaks
    from .pulses import crest_envelope
    root = paths.EXTRA_RUNS / QH_LONG
    t = 0.07 * np.arange(int(999.9 / 0.07))
    out, curves = {}, {}
    for tag, xr in (("", 200), ("-xR300", 300), ("-xR600", 600)):
        z = np.load(root / f"qh-EplM-1e+08-T1000-coarse{tag}.npz")
        c = CubicSpline(z["t"], z["correction"])(t)
        bh = CubicSpline(z["t"], z["bh"])(t)
        aref = float(np.max(np.abs(bh[(t >= 100) & (t < 190)])))
        env = crest_envelope(c, int(round(2 * np.pi / 0.31 / 0.07))) / aref
        pk, _ = find_peaks(env, prominence=1e-14)
        out[f"x_R={xr}"] = [[float(t[k]), float(env[k])] for k in pk if t[k] > 250]
        curves[xr] = c / aref
    out["max_abs_difference_x_R_200_vs_600_before_520"] = float(np.max(np.abs(curves[200] - curves[600])[t <= 520]))
    out["predicted_spurious_delays_after_a_packet"] = {f"x_R={xr}": [2 * (xr - 95), 2 * xr] for xr in (200, 300, 600)}
    return out


def load_qh_long(e0: EntryRecord, tag: str = QH_LONG_TAG) -> EntryRecord:
    """The E_Pl M = 1e8 QH response recorded to 1000 M (scripts/qh_long_record.py) as an analysis record."""
    _, common_series = _off()
    root = paths.EXTRA_RUNS / QH_LONG
    lv = []
    for level in ("coarse", "medium", "fine"):
        z = np.load(root / f"qh-EplM-1e+08-T1000-{level}{tag}.npz")
        detail = json.loads(str(z["detail"]))
        bad = [k for k, v in detail["checks"].items() if isinstance(v, dict) and not v.get("passed")]
        if bad or detail["solver_status"] != "OK":
            raise ValueError(f"long QH {level}: failed checks {bad}")
        if not np.array_equal(z["psi"], z["bh"] + z["correction"]):
            raise ValueError(f"long QH {level}: record != stage + correction")
        lv.append((z["t"], z["psi"], z["bh"], z["correction"], detail))
    t, ys = common_series([{"t": a[0], "psi": a[k]} for k in (1, 2, 3) for a in lv], dt=0.07)
    eco, bh, res = (np.vstack([ys[3 * j + i] for i in range(3)]) for j in range(3))
    return EntryRecord(
        entry_id="qh-EplM-1e+08-T1000", model="QH", params=dict(e0.params), value=e0.value, state="LONG_RECORD",
        reasons=[], block="-", usable_for_claims=True, experiment=dict(e0.experiment), coordinates={},
        x_interface=e0.x_interface, interface_kind=e0.interface_kind, t=t, eco=eco, bh=bh, res=res,
        residual_source="STORED_CORRECTION", native={}, dx=(0.2, 0.1, 0.05), dx_bh=(0.2, 0.1, 0.05), ratio=2.0,
        declared_order=dict(e0.declared_order), bh_reference={}, record_ids={}, modes=[],
        modes_status=e0.modes_status, modes_withdrawn=None, reflectivity=None,
        library_windows={"observable_resolution": {}}, coverage={}, not_covered=[], independent_method={},
        prescription_domain=e0.prescription_domain,
        provenance={"file": "signatures/runs/qh-long (not tracked)", "file_sha256": None,
                    "settings": lv[2][4]["settings"]},
        checks=["all run_quantum_horizon checks passed on three levels; record = stage + correction exactly"])


def packet_loop_tests(rec: EntryRecord, packet_times, half: float = 25.0) -> list:
    """For every packet after the first: suppression after removing L*c, and the predicted peak time of
    (L*c) near it (the previous packet carried once around the loop)."""
    from . import qh as qhmod
    from .delays import N_FFT_QH
    from .pulses import crest_envelope
    t, c = rec.t, rec.res[2]
    n_fft = max(N_FFT_QH, 1 << int(np.ceil(np.log2(4 * t.size))))
    w = 2 * np.pi * np.fft.rfftfreq(n_fft, t[1] - t[0])
    sel = (w > 1e-3) & (w <= 1.5)
    L = np.zeros(w.shape, complex)
    L[sel] = qhmod.loop(w[sel], rec.params["EplM"])["L"]
    Lc = np.fft.irfft(np.fft.rfft(c, n_fft) * np.conj(L), n_fft)[: t.size]
    width = int(round(2 * np.pi / 0.31 / (t[1] - t[0])))
    em, ep, ed = crest_envelope(c, width), crest_envelope(Lc, width), crest_envelope(c - Lc, width)
    out = []
    for k, tk in enumerate(packet_times[1:], start=2):
        m = (t >= tk - half) & (t <= min(tk + half, t[-1] - rules.RECORD_EDGE_M))
        km, kp = int(np.argmax(np.where(m, em, 0))), int(np.argmax(np.where(m, ep, 0)))
        out.append({"packet": k, "t_measured_crest": float(t[km]), "t_predicted_crest": float(t[kp]),
                    "amplitude_measured": float(em[km]), "amplitude_predicted": float(ep[kp]),
                    "suppression_after_removing_Lc": float(np.max(ed[m]) / np.max(em[m]))})
    return out


def run_qh_long(lib, write: bool = True) -> dict:
    """Signatures of the long QH record, per-packet loop tests, class with the E0 rules."""
    from . import signatures
    rec = load_qh_long(lib.entries["qh-EplM-1e+08-E0"])
    sig = json.loads(json.dumps(signatures.analyse_entry(rec), default=signatures._f))
    pu = sig["pulses"]
    times = [p["t"] for p in pu["pulses"]]
    out = {"note": "targeted addition (not version 1): QH E_Pl M = 1e8 recorded to 1000 M; scattering data "
                   "started at x_R = 600 (production 200) so that its start-plane artefacts fall after 1000 M",
           "settings": rec.provenance["settings"], "t_end": float(rec.t[-1]),
           "n_separated": pu["n_separated"], "count_per_level": pu["count_per_level"],
           "packet_times": times, "packet_amplitudes_over_A_ref": [p["amplitude_over_A_ref"] for p in pu["pulses"]],
           "spacings": [s["value"] for s in pu.get("spacings", [])],
           "spacing_sigma_num": [s["sigma_num"] for s in pu.get("spacings", [])],
           "ratios": [r["value"] for r in pu.get("amplitude_ratios", [])],
           "pulse_like": pu["pulse_like"], "spacing_scatter": pu["spacing_scatter"],
           "echo_loop_test": sig.get("echo_loop_test"), "class": sig["class"],
           "packet_loop_tests": packet_loop_tests(rec, times),
           "scattering_plane_test": scattering_plane_test(),
           "windows": {k: {"snr_num": v["snr_num"], "state": v["state"]} for k, v in sig["windows"].items()}}
    if write:
        target = paths.assert_writable(paths.RESULTS / "qh_long.json")
        target.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf8")
    return out
