"""Do the wormhole time-domain records ring at the poles of their own throat coefficient? (docs/JUNCTION.md section 5)

usage: python scripts/studies/wh_td_poles.py [--runs runs] [--output results/checks/wh-td-poles.json]

The time-domain records (eco_library.solvers, the frozen finite-difference evolution with the throat jump) and the
pole census (scripts/studies/wh_pole_census.py: complex-contour shooting with the parity condition) share only the
Regge-Wheeler potential and the throat coefficient.  This study extracts damped sinusoids from the records without
using any pole value, and asks which census poles they contain.

Records.  Production: the fine-level WH and BH records of the library blocks B0-B3 (runs/blocks, the corrected
coefficient), read with the archive checks of eco_library.offfiducial.load_job.  Control: the fine-level records of
the entry files made with the printed coefficient, those of the first version of this library, read from Git (commit
OLD_COMMIT; branch historical, tag wh-junction-yxm-historical).

Method (fixed before the production records were analysed).  The residual WH_fine - BH_fine on [250, 505] M is
taken at every 16th output sample (0.56 M; no interpolation) and decomposed by the matrix-pencil method: pencil
parameter N/3, signal subspace = singular values above 1e-7 of the largest, frequencies omega = i ln(z)/dt in the
exp(-i omega t) convention, complex amplitudes by least squares at t = 250 M.  For every census pole (even and odd,
both coefficients) with |Im omega| <= 0.06 the distance to the nearest extracted frequency is reported.  Two
variants show the sensitivity of the extraction (window start 300 M; every 8th sample, 0.28 M); their spread is
descriptive, not an error bound.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from eco_library import offfiducial as off  # noqa: E402

BLOCKS = {"B0": 2.005, "B1": 2.0005, "B2": 2.05, "B3": 2.02}     # eco_library.catalogue_base.BLOCKS
OLD_COMMIT = "6bc7590406e8c8be10e3c715d395295f30d1eacb"
CENSUS = ROOT/"results"/"checks"/"wh-pole-census.json"
WINDOW = (250., 505.)
STRIDE = 16
SV_REL = 1e-7
IM_MAX = .06
VARIANTS = {"default": (WINDOW[0], STRIDE), "start_300": (300., STRIDE), "stride_8": (WINDOW[0], 8)}


def matrix_pencil(y, dt, t0):
    n = y.size
    L = n//3
    Y = np.lib.stride_tricks.sliding_window_view(y, L+1)
    _, s, vh = np.linalg.svd(Y, full_matrices=False)
    order = int(np.sum(s > SV_REL*s[0]))
    V = vh[:order].conj().T
    z = np.linalg.eigvals(np.linalg.pinv(V[:-1]) @ V[1:])
    amp = np.linalg.lstsq(z[None, :]**np.arange(n)[:, None], y.astype(complex), rcond=None)[0]
    w = 1j*np.log(z)/dt
    return w, amp, order, s


def residual(t_wh, psi_wh, t_bh, psi_bh, start, stride):
    if t_wh.shape != t_bh.shape or np.max(np.abs(t_wh-t_bh)) > 1e-9*t_wh[-1]:   # same steps, rounding apart
        raise ValueError("WH and BH records are not on the same output grid")
    dt = float(t_wh[1]-t_wh[0])
    if not np.allclose(np.diff(t_wh), dt, rtol=0, atol=1e-9):
        raise ValueError("non-uniform output grid")
    i0 = int(np.argmin(np.abs(t_wh-start)))
    i1 = int(np.searchsorted(t_wh, WINDOW[1]+1e-9))
    idx = np.arange(i0, i1, stride)
    return (psi_wh-psi_bh)[idx], dt*stride, float(t_wh[i0])


def production_records(runs):
    out = {}
    for block, r0 in BLOCKS.items():
        root = runs/"blocks"/block
        plan = json.loads((root/"plan.json").read_text(encoding="utf8"))
        if plan["points"]["WH"]["params"] != {"r0_over_M": r0}:
            raise ValueError(f"{root}: the plan's WH point {plan['points']['WH']['params']} is not r0/M = {r0:g}")
        recs = {}
        for label in ("WH_fine", "BH_fine"):
            job = plan["jobs"][label]
            rec = off.load_job(root, job, None, mode="historical")
            recs[label] = (np.asarray(rec["t"]), np.asarray(rec["psi"]))
            meta = rec["metadata"]
        lam = meta.get("throat_Lambda")
        out[r0] = {"records": recs, "source": {"root": f"runs/blocks/{block}", "plan_sha256": hashlib.sha256(
            (root/"plan.json").read_bytes()).hexdigest(), "WH_identity": plan["jobs"]["WH_fine"]["identity"],
            "BH_identity": plan["jobs"]["BH_fine"]["identity"], "throat_Lambda": lam,
            "throat_prescription": meta.get("throat_prescription")}}
    return out


def historical_records():
    out = {}
    for r0 in BLOCKS.values():
        name = f"response-library/results/entries/wh-r0_over_M-{r0:g}-E0.h5"
        raw = subprocess.run(["git", "show", f"{OLD_COMMIT}:{name}"], cwd=ROOT, capture_output=True, check=True).stdout
        with h5py.File(io.BytesIO(raw), "r") as f:
            recs = {"WH_fine": (f["arrays/native/eco_fine/t"][:], f["arrays/native/eco_fine/psi"][:]),
                    "BH_fine": (f["arrays/native/bh_fine/t"][:], f["arrays/native/bh_fine/psi"][:])}
        out[r0] = {"records": recs, "source": {"file": f"git {OLD_COMMIT[:7]}:{name}",
                                               "sha256": hashlib.sha256(raw).hexdigest()}}
    return out


def census_poles(census, r0):
    sets = {}
    for presc in ("perfect-fluid-shell", "yxm-printed"):
        for parity in ("even", "odd"):
            roots = census["census"][presc][f"{r0:g}"][parity]["roots"]
            sets[f"{presc}:{parity}"] = [complex(*r["omega"]) for r in roots if abs(r["omega"][1]) <= IM_MAX]
    return sets


def analyse(rec, sets):
    rows = {}
    for name, (start, stride) in VARIANTS.items():
        y, dt, t0 = residual(*rec["WH_fine"], *rec["BH_fine"], start, stride)
        w, amp, order, s = matrix_pencil(y, dt, t0)
        keep = (w.real > .05) & (w.real < 1.) & (w.imag < 0)
        w, amp = w[keep], amp[keep]
        scale = float(np.max(np.abs(amp))) if amp.size else 1.
        rows[name] = {"window_M": [t0, WINDOW[1]], "step_M": dt, "samples": int(y.size), "model_order": order,
                      "extracted": [{"omega": [z.real, z.imag], "relative_amplitude": float(abs(a)/scale)}
                                    for z, a in sorted(zip(w, amp), key=lambda p: p[0].real)
                                    if abs(z.imag) <= 2*IM_MAX],
                      "_w": w, "_a": amp/scale}
    out = {}
    for setname, poles in sets.items():
        out[setname] = []
        for p in poles:
            entry = {"pole": [p.real, p.imag]}
            for name, row in rows.items():
                w = row["_w"]
                if w.size:
                    k = int(np.argmin(np.abs(w-p)))
                    entry[name] = {"distance": float(abs(w[k]-p)), "relative_distance": float(abs(w[k]-p)/abs(p)),
                                   "nearest": [w[k].real, w[k].imag], "relative_amplitude": float(abs(row["_a"][k]))}
                else:
                    entry[name] = None
            ds = [entry[n]["nearest"] for n in VARIANTS if entry[n]]
            entry["variant_spread"] = float(max(abs(complex(*a)-complex(*b)) for a in ds for b in ds)) if ds else None
            out[setname].append(entry)
    for row in rows.values():
        row.pop("_w"), row.pop("_a")
    return {"extraction": rows, "census_poles": out}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", type=Path, default=ROOT/"runs")
    ap.add_argument("--output", type=Path, default=ROOT/"results"/"checks"/"wh-td-poles.json")
    args = ap.parse_args(argv)
    census = json.loads(CENSUS.read_text(encoding="utf8"))
    out = {"study": "wh-td-poles", "version": 1, "units": "M = 1", "time_convention": "exp(-i omega t)",
           "method": {"window_M": list(WINDOW), "stride_samples": STRIDE, "pencil": "N/3",
                      "singular_value_cut": SV_REL, "im_max": IM_MAX,
                      "variants": {k: {"start_M": a, "stride": b} for k, (a, b) in VARIANTS.items()}},
           "census": {"file": CENSUS.relative_to(ROOT).as_posix(),
                      "sha256": hashlib.sha256(CENSUS.read_bytes()).hexdigest()},
           "records": {}, "is_error_bound": False}
    for kind, recs in (("production (perfect-fluid-shell)", production_records(args.runs)),
                       ("historical (yxm-printed)", historical_records())):
        out["records"][kind] = {}
        for r0, rec in recs.items():
            res = analyse(rec["records"], census_poles(census, r0))
            out["records"][kind][f"{r0:g}"] = {"source": rec["source"], **res}
            print(f"{kind} r0 = {r0:g}:")
            for setname, rows in res["census_poles"].items():
                print(f"   {setname:26s} " + ", ".join(
                    f"{complex(*e['pole']):.5f}: {e['default']['distance']:.1e}" for e in rows if e["default"]))
    src = Path(__file__).read_bytes()
    out["producer"] = {"script": "scripts/studies/wh_td_poles.py", "sha256": hashlib.sha256(src).hexdigest()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False)+"\n", encoding="utf8", newline="\n")
    print("wrote", args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
