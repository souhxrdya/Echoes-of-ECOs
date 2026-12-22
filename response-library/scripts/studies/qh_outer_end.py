"""The step-independent part of the quantum-horizon comparison at E_Pl M = 1e6: the outer end of the barrier data.

usage: python scripts/studies/qh_outer_end.py [--workers 3] [--output results/checks/qh-outer-end.json]

The like-for-like test (docs/VALIDATION.md, section 6) compares the frequency-domain response C_h, built with the
wall PDE's own causal kernel, with that PDE, Q_h, at the PDE step h.  At E_Pl M = 1e6 the late difference
d_h = C_h - Q_h does not vanish with h.  The frequency-domain side takes the barrier's coefficients from a plane wave
started at the outer end x_R = 200 M of the integration, which cuts the potential off there.  For V << omega^2 the
cut reflects the fraction V(x_R)/(4 omega^2) of an outgoing wave, and this copy reaches the observer x_o a time
2 (x_R - x_o) after the wave.
The wall PDE's domain ends at 400 M, so nothing returns from its end within the record.

The comparison is repeated here with x_R = 200 (the library's production value), 300, 400 and 600 M and the three PDE
steps of the library; the source, the kernel, the PDE and every other setting stay the same.  The step-independent part
A and the second-order part B h^2 of d_h are separated sample by sample from the two finest steps:
B = (d_h1 - d_h2)/(h1^2 - h2^2), A = d_h2 - B h2^2.  The coarsest step is not used in this split and checks it.

The study was made after the term had been seen.  It changes no gate, state or classification.  Its numbers are
numerical estimates, not bounds.
"""
from __future__ import annotations

import os
for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_key, "1")

import argparse
import hashlib
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT/"scripts"))

from eco_library import quantum_horizon as qh  # noqa: E402

EPLM, SURFACE, OBSERVER = 1e6, -40., 95.
PRODUCTION_DX, PDE_STEPS = .05, (.05, .025, .0125)
OUTER_ENDS = (200., 300., 400., 600.)                  # the first is the library's production value
LATE = (190., 500.)
BINS = [(float(a), float(a+20)) for a in range(190, 510, 20)]


def production():
    """The production run (its measured source and barrier data) at the library's x_R."""
    return qh.run_quantum_horizon({"EplM": EPLM}, dx=PRODUCTION_DX, surface=SURFACE)


def pde(job):
    """The independent wall PDE at one step, on the production output grid."""
    h, t = job
    run = qh.independent_td(dx=h, surface=SURFACE, observer=OBSERVER, t_end=float(t[-1])+.1, EplM=EPLM)
    return CubicSpline(run["time"], run["correction"], extrapolate=False)(t)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--output", type=Path, default=ROOT/"results"/"checks"/"qh-outer-end.json")
    args = ap.parse_args(argv)
    import qh_causal_control as causal
    started = time.perf_counter()
    run = production()
    t = run["t"]
    with ProcessPoolExecutor(args.workers) as pool:
        Q = dict(zip(PDE_STEPS, pool.map(pde, [(h, t) for h in PDE_STEPS])))
    walls = {h: causal.wall_kernel(h, t_end=float(t[-1])+.1, surface=SURFACE, EplM=EPLM) for h in PDE_STEPS}
    rt, grid, nfft = qh._runtime(), run["scattering"]["omega"], int(run["response"]["nfft"])
    late = (t >= LATE[0]) & (t <= LATE[1])
    norm = lambda y: float(np.linalg.norm(y[late]))
    h0, h1, h2 = PDE_STEPS
    potential = lambda x: float(rt["rw_potential"](rt["r_from_schwarzschild_rstar"](np.array([x])), 2, 1.)[0])
    first = run["response"]["correction"]
    crest = float(t[np.argmax(np.abs(first))])
    spectrum = np.abs(np.fft.rfft(np.where(late, first, 0.), nfft))**2
    omega = 2*np.pi*np.fft.rfftfreq(nfft, float(t[1]-t[0]))
    omega_c = float(np.sum(omega*spectrum)/np.sum(spectrum))
    rows = []
    for xR in OUTER_ENDS:
        rb, tb, te = rt["barrier_coefficients_vectorized"](grid, 2, 1., xL=SURFACE, xR=xR,
                                                           step=run["metadata"]["scattering_step"], extract=OBSERVER)
        data = {"omega": grid, "R_barrier": rb, "T_infinity": tb, "T_detector": te, "surface": SURFACE,
                "observer": OBSERVER}
        if xR == OUTER_ENDS[0] and not np.array_equal(te, run["scattering"]["T_detector"]):
            raise ArithmeticError("the barrier data at the production x_R do not reproduce the production run")
        d = {h: causal.response_with_wall(run["source"], t, data, walls[h], nfft=nfft)["correction"]-Q[h]
             for h in PDE_STEPS}
        B = (d[h1]-d[h2])/(h1**2-h2**2)
        A = d[h2]-B*h2**2
        after = late & (t >= 430.)
        rows.append({
            "x_R": xR, "V_at_x_R": potential(xR), "predicted_reflection_V_over_4_omega2": potential(xR)/(4*omega_c**2),
            "predicted_copy_crest_M": crest+2*(xR-OBSERVER),
            "copy_crest_inside_late_window": bool(LATE[0] <= crest+2*(xR-OBSERVER) <= LATE[1]),
            "late_relative_by_pde_step": {f"{h:g}": norm(d[h])/norm(Q[h]) for h in PDE_STEPS},
            "step_independent_part_relative": norm(A)/norm(Q[h2]),
            "second_order_part_relative_by_pde_step": {f"{h:g}": norm(B)*h**2/norm(Q[h2]) for h in PDE_STEPS},
            "correlation_of_the_two_parts": float(np.dot(A[late], B[late])/(np.linalg.norm(A[late])
                                                                            * np.linalg.norm(B[late]))),
            "coarsest_step_predicted_from_the_split": norm(A+B*h0**2)/norm(Q[h0]),
            "share_of_step_independent_part_after_430_M": float(np.sum(A[after]**2)/np.sum(A[late]**2)),
            "step_independent_part_crest": {"t_M": float(t[late][np.argmax(np.abs(A[late]))]),
                                            "over_first_return_crest": float(np.max(np.abs(A[late]))
                                                                             / np.max(np.abs(first)))},
            "rms_by_20_M": [{"window_M": [a, b], "step_independent_part": float(np.sqrt(np.mean(A[m]**2))),
                             "correction": float(np.sqrt(np.mean(Q[h2][m]**2)))}
                            for a, b in BINS for m in [(t >= a) & (t < b)]]})
    catalogue = json.loads((ROOT/"results"/"catalogue.json").read_text(encoding="utf8"))
    stored = {}
    for e in catalogue["entries"]:
        if e["model"] == "QH":
            c = e["observable_resolution"]["late"]["non_subdominant_controls_relative"]
            stored[f"{e['params']['EplM']:g}"] = c["QH_RADIUS300_CORRECTION"]
    lf = lambda p: hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    out = {"study": "qh-outer-end", "version": 1, "units": "M = 1", "EplM": EPLM, "surface": SURFACE,
           "observer": OBSERVER, "production_dx": PRODUCTION_DX, "pde_steps": list(PDE_STEPS),
           "late_window_M": list(LATE), "first_return_crest_M": crest, "late_mean_omega": omega_c, "rows": rows,
           "stored_control_x_R_300_late_relative": stored,
           "stored_control_source": ("results/catalogue.json: observable_resolution.late."
                                     "non_subdominant_controls_relative.QH_RADIUS300_CORRECTION"),
           "is_error_bound": False,
           "producer": {"script": "scripts/studies/qh_outer_end.py", "sha256_lf": lf(Path(__file__)),
                        "quantum_horizon_sha256_lf": lf(ROOT/"eco_library"/"quantum_horizon.py"),
                        "qh_causal_control_sha256_lf": lf(ROOT/"scripts"/"qh_causal_control.py")},
           "wall_seconds": time.perf_counter()-started}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False)+"\n", encoding="utf8",
                           newline="\n")
    print(f"first return crest {crest:.1f} M, mean frequency {omega_c:.3f}; stored control {stored}")
    for r in rows:
        print(f"x_R {r['x_R']:g}: late "+", ".join(f"{k}: {v:.4e}" for k, v in r["late_relative_by_pde_step"].items())
              + f"; step-independent {r['step_independent_part_relative']:.3e} (predicted copy at "
              f"{r['predicted_copy_crest_M']:.0f} M, found at {r['step_independent_part_crest']['t_M']:.0f} M); "
              f"coarsest step from the split {r['coarsest_step_predicted_from_the_split']:.4e}")
    print(f"wrote {args.output} ({out['wall_seconds']:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
