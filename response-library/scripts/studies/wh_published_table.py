"""The published axial wormhole frequencies of Yang, Xia and Miao against the two throat coefficients.

    python scripts/studies/wh_published_table.py [--workers 6] [--output results/checks/wh-published-table.json]

Yang, Xia and Miao (arXiv:2406.00377v2, Table 6) list one frequency 2M omega per throat radius a/2M for axial l = 2
perturbations "with throat matter", obtained from time-domain evolutions with the Prony method (their section 3.2),
with the throat coefficient of their Eq. (37), (2 abar - 1)/abar^2 in units of 1/2M, i.e. 2(a - M)/a^2: the
historical "yxm-printed" prescription of eco_library.throat.  The table is typed in below from the arXiv version.

This script answers two questions for every row, a third for the table as a whole and a fourth for three rows,
with the library's frozen exterior solution (wh_outgoing_cauchy) and the contour rule of the pole census
(scripts/studies/wh_pole_census.py):

1. Is the published value a pole of the printed coefficient?  Newton iteration from the published value on the
   even condition Psi'(0+) = (Lambda/2) Psi(0) and on the odd condition Psi(0) = 0; the distance of the converged
   root from the published value is recorded.  A published value is a Prony estimate of a finite record, so its own
   error is not known; no agreement threshold is applied.
2. Where does that pole go under the perfect-fluid coefficient?  The even root of question 1 is continued in
   Lambda(s) = (1 - s) Lambda_printed + s Lambda_fluid, s = 0 ... 1 in STEPS equal steps, each started from the
   last root.  This identifies a pole of the corrected model with the published one by continuity; it does not say
   that this pole dominates a time-domain record of the corrected model.
3. The row of their table for the black hole (abar <= 1) is compared with the known Schwarzschild frequency: its
   distance is the accuracy of the published method where the answer is known.
4. What does a time-domain record ring at?  At the three smallest radii of the table (a/2M = 1.06, 1.1, 1.2) the
   frozen stage-1 solver evolves experiment E0 (Gaussian of width 4 M from r* = 55 M, observer at r* = 95 M, 520 M)
   with each coefficient, at dx = 0.1 and 0.05 M.  The record itself in [250, 505] M, sampled every 0.56 M by a
   cubic spline, is decomposed by the matrix-pencil method with the settings of wh_td_poles.py (pencil parameter N/3,
   singular values above 1e-7 of the largest); no pole value enters the extraction.  The least-damped extracted
   frequency and the distances of the extracted set from the published value, from the printed even pole and from the
   continued pole are recorded.  This is the published method applied to both coefficients, with a different
   estimator of the frequencies.  The extraction settings are those of wh_td_poles.py, unchanged; a trial run with
   the same settings preceded this one.

Not answered here: which poles of the corrected model are the least damped at the other 16 radii (no complete search
and no time-domain run are made there; docs/JUNCTION.md, section 5, gives the complete census at the library's four
radii).

Every root is solved again under the census's four numerical variants; the largest displacement is its numerical
spread sigma_num (an estimate, not a bound).  A root counts as converged only if its normalised residual is at most
TOL; otherwise its state is NOT_CONVERGED and no number derived from it is reported.
"""
from __future__ import annotations

import argparse
import cmath
import json
import os
import platform
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import scipy
from scipy.interpolate import CubicSpline
from scipy.optimize import root

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from eco_library import modes, throat  # noqa: E402

OUT = ROOT/"results"/"checks"/"wh-published-table.json"
TOL = 2e-8                      # the census's root tolerance on the normalised residual
STEPS = 40
ESCAPE = 5.                     # a Newton iterate with |M omega| beyond this abandons the search
VARIANTS = ({"angle_offset": .15}, {"length": 120.}, {"order": 20}, {"rtol": 2e-12})    # as wh_pole_census.py
TD_ABARS = (1.06, 1.1, 1.2)     # time-domain records: the three smallest radii of the table
TD_STEPS = (.1, .05)
TD_END, TD_WINDOW, TD_SAMPLING, SV_REL = 520., (250., 505.), .56, 1e-7     # extraction as in wh_td_poles.py

# arXiv:2406.00377v2, Table 6: abar = a/2M -> (2M omega_R, 2M omega_I), axial, l = 2, throat matter included
TABLE6 = {1.06: (0.782781, -0.039926), 1.1: (0.825691, -0.072068), 1.2: (0.862155, -0.137343),
          1.3: (0.862515, -0.183560), 1.4: (0.849047, -0.216146), 1.5: (0.831069, -0.238674),
          1.6: (0.807071, -0.254348), 1.7: (0.783574, -0.264669), 1.8: (0.759802, -0.271159),
          1.9: (0.736425, -0.274804), 2.0: (0.713806, -0.276322), 3.0: (0.535648, -0.247569),
          4.0: (0.423559, -0.208944), 5.0: (0.349308, -0.178177), 6.0: (0.296877, -0.154676),
          7.0: (0.257297, -0.136713), 8.0: (0.228097, -0.121663), 9.0: (0.200610, -0.093740),
          10.0: (0.171488, -0.062760)}
# their black-hole row (abar <= 1).  The Schwarzschild l = 2 fundamental mode is known (Leaver; the value below is the
# one stage 3 uses, signatures/eco_signatures/ringing.py), so this row measures the accuracy of the table's method.
TABLE6_BH = (0.747450, -0.178107)
BH_QNM = complex(0.3736716844, -0.0889623157)


def angle_for(w, offset=0.):
    return min(1.56, max(.65, -cmath.phase(w) + .35)) + offset


def residual(w, r0, parity, lam, angle_offset=0., **numeric):
    u, p = modes.runtime()["wh_outgoing_cauchy"](complex(w), r0, 2, 1., angle=angle_for(w, angle_offset), **numeric)
    value = throat.even_residual(u, p, lam) if parity == "even" else u
    return value/(abs(u) + abs(p) + 1e-300)


class _Escaped(Exception):
    pass


def solve(r0, parity, lam, guess, **numeric):
    """Newton (hybrid Powell) root of the mode condition; returns (omega, |residual|, converged)."""
    def fun(v):
        w = complex(v[0], v[1])
        if abs(w) > ESCAPE or w.imag >= 0 or w.real <= 0:
            raise _Escaped
        try:
            r = residual(w, r0, parity, lam, **numeric)
        except (ValueError, FloatingPointError, OverflowError):
            raise _Escaped
        return [r.real, r.imag]
    try:
        sol = root(fun, [complex(guess).real, complex(guess).imag], tol=TOL*1e-3)
        w = complex(*sol.x)
        res = abs(residual(w, r0, parity, lam, **numeric))
    except _Escaped:
        return complex(guess), float("inf"), False
    return w, float(res), bool(np.isfinite(res) and res <= TOL)


def spread(r0, parity, lam, w):
    """Largest displacement of the root under the numerical variants; None if a variant does not converge."""
    worst = 0.
    for v in VARIANTS:
        w2, _, ok = solve(r0, parity, lam, w, **v)
        if not ok:
            return None
        worst = max(worst, abs(w2 - w))
    return worst


def cx(w):
    return [float(w.real), float(w.imag)]


def one(abar):
    r0 = 2.*abar
    pub = complex(*TABLE6[abar])/2.                       # M omega
    lam_p, lam_f = throat.throat_lambda(r0, "yxm-printed"), throat.throat_lambda(r0, "perfect-fluid-shell")
    row = {"a_over_2M": abar, "r0_over_M": r0, "published_2M_omega": list(TABLE6[abar]), "published_M_omega": cx(pub),
           "lambda_printed_M": lam_p, "lambda_fluid_M": lam_f, "throat_inside_photon_sphere": bool(r0 < 3.)}
    for parity in ("even", "odd"):
        w, res, ok = solve(r0, parity, lam_p, pub)
        rec = {"state": "CONVERGED" if ok else "NOT_CONVERGED", "residual": res if np.isfinite(res) else None}
        if ok:
            rec.update(M_omega=cx(w), sigma_num=spread(r0, parity, lam_p, w),
                       distance_from_published=abs(w - pub), relative_distance=abs(w - pub)/abs(pub))
        row[f"printed_{parity}_root_from_published"] = rec
    start = row["printed_even_root_from_published"]
    cont = {"state": "NOT_RUN", "reason": "the printed even root did not converge"}
    if start["state"] == "CONVERGED":
        w = complex(*start["M_omega"])
        path, ok_all, max_step = [cx(w)], True, 0.
        for s in np.linspace(0., 1., STEPS + 1)[1:]:
            w2, res, ok = solve(r0, "even", (1 - s)*lam_p + s*lam_f, w)
            if not ok:
                ok_all = False
                break
            max_step = max(max_step, abs(w2 - w))
            w = w2
            path.append(cx(w))
        if ok_all:
            wf, res, ok = solve(r0, "even", lam_f, w)
            ok_all = ok
        if ok_all:
            w0 = complex(*start["M_omega"])
            cont = {"state": "CONVERGED", "M_omega": cx(wf), "two_M_omega": cx(2*wf), "residual": res,
                    "sigma_num": spread(r0, "even", lam_f, wf), "largest_step": max_step,
                    "shift_from_printed": abs(wf - w0), "relative_shift": abs(wf - w0)/abs(w0),
                    "relative_shift_re": (wf.real - w0.real)/w0.real, "relative_shift_im": (wf.imag - w0.imag)/w0.imag,
                    "Q_printed": w0.real/(2*abs(w0.imag)), "Q_fluid": wf.real/(2*abs(wf.imag)), "path": path}
        else:
            cont = {"state": "NOT_CONVERGED", "steps_done": len(path) - 1, "path": path,
                    "reason": "a continuation step missed the residual tolerance or left the search region"}
    row["fluid_even_root_continued_from_printed"] = cont
    return row


def evolve(job):
    """One record of experiment E0 at throat radius 2 abar M with the named throat prescription."""
    abar, dx, prescription = job
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    rt = modes.runtime()
    r0 = 2.*abar
    offset = float(rt["schwarzschild_rstar"](r0))
    source, observer = 55. - offset, 95. - offset
    cfg = rt["Config"](M=1., ell=2, dx=dx, cfl=.35, t_max=TD_END, pulse_center=source, extraction_x=observer,
                       pulse_width=4., sample_every=2)
    x, V, _, _ = rt["wormhole_grid"](r0, cfg=cfg, dx=dx, x_left=-400., x_right=400.)
    lam = throat.throat_lambda(r0, prescription)
    t, rec, num = rt["evolve_wave"](x, V, t_max=TD_END, cfl=.35, pulse_center=source, pulse_width=4.,
                                    extraction_points={"observer": observer}, left_bc="outgoing", sample_every=2,
                                    ell=2, interface_jump={"x": 0., "Lambda": lam})
    tt = np.arange(TD_WINDOW[0], TD_WINDOW[1], TD_SAMPLING)
    y = CubicSpline(np.asarray(t), np.asarray(rec["observer"]))(tt)
    n = y.size
    Y = np.lib.stride_tricks.sliding_window_view(y, n//3 + 1)
    _, sv, Vh = np.linalg.svd(Y, full_matrices=False)
    order = int(np.sum(sv > SV_REL*sv[0]))
    Vm = Vh[:order].conj().T
    z = np.linalg.eigvals(np.linalg.pinv(Vm[:-1]) @ Vm[1:])
    w = 1j*np.log(z)/TD_SAMPLING
    w = w[(w.real > 0) & (w.imag < 0)]
    return {"a_over_2M": abar, "dx": dx, "prescription": prescription, "lambda_M": lam,
            "stable": bool(num["stability_pass"]), "model_order": order,
            "rms_in_window": float(np.sqrt(np.mean(y**2))),
            "extracted_M_omega": [cx(v) for v in sorted(w, key=lambda v: -v.imag)]}


def time_domain(rows, workers):
    by = {r["a_over_2M"]: r for r in rows}
    jobs = [(a, dx, k) for a in TD_ABARS for dx in TD_STEPS for k in ("yxm-printed", "perfect-fluid-shell")]
    if workers > 1:
        with Pool(min(workers, len(jobs))) as pool:
            recs = pool.map(evolve, jobs, chunksize=1)
    else:
        recs = [evolve(j) for j in jobs]
    for rec in recs:
        row = by[rec["a_over_2M"]]
        w = np.array([complex(*v) for v in rec["extracted_M_omega"]])
        refs = {"published": complex(*row["published_M_omega"])}
        e, c = row["printed_even_root_from_published"], row["fluid_even_root_continued_from_printed"]
        if e["state"] == "CONVERGED":
            refs["printed_even_pole"] = complex(*e["M_omega"])
        if c["state"] == "CONVERGED":
            refs["continued_pole"] = complex(*c["M_omega"])
        rec["least_damped_M_omega"] = cx(w[0]) if w.size else None
        rec["least_damped_2M_omega"] = cx(2*w[0]) if w.size else None
        rec["distance_of_extracted_set_from"] = {k: (float(np.min(np.abs(w - v))) if w.size else None)
                                                  for k, v in refs.items()}
        rec["distance_of_least_damped_from"] = {k: (float(abs(w[0] - v)) if w.size else None)
                                                 for k, v in refs.items()}
    return recs


def largest(records, prescription, reference):
    """Largest distance of the least-damped extracted frequency from the reference; None if one is missing."""
    values = [r["distance_of_least_damped_from"].get(reference) for r in records if r["prescription"] == prescription]
    return None if any(v is None for v in values) else max(values)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--output", type=Path, default=OUT)
    args = ap.parse_args(argv)
    abars = sorted(TABLE6)
    if args.workers > 1:
        with Pool(args.workers) as pool:
            rows = pool.map(one, abars, chunksize=1)
    else:
        rows = [one(a) for a in abars]
    bh_pub = complex(*TABLE6_BH)/2.
    td = time_domain(rows, args.workers)
    even = [r["printed_even_root_from_published"] for r in rows]
    cont = [r["fluid_even_root_continued_from_printed"] for r in rows]
    conv = [c for c in cont if c["state"] == "CONVERGED"]
    out = {"what": __doc__.split("\n")[0],
           "source": "arXiv:2406.00377v2 (Eur. Phys. J. C 85, 742), Table 6; coefficient of their Eq. (37)/(B.3)",
           "units": "published values are 2M omega; M omega = half of them; r0/M = 2 a/2M",
           "method": {"exterior": "frozen wh_outgoing_cauchy", "contour_angle": "min(1.56, max(0.65, -arg(w) + 0.35)) rad",
                      "root_tolerance": TOL, "continuation_steps": STEPS, "variants": list(VARIANTS),
                      "escape_abs_M_omega": ESCAPE},
           "prescriptions": {k: throat.describe(k) for k in ("yxm-printed", "perfect-fluid-shell")},
           "black_hole_row": {"published_2M_omega": list(TABLE6_BH), "known_M_omega": cx(BH_QNM),
                              "relative_distance": abs(bh_pub - BH_QNM)/abs(BH_QNM),
                              "meaning": "the accuracy of the published method on a frequency that is known"},
           "rows": rows,
           "time_domain": {"experiment": "E0: Gaussian of width 4 M from r* = 55 M, observer r* = 95 M, 520 M; "
                                         "frozen evolve_wave with interface_jump, cfl 0.35, x in [-400, 400] M",
                           "extraction": {"window_M": list(TD_WINDOW), "sampling_M": TD_SAMPLING, "pencil": "N/3",
                                          "singular_value_cut": SV_REL,
                                          "kept": "Re omega > 0 and Im omega < 0, sorted by damping"},
                           "records": td},
           "summary": {
               "rows": len(rows),
               "time_domain_records_stable": all(r["stable"] for r in td),
               "time_domain_largest_distance_printed_record_from_printed_pole":
                   largest(td, "yxm-printed", "printed_even_pole"),
               "time_domain_largest_distance_fluid_record_from_continued_pole":
                   largest(td, "perfect-fluid-shell", "continued_pole"),
               "printed_even_converged": sum(e["state"] == "CONVERGED" for e in even),
               "largest_relative_distance_printed_even": max((e["relative_distance"] for e in even
                                                              if e["state"] == "CONVERGED"), default=None),
               "continued_converged": len(conv),
               "relative_shift_range": [min(c["relative_shift"] for c in conv), max(c["relative_shift"] for c in conv)]
               if conv else None},
           "is_error_bound": False,
           "provenance": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                          "platform": platform.system()}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n", encoding="utf8",
                           newline="\n")
    for r in rows:
        e, o, c = (r["printed_even_root_from_published"], r["printed_odd_root_from_published"],
                   r["fluid_even_root_continued_from_printed"])
        print(f"a/2M={r['a_over_2M']:5.2f}  even {e['state'][:4]} d/|w|={e.get('relative_distance', float('nan')):.2e}"
              f"  odd {o['state'][:4]} d/|w|={o.get('relative_distance', float('nan')):.2e}"
              f"  fluid {c['state'][:4]} " + (f"2Mw={c['two_M_omega'][0]:.6f}{c['two_M_omega'][1]:+.6f}i "
                                               f"shift={c['relative_shift']:.3f}" if c["state"] == "CONVERGED" else ""))
    for rec in td:
        print(f"TD a/2M={rec['a_over_2M']:4.2f} dx={rec['dx']:.2f} {rec['prescription']:19s} least damped 2M omega = "
              f"{rec['least_damped_2M_omega']}; distances {rec['distance_of_least_damped_from']}")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
