"""Thin-shell limit of a smooth wormhole: the regularisation and limiting procedure (docs/JUNCTION.md section 3).

usage: python scripts/studies/wh_smooth_throat.py [--workers 4] [--census results/checks/wh-pole-census.json]
                                                   [--output results/checks/wh-smooth-throat-limit.json]

Regularisation.  The thin-shell wormhole has ds^2 = -A dt^2 + A dx^2 + R^2 dOmega^2 with R(x) = r_S(|x| + r*(r0)) and
A = f(R) = 1 - 2M/R, r_S the inverse of the Schwarzschild tortoise function r* = r + 2M ln(r/2M - 1) and x the
throat-centred tortoise coordinate.  The smooth wormhole of width w (units of M) replaces |x| by

    l_w(x) = w [P(x/w) - 5/16]   (|x| < w),       l_w(x) = |x| - 5w/16   (|x| >= w),
    P(s) = (5 + 15 s^2 - 5 s^4 + s^6)/16,

which is C^3 (P(1) = 1, P'(1) = 1, P''(1) = P'''(1) = 0), even and convex (P'' = 30 (1 - s^2)^2/16 >= 0), with
l_w(0) = 0: the throat radius is r0 for every w, and for |x| >= w the geometry is exactly Schwarzschild (shifted in x
by 5w/16).  The matter is whatever the Einstein equations require: an anisotropic fluid (rho, p_r, p_t from G^a_b)
without shear stress, which tends to the perfect-fluid shell of the thin model (results/checks/wh-junction-
derivation.json, part C) as w -> 0.

Perturbations.  The axial master equation of such a background (derivation checks B1-B4) is

    -Psi'' + V Psi = omega^2 Psi,      V_fluid = A (l-1)(l+2)/R^2 + R (1/R)'',      l = 2,

and, for contrast, the equation with the (x phi) stress of the matter dropped (delta T_13 = 0, Yang, Xia and Miao,
Appendix A):  V_drop = V_fluid + 16 pi A p_t,  16 pi A p_t = 2 R''/R + (ln A)''.  With R' = f l', R'' = f (2M/R^2) l'^2
+ f l'', (ln A)' = 2M l'/R^2 the thin limit of R(1/R)'' = -R''/R + 2 R'^2/R^2 carries the delta coefficient
-[R']/r0 = -2 f0/r0 = Lambda_fluid = -2(r0 - 2M)/r0^2, and 16 pi A p_t adds 4(r0 - M)/r0^2, so V_drop carries 2/r0.
Neither tends to the printed coefficient 2(r0 - M)/r0^2.

Poles.  Even (Psi'(0) = 0) and odd (Psi(0) = 0) solutions are integrated across the layer 0 <= x <= w (DOP853,
rtol 1e-12, atol 1e-14) and matched at x = w to the outgoing Schwarzschild solution (the frozen wh_outgoing_cauchy at
the areal radius R(w)); the Wronskian, analytic in omega, vanishes at a pole.  For each throat radius, model
(fluid, drop) and the n = 0, 1 poles of each parity, the pole is found at the smallest width (w = 0.4/2^9 M) by
Newton iterations from the junction pole of the same model, then continued to w = 0.4 M by doubling (each width
seeded by extrapolating the last two converged poles linearly in w).  A width counts as converged only if the
normalised Wronskian residual is at most 1e-9; an unconverged width is kept in the track with converged = false and
enters no observed order.  Junction poles: fluid, the production residual (eco_library.modes.wh_residual), seeded by
the pole census; drop, the same residual with Lambda = 2/r0, continued in Lambda from the census's yxm-printed poles
in 40 equal steps.  The observed order log2(d(w)/d(w/2)) of d(w) = |omega(w) - omega_junction| is recorded.  For
each even pole at the smallest converged width (the smallest width unless its residual misses the 1e-9 rule; the
width used is recorded) the nearest junction pole of each coefficient (Lambda_fluid, 2/r0 and the
printed 2(r0 - M)/r0^2) is found among that coefficient's known poles (the census roots for Lambda_fluid and the
printed coefficient, the continued poles for 2/r0) and a Newton solution of the junction condition started from the
smooth pole, which counts only if its normalised residual is at most 1e-9; the coefficient whose pole is nearest is
recorded.
All numbers are numerical estimates, not bounds.
"""
from __future__ import annotations

import argparse
import cmath
import hashlib
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from eco_library import modes, throat  # noqa: E402

M = 1.
ELL = 2
RADII = (2.0005, 2.005, 2.02, 2.05)
WIDTHS = tuple(.4/2**k for k in range(10))
NEWTON_RESIDUAL_TOL = 1e-9
MODELS = ("fluid", "drop")
LAMBDA_STEPS = 40


def rstar(r):
    return r + 2*M*math.log(r/(2*M)-1)


def r_of(rho):
    """Areal radius and f at tortoise rho (principal Lambert W; f = W/(1+W) without cancellation)."""
    W = lambertw(np.exp(np.asarray(rho)/(2*M)-1)).real
    return 2*M*(1+W), W/(1+W)


def layer(x, width, r0):
    """R, R', R'', f, l', l'' at 0 <= x <= width."""
    s = x/width
    ell = width*((5+15*s**2-5*s**4+s**6)/16-5/16)
    l1 = (30*s-20*s**3+6*s**5)/16
    l2 = 30*(1-s**2)**2/(16*width)
    R, f = r_of(rstar(r0)+ell)
    R1 = f*l1
    R2 = f*(2*M/R**2)*l1**2+f*l2
    return R, R1, R2, f, l1, l2


def potential(x, width, r0, model):
    R, R1, R2, f, l1, l2 = layer(x, width, r0)
    v = f*(ELL-1)*(ELL+2)/R**2-R2/R+2*R1**2/R**2
    if model == "drop":
        v = v+2*R2/R+2*M*l2/R**2-4*M*f*l1**2/R**3
    return v


def wronskian(w, r0, width, parity, model):
    """Analytic matching function and its normalised value."""
    w = complex(w)
    y0 = [1+0j, 0j] if parity == "even" else [0j, 1+0j]
    sol = solve_ivp(lambda x, y: [y[1], (potential(x, width, r0, model)-w*w)*y[0]], (0., width), y0,
                    method="DOP853", rtol=1e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    psi, dpsi = sol.y[:, -1]
    a = float(r_of(rstar(r0)+11*width/16)[0])
    u, p = modes.runtime()["wh_outgoing_cauchy"](w, a, ELL, M, angle=angle_for(w))
    W = psi*p-dpsi*u
    return complex(W), abs(W)/(abs(psi)*abs(p)+abs(dpsi)*abs(u))


def angle_for(w):
    """Exterior contour angle, the census rule (scripts/studies/wh_pole_census.py): rotated past -arg(w)."""
    return min(1.56, max(.65, -cmath.phase(complex(w))+.35))


def junction(w, r0, parity, lam):
    u, p = modes.runtime()["wh_outgoing_cauchy"](complex(w), r0, ELL, M, angle=angle_for(w))
    f = throat.even_residual(u, p, lam) if parity == "even" else u
    return complex(f), abs(f)/(abs(u)+abs(p))


def newton(fun, w, max_iter=60):
    """Newton iteration kept below the real axis.  The difference step is at most a tenth of |Im w|, so that the
    derivative resolves narrow resonances (|Im w| down to about 1e-7 here)."""
    w = complex(w)
    for _ in range(max_iter):
        h = max(min(1e-7*max(1., abs(w)), .1*abs(w.imag)), 1e-12)
        f = fun(w)
        d = (fun(w+h)-fun(w-h))/(2*h)
        step = -f/d
        new = w+step
        while new.imag >= 0:
            step *= .5
            new = w+step
        w = new
        if abs(step) <= 1e-14*max(1., abs(w)):
            break
    return w


def junction_lambda(model, r0, prescription=None):
    if prescription:
        return throat.throat_lambda(r0, prescription)
    return throat.throat_lambda(r0) if model == "fluid" else 2*M/r0


def junction_poles(census, r0, parity):
    """n = 0, 1 junction poles of both models (fluid from the census; drop continued in Lambda)."""
    key = repr(r0)
    fluid = [complex(*row["omega"]) for row in census["perfect-fluid-shell"][key][parity]["roots"][:2]]
    fluid = [newton(lambda z: junction(z, r0, parity, throat.throat_lambda(r0))[0], w) for w in fluid]
    if parity == "odd":
        return {"fluid": fluid, "drop": fluid}
    start = [complex(*row["omega"]) for row in census["yxm-printed"][key][parity]["roots"][:2]]
    lams = np.linspace(throat.throat_lambda(r0, "yxm-printed"), 2*M/r0, LAMBDA_STEPS+1)
    drop = []
    for w in start:
        for lam in lams:
            w = newton(lambda z, lam=lam: junction(z, r0, parity, lam)[0], w)
        drop.append(w)
    return {"fluid": fluid, "drop": drop}


def study(task):
    r0, census = task
    started = time.perf_counter()
    rows = []
    for parity in ("even", "odd"):
        poles = junction_poles(census, r0, parity)
        references = {"fluid_shell": throat.throat_lambda(r0), "two_over_r0": 2*M/r0,
                      "yxm_printed": throat.throat_lambda(r0, "yxm-printed")}
        key = repr(r0)
        known = {"fluid_shell": [complex(*row["omega"]) for row in census["perfect-fluid-shell"][key][parity]["roots"]],
                 "two_over_r0": poles["drop"],
                 "yxm_printed": [complex(*row["omega"]) for row in census["yxm-printed"][key][parity]["roots"]]}
        for model in MODELS:
            for n, wj in enumerate(poles[model]):
                fun = lambda z, width: wronskian(z, r0, width, parity, model)[0]
                track, good = [], []
                for width in sorted(WIDTHS):
                    seed = good[-1] if good else wj
                    if len(good) >= 2:                          # d grows linearly in w: extrapolate the doubling
                        guess = good[-1]+2*(good[-1]-good[-2])
                        seed = guess if guess.imag < 0 else seed
                    w = newton(lambda z, width=width: fun(z, width), seed)
                    residual = float(wronskian(w, r0, width, parity, model)[1])
                    converged = bool(residual <= NEWTON_RESIDUAL_TOL)
                    if converged:
                        good.append(w)
                    track.append({"width_M": width, "omega": [w.real, w.imag], "residual": residual,
                                  "converged": converged, "distance_to_junction_pole": abs(w-wj)})
                d = [row["distance_to_junction_pole"] for row in track]
                ok = [row["converged"] for row in track]
                orders = [math.log2(d[i+1]/d[i]) if ok[i] and ok[i+1] and d[i] > 0 and d[i+1] > 0 else None
                          for i in range(len(d)-1)]
                first = next((i for i, good_i in enumerate(ok) if good_i), None)
                smallest = None if first is None else complex(*track[first]["omega"])
                distances = {}
                if parity == "even" and smallest is not None:
                    for name, lam in references.items():
                        other = newton(lambda z, lam=lam: junction(z, r0, parity, lam)[0], smallest)
                        residual = float(junction(other, r0, parity, lam)[1])
                        candidates = list(known[name]) + ([other] if residual <= NEWTON_RESIDUAL_TOL else [])
                        best = min(candidates, key=lambda z: abs(z-smallest)) if candidates else None
                        distances[name] = {"Lambda": lam,
                                           "local_newton": {"pole": [other.real, other.imag], "residual": residual,
                                                            "converged": bool(residual <= NEWTON_RESIDUAL_TOL)},
                                           "known_poles": len(known[name]),
                                           "nearest_pole": None if best is None else [best.real, best.imag],
                                           "distance_from_test_width_pole": None if best is None
                                           else abs(best-smallest)}
                rows.append({"r0_over_M": r0, "parity": parity, "model": model, "n": n,
                             "junction_Lambda": None if parity == "odd" else junction_lambda(model, r0),
                             "junction_pole": [wj.real, wj.imag],
                             "junction_residual": float(junction(wj, r0, parity, junction_lambda(model, r0))[1]),
                             "track_increasing_width": track,
                             "widths_converged": sum(ok), "smallest_width_converged": ok[0],
                             "observed_order_from_smallest_width": orders,
                             "distance_at_smallest_width": d[0],
                             "test_width_M": None if first is None else track[first]["width_M"],
                             "junction_poles_near_the_test_width_pole": distances})
    return {"r0_over_M": r0, "rows": rows, "wall_seconds": time.perf_counter()-started}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--census", type=Path, default=ROOT/"results"/"checks"/"wh-pole-census.json")
    ap.add_argument("--output", type=Path, default=ROOT/"results"/"checks"/"wh-smooth-throat-limit.json")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    census_bytes = args.census.read_bytes()
    census = json.loads(census_bytes)["census"]
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(study, [(r0, census) for r0 in RADII]))
    rows = [row for r in results for row in r["rows"]]
    selects = {}
    for row in rows:
        if row["parity"] == "even" and row["test_width_M"] is None:
            selects[f"{row['model']} r0={row['r0_over_M']} n={row['n']}"] = "NO_WIDTH_CONVERGED"
        elif row["parity"] == "even":
            found = {k: v["distance_from_test_width_pole"]
                     for k, v in row["junction_poles_near_the_test_width_pole"].items()
                     if v["distance_from_test_width_pole"] is not None}
            selects[f"{row['model']} r0={row['r0_over_M']} n={row['n']}"] = (min(found, key=found.get) if found
                                                                             else "NONE")
    src = Path(__file__).read_bytes()
    out = {"study": "wh-smooth-throat-limit", "version": 1, "ell": ELL, "units": "M = 1",
           "widths_M": list(WIDTHS), "models": {
               "fluid": "V = A (l-1)(l+2)/R^2 + R (1/R)'' (anisotropic fluid, no shear stress)",
               "drop": "V_fluid + 16 pi A p_t (the (x phi) matter stress dropped, delta T_13 = 0)"},
           "regularisation": "l_w(x) = w [P(x/w) - 5/16] for |x| < w, |x| - 5w/16 outside; "
                             "P(s) = (5 + 15 s^2 - 5 s^4 + s^6)/16; R = r_S(l_w + r*(r0)), A = f(R)",
           "rows": rows, "nearest_junction_coefficient_at_smallest_converged_width": selects,
           "census_input_sha256": hashlib.sha256(census_bytes).hexdigest(),
           "producer": {"script": "scripts/studies/wh_smooth_throat.py", "sha256": hashlib.sha256(src).hexdigest(),
                        "throat_sha256": hashlib.sha256((ROOT/"eco_library"/"throat.py").read_bytes()).hexdigest()},
           "is_error_bound": False, "wall_seconds": time.perf_counter()-started}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False)+"\n", encoding="utf8", newline="\n")
    for row in rows:
        print(f"r0={row['r0_over_M']:<7} {row['parity']:4s} {row['model']:5s} n={row['n']} junction "
              f"{[round(x, 9) for x in row['junction_pole']]} d(w_min) {row['distance_at_smallest_width']:.2e} "
              f"orders {[None if o is None else round(o, 2) for o in row['observed_order_from_smallest_width'][:6]]}")
    print(json.dumps(selects, indent=0))
    print(f"wrote {args.output} ({out['wall_seconds']:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
