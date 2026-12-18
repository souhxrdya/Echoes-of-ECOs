"""Census of the axial thin-shell-wormhole poles in the predeclared search region (docs/JUNCTION.md section 5).

usage: python scripts/studies/wh_pole_census.py [--workers 8] [--output results/checks/wh-pole-census.json]

For each library throat radius r0/M (2.0005, 2.005, 2.02, 2.05), each reflection parity and each throat prescription
(perfect-fluid-shell, production; yxm-printed, historical) the zeros of the analytic mode function

    even:  F(w) = e^{-i w r*(r0)} [Psi'(0+) - (Lambda/2) Psi(0)],      odd:  F(w) = e^{-i w r*(r0)} Psi(0),

Psi the outgoing exterior solution normalised at infinity (the frozen wh_outgoing_cauchy; the factor is analytic and
has no zeros), are counted in the boxes of a fixed partition of the region 0.05 <= Re(M w) <= 1,
-0.6 <= Im(M w) <= -1e-12 by the argument principle: the winding of arg F along each box boundary, sampled adaptively
until every step of arg F is at most 0.5 rad.  Every segment is then sampled once more at twice the density; its
phase change must not move (an aliased step would move it by 2 pi).  The contour angle of the exterior solution is
chosen per frequency (0.65 rad near the real axis, more where |Im w|/Re w is large); F does not depend on it, and
the census records the change of F under a second angle at the boundary corners.

Each counted zero is located by Newton iterations on F from a lattice of starting points inside its box (boxes whose
count is not reached are split once); the box count must equal the number of distinct roots found.  Every root is
re-solved under four numerical variants (contour angle + 0.15, length 120, order 20, rtol 2e-12); the largest move is
its sigma_num.  The two lowest-Re roots of each parity are the catalogue selection rule of the frozen baseline (n = 0,
1 per reflection parity at the fiducial 2.0005); at the fiducial they are the starting points of the production even
family (eco_library.modes.WH_PRODUCTION_EVEN_SEEDS).  Roots with |Im w| below 1e-12 or outside the region are not
counted; no statement is made outside the region.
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

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from eco_library import modes, throat  # noqa: E402

RADII = (2.0005, 2.005, 2.02, 2.05)
PRESCRIPTIONS = ("perfect-fluid-shell", "yxm-printed")
PARITIES = ("even", "odd")
TOP = -1e-12
RE_EDGES = (.05, .3, .55, .8, 1.)
IM_EDGES = (-.6, -.2, -.03, TOP)
MAX_STEP_RAD = .5
BASE_POINTS_PER_UNIT = 160
MIN_SEGMENT = 1e-13
TOL = modes.TOLERANCE["WH"]
VARIANTS = ({"angle_offset": .15}, {"length": 120.}, {"order": 20}, {"rtol": 2e-12})


def angle_for(w, offset=0.):
    return min(1.56, max(.65, -cmath.phase(w)+.35)) + offset


def jost(w, r0, angle_offset=0., **numeric):
    w = complex(w)
    return modes.runtime()["wh_outgoing_cauchy"](w, r0, 2, 1., angle=angle_for(w, angle_offset), **numeric)


def mode_function(w, r0, parity, prescription, **numeric):
    """(F, normalised residual) at w."""
    u, p = jost(w, r0, **numeric)
    lam = throat.throat_lambda(r0, prescription)
    f = throat.even_residual(u, p, lam) if parity == "even" else u
    return complex(f), abs(f)/(abs(u)+abs(p)+1e-300)


class Segment:
    """Adaptive samples of F along a straight segment a -> b; phase change by summed wrapped increments."""

    def __init__(self, a, b, fun):
        self.a, self.b, self.fun = complex(a), complex(b), fun
        n = max(8, int(math.ceil(abs(b-a)*BASE_POINTS_PER_UNIT)))
        self.s = list(np.linspace(0., 1., n+1))
        self.f = [fun(self.point(t)) for t in self.s]
        self.refined = 0
        self._adapt()
        self.dphase = self._phase(self.s, self.f)
        self.min_abs_over_median = float(min(abs(v) for v in self.f)/np.median([abs(v) for v in self.f]))

    def point(self, t):
        return self.a + t*(self.b-self.a)

    def _adapt(self):
        i = 0
        while i < len(self.s)-1:
            step = abs(cmath.phase(self.f[i+1]/self.f[i]))
            if step > MAX_STEP_RAD and (self.s[i+1]-self.s[i])*abs(self.b-self.a) > MIN_SEGMENT:
                t = .5*(self.s[i]+self.s[i+1])
                self.s.insert(i+1, t)
                self.f.insert(i+1, self.fun(self.point(t)))
                self.refined += 1
                continue
            i += 1
        self.unresolved = sum(1 for i in range(len(self.s)-1)
                              if abs(cmath.phase(self.f[i+1]/self.f[i])) > MAX_STEP_RAD)

    @staticmethod
    def _phase(s, f):
        return float(sum(cmath.phase(f[i+1]/f[i]) for i in range(len(f)-1)))

    def doubled_check(self):
        s2, f2 = [], []
        for i in range(len(self.s)-1):
            t = .5*(self.s[i]+self.s[i+1])
            s2 += [self.s[i], t]
            f2 += [self.f[i], self.fun(self.point(t))]
        s2.append(self.s[-1])
        f2.append(self.f[-1])
        return abs(self._phase(s2, f2)-self.dphase)


def newton(fun, w, max_iter=80):
    """Newton on the analytic F (real-direction central difference); steps never cross to Im w >= 0."""
    w = complex(w)
    for _ in range(max_iter):
        h = 1e-7*max(1., abs(w))
        try:
            f = fun(w)
            d = (fun(w+h)-fun(w-h))/(2*h)
        except ValueError:
            return None
        if d == 0:
            return None
        step = -f/d
        new = w+step
        while new.imag >= 0:
            step *= .5
            new = w+step
            if abs(step) < 1e-16:
                return None
        if not (abs(new) < 3.):
            return None
        w = new
        if abs(step) <= 1e-14*max(1., abs(w)):
            return w
    return w


def winding(seg, box):
    """Counter-clockwise winding of F around a box from its four canonical segments."""
    (r0_, r1_), (i0_, i1_) = box
    total = (seg[("h", i0_, r0_, r1_)].dphase + seg[("v", r1_, i0_, i1_)].dphase
             - seg[("h", i1_, r0_, r1_)].dphase - seg[("v", r0_, i0_, i1_)].dphase)/(2*math.pi)
    return total


def segments_for(boxes, fun):
    seg = {}
    for (re0, re1), (im0, im1) in boxes:
        for key, a, b in ((("h", im0, re0, re1), complex(re0, im0), complex(re1, im0)),
                          (("h", im1, re0, re1), complex(re0, im1), complex(re1, im1)),
                          (("v", re0, im0, im1), complex(re0, im0), complex(re0, im1)),
                          (("v", re1, im0, im1), complex(re1, im0), complex(re1, im1))):
            if key not in seg:
                seg[key] = Segment(a, b, fun)
    return seg


def in_box(w, box):
    (re0, re1), (im0, im1) = box
    return re0 <= w.real <= re1 and im0 <= w.imag <= im1


def lattice(box, n_re=6, n_im=5):
    (re0, re1), (im0, im1) = box
    res = re0+(re1-re0)*(np.arange(n_re)+.5)/n_re
    if im1 >= -1e-9:                                 # the top row: seeds close to the real axis as well
        ims = [im1-1e-7, im1-1e-5, im1-1e-3] + list(im0+(im1-im0)*(np.arange(n_im)+.5)/n_im)
    else:
        ims = list(im0+(im1-im0)*(np.arange(n_im)+.5)/n_im)
    return [complex(a, b) for b in ims for a in res]


def locate(box, count, fun, res_fun, depth=0):
    roots = []
    for seed in lattice(box):
        w = newton(fun, seed)
        if w is None or not in_box(w, box):
            continue
        if res_fun(w) > TOL:
            continue
        if all(abs(w-r) > 1e-8*max(1., abs(w)) for r in roots):
            roots.append(w)
        if len(roots) == count:
            break
    if len(roots) < count and depth < 2:
        (re0, re1), (im0, im1) = box
        rm, im_ = .5*(re0+re1), .5*(im0+im1)
        subs = [((re0, rm), (im0, im_)), ((rm, re1), (im0, im_)), ((re0, rm), (im_, im1)), ((rm, re1), (im_, im1))]
        seg = segments_for(subs, fun)
        roots = []
        for b in subs:
            n = int(round(winding(seg, b)))
            if n:
                roots += locate(b, n, fun, res_fun, depth+1)
    return roots


def census(task):
    prescription, r0, parity = task
    started = time.perf_counter()
    fun = lambda w: mode_function(w, r0, parity, prescription)[0]
    res_fun = lambda w: mode_function(w, r0, parity, prescription)[1]
    boxes = [((RE_EDGES[i], RE_EDGES[i+1]), (IM_EDGES[j], IM_EDGES[j+1]))
             for i in range(len(RE_EDGES)-1) for j in range(len(IM_EDGES)-1)]
    seg = segments_for(boxes, fun)
    doubled = {k: s.doubled_check() for k, s in seg.items()}
    rows, roots = [], []
    for box in boxes:
        wind = winding(seg, box)
        n = int(round(wind))
        found = locate(box, n, fun, res_fun) if n > 0 else []
        rows.append({"re": list(box[0]), "im": list(box[1]), "winding": wind, "count": n,
                     "located": len(found), "complete": len(found) == n and abs(wind-n) < .05})
        roots += found
    out = []
    for w in sorted(roots, key=lambda z: z.real):
        f, res = mode_function(w, r0, parity, prescription)
        moves = []
        for v in VARIANTS:
            vf = lambda z, v=v: mode_function(z, r0, parity, prescription, **v)[0]
            wv = newton(vf, w)
            moves.append(None if wv is None else abs(wv-w))
        ok = all(m is not None for m in moves)
        spread = max(moves) if ok else None
        out.append({"omega": [w.real, w.imag], "residual": res, "quality_factor": w.real/(-2*w.imag),
                    "sigma_num": spread if ok and spread > 1e-13*abs(w) else None,
                    "evidence": ("VERIFIED_BY_VARIATION" if ok and spread > 1e-13*abs(w) else
                                 "UNQUANTIFIED" if ok else "NOT_CONVERGED"),
                    "variant_moves": moves})
    corners = {}
    for c in (complex(RE_EDGES[0], IM_EDGES[0]), complex(RE_EDGES[-1], IM_EDGES[0]),
              complex(RE_EDGES[0], IM_EDGES[-2]), complex(RE_EDGES[-1], IM_EDGES[-1])):
        a, b = fun(c), mode_function(c, r0, parity, prescription, angle_offset=.15)[0]
        corners[f"{c.real:g}{c.imag:+g}i"] = abs(a-b)/abs(a)
    total = sum(r["count"] for r in rows)
    return {"prescription": prescription, "r0_over_M": r0, "parity": parity,
            "Lambda": throat.throat_lambda(r0, prescription), "boxes": rows, "count": total,
            "roots": out, "complete": all(r["complete"] for r in rows) and len(out) == total,
            "segments": {"number": len(seg), "samples": int(sum(len(s.s) for s in seg.values())),
                         "adaptive_insertions": int(sum(s.refined for s in seg.values())),
                         "unresolved_steps": int(sum(s.unresolved for s in seg.values())),
                         "max_phase_change_on_doubling_rad": float(max(doubled.values())),
                         "min_abs_F_over_median": float(min(s.min_abs_over_median for s in seg.values()))},
            "angle_independence_at_corners_relative": corners,
            "wall_seconds": time.perf_counter()-started}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--output", type=Path, default=ROOT/"results"/"checks"/"wh-pole-census.json")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    tasks = [(p, r, par) for p in PRESCRIPTIONS for r in RADII for par in PARITIES]
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(census, tasks))
    table = {}
    for r in results:
        table.setdefault(r["prescription"], {}).setdefault(repr(r["r0_over_M"]), {})[r["parity"]] = r
    selection = {}
    for p, per_r in table.items():
        for r0, per_par in per_r.items():
            sel = {}
            for par, rec in per_par.items():
                sel[par] = [row["omega"] for row in rec["roots"][:2]]
            selection.setdefault(p, {})[r0] = sel
    src = Path(__file__).read_bytes()
    out = {"study": "wh-pole-census", "version": 1,
           "region": {"re_min": RE_EDGES[0], "re_max": RE_EDGES[-1], "im_min": IM_EDGES[0], "im_max": TOP},
           "partition": {"re_edges": RE_EDGES, "im_edges": IM_EDGES},
           "rules": {"max_phase_step_rad": MAX_STEP_RAD, "base_points_per_unit_length": BASE_POINTS_PER_UNIT,
                     "root_tolerance": TOL, "variants": VARIANTS,
                     "contour_angle": "min(1.56, max(0.65, -arg(w) + 0.35)) rad",
                     "selection": "n = 0, 1 per reflection parity: the two lowest-Re roots in the region"},
           "ell": 2, "units": "M = 1", "time_convention": "exp(-i omega t)",
           "prescriptions": {p: throat.describe(p) for p in PRESCRIPTIONS},
           "census": table, "lowest_two_per_parity": selection,
           "all_complete": all(r["complete"] for r in results),
           "producer": {"script": "scripts/studies/wh_pole_census.py", "sha256": hashlib.sha256(src).hexdigest(),
                        "throat_sha256": hashlib.sha256((ROOT/"eco_library"/"throat.py").read_bytes()).hexdigest(),
                        "frozen_declarations_sha256": hashlib.sha256(json.dumps(
                            modes.runtime().provenance, sort_keys=True).encode()).hexdigest(),
                        "uses": "the frozen wh_outgoing_cauchy (cell 22) and eco_library.throat; "
                                "eco_library.modes only for TOLERANCE['WH'] = 2e-8"},
           "is_error_bound": False, "wall_seconds": time.perf_counter()-started}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False)+"\n", encoding="utf8", newline="\n")
    for r in results:
        print(f"{r['prescription']:20s} r0={r['r0_over_M']:<7} {r['parity']:4s} count {r['count']:2d} "
              f"complete {r['complete']} lowest {[ [round(x, 7) for x in row['omega']] for row in r['roots'][:3]]} "
              f"({r['wall_seconds']:.0f} s)")
    print(f"all complete: {out['all_complete']}; wrote {args.output} ({out['wall_seconds']:.0f} s)")
    return 0 if out["all_complete"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
