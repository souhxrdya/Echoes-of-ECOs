"""Stars with a density jump that share M, B_2, B_3 and B_4 with a polytrope: a continuous family, followed from very stiff to soft matter.

    python families.py toy          squared sound speed of both layers, of the core only, of the envelope only
    python families.py directions   what B_2 ... B_l of a two-phase star depend on: singular values of the derivatives, and what is left of the mean w^2 along the directions they do not see
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import store                                                                 # noqa: F401  before numpy
import numpy as np

from bodies import match, matched, statics
from crossing import lines
from fluid import Fluid, Hybrid, Linear, Star, moments, poles
from store import WORKERS, save

START = (0.11570914526553042, 0.4300510379002712, 2.6009963596728816)        # central enthalpy, share of the transition, jump of the matched star of the review
PATHS = {"both layers": (lambda x, v: Hybrid(Linear(v), x[0]*x[1], x[2], v), (1., .8, .6, .5, .4, 1/3, .28)),
         "core": (lambda x, v: Hybrid(Linear(1.), x[0]*x[1], x[2], v), (1., .7, .5, 1/3, .2)),
         "envelope": (lambda x, v: Hybrid(Linear(v), x[0]*x[1], x[2], 1.), (1., .7, .5, 1/3, .2, .1))}


def path(name):
    make, values = PATHS[name]
    target, x, out = statics(matched("polytrope")[0]), np.array(START), []
    for v in values:
        x = match(lambda y, v=v: Star(make(y, v), y[0], 1e-11), x, target)
        if x is None:
            break
        s = Star(make(x, v), x[0], 1e-12)
        out.append(dict(softer=name, v2=v, x=x.tolist(), c=s.c, core=s.marks[0]/s.radius, off=float(np.max(np.abs(statics(s) - target))), slow=lines(s, n=20), rapid=lines(s, 0, n=20)))
    return out


def toy():
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = sum(pool.map(path, PATHS), [])
    base = lines(matched("polytrope")[0], n=24)
    print(f"polytrope: strongest {max(base['share']):.4f} at {base['w'][int(np.argmax(base['share']))]/base['centre']:.5f} of the centre, spread {base['spread']:.5f}")
    for r in rows:
        s, q = r["slow"], r["rapid"]
        print(f"c^2 of {r['softer']:12s} {r['v2']:.3f}: jump {r['x'][2]:.3f} core {r['core']:.3f} C {r['c']:.4f}, B_2..B_4 equal to {r['off']:.0e}; slow", "  ".join(f"{w/base['centre']:.4f} ({h:.3f})" for w, h in zip(s["w"], s["share"])),
              f"  rapid {q['w'][int(np.argmax(q['share']))]/base['centre']:.4f} ({max(q['share']):.3f})  centre over that of the polytrope - 1 {s['centre']/base['centre'] - 1:+.1e} {q['centre']/base['centre'] - 1:+.1e}")
    return dict(polytrope=base, rows=rows)


def directions():
    """Parameters: central enthalpy, share and size of the jump, squared sound speeds of core and envelope (logarithms); columns: ln B_l and ln of the mean w^2 at fixed mass."""
    ells = tuple(range(2, 8))

    def at(q):
        x = np.array([*START, 1., 1.])*np.exp(q)
        s = Star(Hybrid(Linear(float(x[4])), x[0]*x[1], x[2], float(x[3])), x[0], 1e-12)
        w, b = poles(Fluid(s, 2, 20, tau=0), 2.4*s.c, .02*s.c**1.5)
        return np.append(statics(s, ells, 20), np.log(moments(w, b)[1]))
    d = 2e-4
    J = np.column_stack([(3*at(0*e) - 4*at(-d*e) + at(-2*d*e))/(2*d) if i > 2 else (at(d*e) - at(-d*e))/(2*d) for i, e in enumerate(np.eye(5))])      # sound speeds are only lowered
    rows = []
    for k in range(1, len(ells) + 1):
        _, s, Vt = np.linalg.svd(J[:k])
        rank = min(k, 5)
        free = Vt[rank:]
        left = float(np.linalg.norm(free @ J[-1])) if len(free) else 0.
        rows.append(dict(up_to=int(ells[k-1]), singular=s.tolist(), mean_left=left))
        print(f"B_2 ... B_{ells[k-1]}: singular values {np.array2string(s, precision=2)}; change of ln(mean w^2) per unit step along the unseen directions {left:.4f} (all directions {np.linalg.norm(J[-1]):.3f})")
    return dict(jacobian=J.tolist(), rows=rows)


if __name__ == "__main__":
    for what in sys.argv[1:]:
        t0 = time.time()
        save("families_" + what, globals()[what]())
        print(f"{what}: {time.time() - t0:.0f} s", flush=True)
