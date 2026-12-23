"""Measured response coefficients with uncertainties that never use the prediction."""
import numpy as np

from .cases import OBSERVERS
from .evolve import Problem
from .moments import Universal, integrate

STAGES = [(1600, .25)] + [(200, .25*2**k) for k in range(1, 7)]             # up to t = 6700
VARIANTS = {"base": {}, "elements": {"degree": 22, "size": 1.6}, "time step": {"halve": True},
            "slices": {"x_out": 46., "x_in": 1.2, "far": 3e5}}
ENDS = np.geomspace(250, 6000, 40)                                          # retarded times at which a record may stop
WINDOW = 1.5


def record(obj, pulses, l=2, degree=18, size=2., halve=False, x_out=40., x_in=2., far=1e5, stages=STAGES, observers=OBSERVERS):
    """Evolution of one object: u, field at null infinity, field at the observers, stages, position of null infinity."""
    if halve:
        stages = [(2*n, dt/2) for n, dt in stages]
    problem = Problem(obj, x_out, x_in=x_in, size=size, degree=degree, far=far, l=l, record=observers)
    u, far_field, near_field, _, _ = problem.run([p.functions() for p in pulses], stages)
    return u, far_field, near_field, stages, problem.scri


def subtract(a, b):
    return a[0], a[1] - b[1], a[2] - b[2], a[3], a[4]


def running(run, l=2):
    """For records stopped at ENDS: moments 0 ... l+1 at null infinity, (q0, q1), and M0, M1 at each observer; last axis: pulses."""
    u, far, near, stages, scri = run
    un, out = Universal(l), []
    for j in range(far.shape[1]):
        m = integrate(u, far[:, j], stages, range(l + 2), ENDS)
        q = np.array([un.coefficients(*row[l:], end) for row, end in zip(m, ENDS)])
        out.append(np.column_stack([m, q] + [integrate(u + scri, near[:, i, j], stages, (0, 1), ENDS + scri)
                                             for i in range(near.shape[1])]))
    return np.array(out).transpose(1, 2, 0)


def measured(runs):
    """runs: variant -> running(...).  The uncertainty is the sum of the changes under the variants plus the largest change while
    the record grew from end/WINDOW to end; the end with the least uncertainty is used."""
    base = runs["base"]
    spread = sum(np.abs(r - base) for r in runs.values())
    length = np.array([np.max(np.abs(base[(ENDS >= e/WINDOW) & (ENDS <= e)] - base[k]), axis=0) if e/WINDOW >= ENDS[0]
                       else np.full(base.shape[1:], np.inf) for k, e in enumerate(ENDS)])
    bound = spread + length
    best = np.argmin(bound, axis=0)
    i, j = np.indices(best.shape)
    return {"value": base[best, i, j], "uncertainty": bound[best, i, j], "spread": spread[best, i, j], "end": ENDS[best]}


def verdict(value, uncertainty, prediction, target):
    if not uncertainty <= target:
        return "inconclusive"
    return "agreement" if abs(value - prediction) <= 3*uncertainty else "disagreement"
