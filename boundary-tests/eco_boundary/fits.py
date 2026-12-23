"""Gain-and-delay fits of one signal by another.

Target y and template x are cubic splines of complete records.  In a half-open window W the error is

    E = min over the gain(s) of sum_W (y(t) - k x(t - d))^2 / sum_W y^2,

computed on a delay grid and refined around every local minimum.  A second template column (the Hilbert transform)
can be added; it corresponds to a constant phase rotation of the source.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

STEP = .07
MAX_DELAY = 5.


def window(a, b, step=STEP):
    return a + step*np.arange(int(np.ceil((b - a)/step - 1e-9)))


def spline(t, y):
    return CubicSpline(t, y, extrapolate=False)


def solve(y, columns):
    """Best gains and relative error; ``columns`` has one or two rows."""
    if len(columns) == 1:
        p = float(columns[0] @ columns[0])
        k = np.array([float(columns[0] @ y)/p])
    else:
        k = np.linalg.solve(columns @ columns.T, columns @ y)
    r = y - k @ columns
    return k, float(r @ r)/float(y @ y)


def fit(y, templates, t, sign=None):
    """All local minima of E(d) for |d| <= 5, best first: dicts with E, d, gains and whether d sits on the bound."""
    target = y(t)
    delays = np.linspace(-MAX_DELAY, MAX_DELAY, 101)

    def error(d):
        k, e = solve(target, np.array([x(t - d) for x in templates]))
        if sign and k[0]*sign < 0:
            return 1.
        return e
    e = np.array([error(d) for d in delays])
    out = []
    for i in range(len(delays)):
        left, right = e[i-1] if i else np.inf, e[i+1] if i + 1 < len(delays) else np.inf
        if e[i] <= left and e[i] <= right:
            a, b = delays[max(0, i-1)], delays[min(len(delays)-1, i+1)]
            s = minimize_scalar(error, bounds=(a, b), method="bounded", options={"xatol": 1e-9})
            d, value = (float(s.x), float(s.fun)) if s.fun < e[i] else (float(delays[i]), float(e[i]))
            k, _ = solve(target, np.array([x(t - d) for x in templates]))
            out.append({"E": value, "d": d, "k": k.tolist(), "bound": bool(abs(abs(d) - MAX_DELAY) < 1e-3)})
    return sorted(out, key=lambda r: r["E"])


def predict(y, templates, t, d, k):
    """Relative error with frozen parameters."""
    target = y(t)
    r = target - np.asarray(k) @ np.array([x(t - d) for x in templates])
    return float(r @ r)/float(target @ target)


def consistent(y, templates, t_fit, t_test, best, d_best, factor=2., points=161):
    """Smallest and largest test error over all delays, the best one included, whose fit error is within ``factor`` of the best.

    The gain is the fitted one at each delay, and the extremes over the gain ellipse are added analytically for one
    template: k = k0 (1 +- sqrt((factor E - E(d))/(1 - E(d)))).
    """
    limit, values = factor*best, []
    a, b = y(t_fit), y(t_test)
    for d in np.append(np.linspace(-MAX_DELAY, MAX_DELAY, points), d_best):
        x, z = np.array([f(t_fit - d) for f in templates]), np.array([f(t_test - d) for f in templates])
        k, e = solve(a, x)
        if e > limit:
            continue
        spread = np.sqrt((limit - e)/(1 - e)) if e < 1 else 0.
        for q in (k, k*(1 + spread), k*(1 - spread)):
            r = b - q @ z
            values.append(float(r @ r)/float(b @ b))
    return min(values), max(values)
