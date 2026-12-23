"""A diffuse star without a surface: the library's mini-boson-star interior joined to an exact Schwarzschild exterior.

The library's boson star has an exponentially small scalar tail at every radius, so it has no exact vacuum exterior.
Here the axial potential of a freshly solved star is used up to r = R_JOIN, where the squared scalar field is below
1e-7 of its central value, and the Schwarzschild potential beyond.  Object ("STAR", sigma_c).
"""
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from . import use_library
from .static import match, x_of_r

R_JOIN = 30.


@lru_cache(maxsize=None)
def interior(sigma_c):
    """(x of the centre in the exterior's tortoise coordinate, W) with V = 6/y^2 + W(y), y the distance from the centre."""
    use_library()
    from eco_library.boson_star import solve_equilibrium
    q = solve_equilibrium({"sigma_c": sigma_c})["equilibrium"]
    r, y, v = q["r_over_M"], q["x_over_M"], q["axial_V_M2"]
    depth = float(CubicSpline(r, y)(R_JOIN))
    outer = y > 1.
    w = CubicSpline(y[outer], v[outer] - 6/y[outer]**2)
    a, slope = float(w(1.01)), float(w(1.01, 1))
    # even continuation to the centre, where the difference of two huge terms is lost to rounding
    return float(x_of_r(R_JOIN)) - depth, lambda d: np.where(d < 1.01, a + slope*(np.minimum(d, 1.01)**2 - 1.01**2)/2.02, w(np.maximum(d, 1.01)))


@lru_cache(maxsize=None)
def static_response(sigma_c):
    """B from the regular static solution, integrated from the centre to the joint."""
    centre, w = interior(sigma_c)
    y0, y1 = .2, float(x_of_r(R_JOIN)) - centre
    c = float(w(0.))/14
    s = solve_ivp(lambda y, u: (u[1], (6/y**2 + float(w(y)))*u[0]), (y0, y1), (y0**3 + c*y0**5, 3*y0**2 + 5*c*y0**4),
                  method="DOP853", rtol=1e-13, atol=1e-18, max_step=.05)
    u, du = s.y[:, -1]
    return float(match(R_JOIN, du/u))
