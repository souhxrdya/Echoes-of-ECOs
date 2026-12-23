"""The reflecting sphere that has the same static response as an object.

Without losses the static field outside an object is Y = U + B D.  U/D and -U'/D' grow from 0 at the horizon to infinity.  So there is exactly one radius
r_B where Y = 0 (B < 0) or Y' = 0 (B > 0): a wall there with Psi = 0 or Psi_x = 0 has the same B and the same absorption, none."""
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from .objects import _near, edge, inner, response, static
from .radial import tortoise


@lru_cache(None)
def radius(b, l=2, parity="axial"):
    """r_B for a static response b."""
    def field(y):
        u, du, d, dd = static(l, 2 + float(np.exp(y)), parity)
        return u + b*d if b < 0 else du + b*dd
    return 2 + float(np.exp(brentq(field, -13, 12, xtol=1e-13)))


def same_response(obj, l=2, parity="axial"):
    """The sphere as an object, or None if the object absorbs."""
    b, a = response(obj, l, parity)
    if a:
        return None
    x = float(tortoise(radius(b, l, parity)))
    return ("WALL", x, None) if b < 0 else ("ROBIN", x, 0., np.inf)


@lru_cache(None)
def second_order(obj, l=2, parity="axial"):
    """N, I and delta = (N - I)/((2l+1) B).  N = Y^2 d(Y'/Y)/d(s^2) at the edge is the norm of the static field inside the object (int Psi^2 dx, plus the inertia of a
    shell), I = int Y^2 dx from r_B to the edge.  At low frequency the wave of the object is that of the sphere times 1 + delta w^2."""
    b, _ = response(obj, l, parity)
    r, h = edge(obj), .01
    log = [float(np.real(inner(obj, l, s, parity))) for s in (0., h, 2*h)]
    slope = (4*(log[1] - log[0]) - (log[2] - log[0])/4)/(3*h*h)
    u, _, d, _ = static(l, r, parity)
    norm = (u + b*d)**2*slope
    x, g = np.polynomial.legendre.leggauss(16)
    ends = np.linspace(np.log(radius(b, l, parity) - 2), np.log(r - 2), 9)                  # in y = ln(r - 2), dx = r dy
    inside = 0.
    for p, q in zip(ends[:-1], ends[1:]):
        for y, k in zip((p + q)/2 + (q - p)/2*x, (q - p)/2*g):
            u, _, d, _ = static(l, 2 + float(np.exp(y)), parity)
            inside += k*(2 + np.exp(y))*(u + b*d)**2
    return norm, inside, (norm - inside)/((2*l + 1)*b)


@lru_cache(None)
def load(obj, l=2, parity="axial"):
    """What the wall at r_B has to carry to have the norm N of the object as well: Psi = k w^2 Psi_x with k = (N - I)/Y'^2 for B < 0,
    Psi_x = -k w^2 Psi with k = (N - I)/Y^2 for B > 0, the static field Y taken at r_B."""
    b, _ = response(obj, l, parity)
    norm, inside, _ = second_order(obj, l, parity)
    u, du, d, dd = static(l, radius(b, l, parity), parity)
    return (norm - inside)/((du + b*dd) if b < 0 else (u + b*d))**2


def with_norm(obj, waves, parity="axial"):
    """b(w) of the sphere that has both static numbers, B and N, of the object."""
    _, *field = _near(waves, same_response(obj, waves.l, parity), parity)
    inn, dinn, out, dout = (complex(np.ravel(q)[0]) for q in field)
    k = load(obj, waves.l, parity)*waves.w**2
    return -(inn - k*dinn)/(out - k*dout) if response(obj, waves.l, parity)[0] < 0 else -(dinn + k*inn)/(dout + k*out)
