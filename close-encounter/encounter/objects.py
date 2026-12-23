"""What an object changes: Psi(object) = Psi(hole) + b(w) Psi_H(w) out(w, x), with Psi_H = Z_out/W the field at the horizon of the hole.

Objects as in radiative-response: ("BH",) ("GS", compactness) ("WH", r0) ("WALL", x_w, zeta) with Psi_x = Psi_t/zeta (zeta None: Psi = 0) and
("ROBIN", x_w, mu, zeta) with Psi_x = mu Psi + Psi_t/zeta; in addition ("STAR", compactness), a star of uniform density.  For polar waves the walls
act on the Zerilli-Moncrief function, and the gravastar needs the sound speed of its shell: ("GS", compactness, v^2), v^2 = d(pressure)/d(density).
The polar matching of a wormhole and of a star depends on their matter and is not included.
"""
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2]/"radiative-response"))            # last: that folder has a study.py too
from radiation import exact                                                  # noqa: E402  (read only: static solutions, Laplace domain)

from .radial import _frobenius, potential, shift, superpotential, tortoise   # noqa: E402


@lru_cache(None)
def edge(obj):
    return 1/obj[1] if obj[0] == "STAR" else float(exact.edge(obj))


def star(c, l, s):
    """d ln Psi/dx at the surface of a star of uniform density: Psi'' = (V + s^2) Psi, V = e^(2 Phi) (l(l+1)/r^2 - 6 m/r^3 + 4 pi (rho - p)),
    with the regular solution r^(l+1) at the centre; classical Runge-Kutta steps in r, extrapolated."""
    a, rho = 1/c, 3*c**3/(4*np.pi)                                          # radius and density for mass 1
    surface = np.sqrt(1 - 2*c)

    def slope(r, y):
        inside = np.sqrt(1 - 2*c**3*r*r)
        phi = (3*surface - inside)/2
        p = rho*(inside - surface)/(3*surface - inside)
        v = phi**2*(l*(l + 1)/r**2 - 6*c**3 + 4*np.pi*(rho - p))
        dx = 1/(phi*inside)
        return np.array([y[1]*dx, (v + s*s)*y[0]*dx])

    def march(n):
        # y = (Psi, Psi_x)/r^3, so that the start at the centre is regular
        r0 = 1e-3*a
        f = (3*surface - 1)/2
        y, h = np.array([1. + 0j, f*(l + 1)/r0]), np.log(a/r0)/n
        g = lambda t, y: r0*np.exp(t)*slope(r0*np.exp(t), y) - (l + 1)*y     # noqa: E731
        for k in range(n):
            t = k*h
            k1 = g(t, y)
            k2 = g(t + h/2, y + h/2*k1)
            k3 = g(t + h/2, y + h/2*k2)
            k4 = g(t + h, y + h*k3)
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
        return y[1]/y[0]
    one, two, four = march(300), march(600), march(1200)
    first = (16*two - one)/15, (16*four - two)/15
    return (32*first[1] - first[0])/31


def _near(waves, obj, parity):
    """Values and x derivatives of inn and out at the edge of the object; inside r = 2.01 out is a sum of inn and its conjugate."""
    r = edge(obj)
    if r >= 2.01:
        return r, *waves.inn(np.array([r]), parity), *waves.out(np.array([r]), parity)
    y = 2*np.exp(obj[1]/2 - 1 - (r - 2)/2) if obj[0] in ("WALL", "ROBIN") else r - 2      # r - 2 without cancellation
    x, f = obj[1] if obj[0] in ("WALL", "ROBIN") else tortoise(r), y/(2 + y)

    def hole(x, y, f):
        phi, dphi = _frobenius(waves.l, waves.w, y)
        e = np.exp(-1j*waves.w*x)
        return e*phi, e*(f*dphi - 1j*waves.w*phi)
    u, du = hole(x, y, f)
    u1, du1 = waves.inn(np.array([2.3]))
    v1, dv1 = waves.out(np.array([2.3]))
    n = u1*np.conj(du1) - du1*np.conj(u1)
    a, b = (v1*np.conj(du1) - dv1*np.conj(u1))/n, (u1*dv1 - du1*v1)/n
    v, dv = a*u + b*np.conj(u), a*du + b*np.conj(du)
    r = 2 + y
    return r, *waves._parity(r, u, du, parity, -1), *waves._parity(r, v, dv, parity, 1)


def inner(obj, l, s, parity="axial"):
    """Logarithmic derivative d ln Psi/dx just outside the edge of the object at Laplace frequency s; inf for Psi = 0.

    Polar waves of a gravastar: the matching of Pani et al. (2009), equations (3.30)-(3.32), is that of an oscillator between the two sides,
    K = Psi_x + A Psi continuous,  mass (d_t^2 + spring) [Psi] = K,  see ``shell``."""
    kind = obj[0]
    if kind == "WALL":
        return np.inf if obj[2] is None else s/obj[2]
    if kind == "ROBIN":
        return obj[2] + s/obj[3]
    if kind == "STAR":
        if parity == "polar":
            raise NotImplementedError("polar waves of a star excite its matter")
        return star(obj[1], l, s)
    if kind != "GS":
        raise ValueError(obj)
    c, lam = obj[1], l*(l + 1)
    a, z2, f = 1/c, 2*c, 1 - 2*c
    sig2 = s*s/(2*c**3)
    m, p, q, z, u, du = l + 1, 1., 0., 1., 1., l + 1.                       # regular solution of de Sitter space, powers of r/a
    while True:
        m += 2
        p, q = ((2*(m - 2)**2 + sig2 - lam)*p - (m - 4)*(m - 3)*q)/(m*(m - 1) - lam), p
        z *= z2
        u, du = u + p*z, du + m*p*z
        if abs(m*p*z) < 1e-18*abs(u):
            break
    inside = f*du*c/u
    if parity == "axial":
        return inside
    within, without, mass, spring = shell(obj, l)
    return 1/(1/(inside + within) + 1/(mass*(s*s + spring))) - without


def shell(obj, l=2):
    """The shell of a gravastar for polar waves: A inside and outside, mass and squared frequency of the oscillator."""
    if len(obj) < 3:
        raise ValueError("polar waves need the sound speed of the shell")
    a, v2, n = 1/obj[1], obj[2], (l - 1)*(l + 2)/2
    mass = a*a*(n*a + 3)/(3*(a - 2))
    if np.isinf(v2):
        spring = -(n + 1)*(n*a + 2)/a**3
    else:
        spring = 2*(n + 1)*((a - 2)*(n*a + 2)*v2 - 1)/(a**3*(n*a + 1 - 2*(a - 2)*v2))
    return (n + 1)/a, (n*(n + 1)*a*a + 3*n*a + 6)/(a*a*(n*a + 3)), mass, spring


def stable(obj, l=2):
    """Whether the polar waves of a gravastar have no growing mode: the spring must exceed what the static fields on both sides can hold."""
    a = 1/obj[1]
    within, without, mass, spring = shell(obj, l)
    _, _, d, dd = static(l, a, "polar")
    n, v2 = (l - 1)*(l + 2)/2, obj[2]
    limit = 1/(1/(dd/d + without) - 1/(np.real(inner(obj[:2], l, 0.)) + within))
    return bool(mass*spring > limit and n*a + 1 > 2*(a - 2)*v2)


def transfer(obj, waves, parity="axial"):
    """b(w)."""
    if obj[0] == "BH":
        return 0j
    if obj[0] == "WH":
        if parity == "polar":
            raise NotImplementedError("polar waves of a wormhole depend on the matter at its throat")
        r, u, du, v, dv = _near(waves, obj, parity)
        k = -2*(r - 2)/r**2 - dv/v
    else:
        r, u, du, v, dv = _near(waves, obj, parity)
        k = inner(obj, waves.l, -1j*waves.w, parity)
    b = -u/v if np.isinf(k).any() else -(du - k*u)/(dv - k*v)
    return complex(b[0])


def decaying(l, r, parity="axial"):
    """D and dD/dx for an array of radii, from the series in 2/r."""
    r = np.asarray(r, float)
    term, d, dd, k = r**-float(l), r**-float(l), -l*r**-float(l + 1), 0
    while np.max(np.abs(term)*r**l) > 1e-18:
        k += 1
        m = l + k
        term = term*(2*(m*m - 1) - 6)/((m*(m + 1) - l*(l + 1))*r)
        d, dd = d + term, dd - m*term/r
    f = 1 - 2/r
    dd = f*dd
    if parity == "axial":
        return d, dd
    c, (g, dg), v = shift(l), superpotential(l, r), potential(l, r)
    return (dd + g*d)/c, ((v + dg)*d + g*dd)/c


@lru_cache(None)
def static(l, r, parity="axial"):
    """U, U', D, D' (x derivatives): U ~ r^(l+1) regular at the horizon, D ~ r^-l, U' D - U D' = 2l + 1."""
    u, du, d, dd = (float(z) for z in exact.static(l, exact.mpf(r)))
    if parity == "axial":
        return u, du, d, dd
    c, (g, dg), v = shift(l), superpotential(l, r), potential(l, r)
    return tuple(z/c for z in (du + g*u, (v + dg)*u + g*du, dd + g*d, (v + dg)*d + g*dd))


@lru_cache(None)
def response(obj, l=2, parity="axial"):
    """(B, A): the static solution of the object is U + B D, and A = u^2 d(u'/u)/ds measures its absorption (64 for the hole, l = 2)."""
    if obj[0] == "BH" or (parity == "axial" and obj[0] != "STAR"):
        return tuple(float(z) for z in exact.response(obj[:2] if obj[0] == "GS" else obj, l))
    r = edge(obj)
    u, du, d, dd = static(l, r, parity)
    k = np.real(inner(obj, l, 0., parity))
    b = -u/d if np.isinf(k) else (du - k*u)/(k*d - dd)
    absorbs = obj[0] in ("WALL", "ROBIN") and obj[-1] is not None
    return b, (u + b*d)**2/obj[-1] if absorbs else 0.
