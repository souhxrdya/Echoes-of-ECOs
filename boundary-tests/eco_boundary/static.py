"""Static axial quadrupole solutions of Schwarzschild (M = 1) and the static response coefficient B of each object.

Outside every object (H Psi = 0, H = -d^2/dx^2 + V, x the tortoise coordinate) the two solutions are

    U = r^3   (regular at the horizon),      D = 5 r^3 int_r^inf du / (u^5 (u - 2))   (-> r^-2 at infinity),

with U' D - U D' = 5.  The solution allowed by the object is U + B D; a horizon gives B = 0.
"""
import numpy as np
from scipy.special import wrightomega

ELL2 = 5.0                      # 2 ell + 1, the Wronskian U'D - UD'
U_HORIZON = 8.0                 # U at r = 2


def x_of_r(r):
    return r + 2*np.log(r/2 - 1)


def r_of_x(x):
    return 2*(1 + wrightomega(np.asarray(x)/2 - 1))


def potential(x):
    """Regge-Wheeler potential, accurate next to the horizon (f is formed without cancellation)."""
    w = wrightomega(np.asarray(x)/2 - 1)
    r = 2*(1 + w)
    return w/(1 + w)*6*(r - 1)/r**3


def U(r):
    return np.asarray(r)**3


def dU(r):
    return 3*np.asarray(r)**2*(1 - 2/np.asarray(r))


def D(r):
    r = np.asarray(r, float)
    t = 2/r
    series = sum(t**(n-5)*(5/n) for n in range(90, 4, -1))/r**2       # used for t < 0.6 (0.6^85 = 1e-19)
    with np.errstate(divide="ignore", invalid="ignore"):
        closed = 5*r**3/32*(-np.log1p(-t) - t - t**2/2 - t**3/3 - t**4/4)
    return np.where(t < .6, series, closed)[()]


def dD(r):
    """dD/dx."""
    r = np.asarray(r, float)
    return 3*(1 - 2/r)/r*D(r) - 5/r**3


def gravastar_log_derivative(compactness):
    """Psi'/Psi at the shell for the regular static solution of the de Sitter interior."""
    a = 1/compactness
    h = np.sqrt(2/a**3)
    y = np.arctanh(a*h)
    c = 1/np.tanh(y)
    s = c*c - 1
    return h*(3*c*c - 1 - 6*y*c*s + 3*s)/((3*c*c - 1)*y - 3*c)


def match(r, log_derivative):
    """B from Psi'/Psi of the interior at areal radius r (derivative with respect to x, outward)."""
    return (dU(r) - log_derivative*U(r))/(log_derivative*D(r) - dD(r))


def response(obj):
    """(B, A): static response and zero-frequency absorption A = lim (absorbed flux)/omega for the solution U + B D.

    The horizon has A = U(2)^2 = 64; an object that absorbs nothing has A = 0.
    """
    kind = obj[0]
    if kind == "BH":
        return 0., U_HORIZON**2
    if kind == "GS":
        return float(match(1/obj[1], gravastar_log_derivative(obj[1]))), 0.
    if kind == "WH":
        r0 = obj[1]
        jump = -2*(r0 - 2)/r0**2
        return float(match(r0, jump - dD(r0)/D(r0))), 0.
    if kind == "WALL":
        x_w, zeta = obj[1:]
        r = r_of_x(x_w)
        if zeta is None:                                  # Psi = 0 on the wall
            return float(-U(r)/D(r)), 0.
        b = float(-dU(r)/dD(r))                           # Psi_x = Psi_t/zeta: zero slope in the static limit
        return b, float((U(r) + b*D(r))**2/zeta)
    if kind == "STAR":
        from .star import static_response
        return static_response(obj[1]), 0.
    raise ValueError(obj)


def shell_states(r0):
    """B of the wormhole for three static shell conditions (docs/JUNCTION.md of the response library).

    h0 = f d(r Psi)/dr turns the static solutions into the metric function h_{t phi}.  The shell gives
    h0'(right) + h0'(left) = s h0 with s = 4/r0 (irrotational fluid, the limit of the dynamical problem),
    s = 4/(r0 (r0 - 2)) (fluid strictly at rest) or s = 0 (h0 and its slope continuous, no shell term).
    """
    f = 1 - 2/r0
    # d/dr of h0 follows from the static equation; both faces are written in r
    def h(p, dp, r):                                      # p, dp/dx -> h0, dh0/dr
        g = 1 - 2/r
        h0 = g*p + dp*r
        # (r Psi)'' from H Psi = 0:  d/dx(dPsi/dx) = V Psi
        v = g*6*(r - 1)/r**3
        dh0 = (2/r**2*p + g*dp/g + (v*p*r)/g + dp)
        return h0, dh0
    hu, dhu = h(U(r0), dU(r0), r0)
    hd, dhd = h(D(r0), dD(r0), r0)
    out = {}
    for name, s in (("irrotational", 4/r0), ("at rest", 4/(r0*(r0 - 2))), ("no shell term", 0.)):
        l_right = s - dhd/hd
        out[name] = float((dhu - l_right*hu)/(l_right*hd - dhd))
    return out
